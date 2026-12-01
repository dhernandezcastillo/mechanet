"""Prepare and execute the staged VASP calculation of one state (docs/science/stages.md).

Execution is opt-in.  Attempts are archived, never erased (restart-file copies
excepted).  Two kinds of unsuccessful attempts are distinguished:

* interrupted (wall-time kill, SIGUSR1/SIGTERM, STOPCAR): continued
  automatically in the next run, up to ``vasp.max_continuations``;
* failed (completed but unconverged, fatal VASP error, SCF non-convergence):
  needs ``--retry`` and counts toward ``vasp.max_attempts``.

A launcher error (VASP could not be started) is fixed by the user and simply
re-launched; it consumes neither budget.
"""

from __future__ import annotations

import contextlib
import datetime as dt
import errno
import json
import os
import shutil
import signal
import socket
import subprocess
import time
import uuid
from pathlib import Path

import numpy as np

try:
    import fcntl
except ImportError:  # Windows: no flock; exclusive_lock uses its directory lock instead
    fcntl = None

from .clusters import DEFAULT_MIN_REMAINING_S
from .fileio import atomic_text, file_hash, object_hash, read_json, write_json
from .vasp import (
    CARRIED_TAGS,
    CARRY_STAGES,
    FIRST_LOOP_FOLDER,
    STAGES,
    STAGE_LOOSE,
    STAGE_FINAL,
    STAGE_REFINE,
    STAGE_STATIC,
    STAGE_FREQ,
    RELAXATION_STAGES,
    assemble_potcar,
    carried_incar,
    carried_moment_factor,
    central_mode,
    find_campaign,
    first_loop_nelm,
    first_loop_tags,
    frequency_gates,
    is_layout_note,
    layout_warnings,
    parse_incar,
    plan_first_loop,
    plan_mode,
    plan_moment_factor,
    plan_restart,
    protocol_stages,
    render_incar,
    resolve_through,
    restart_mode,
    run_time_tags,
    same_grid,
    scaled_moments,
    stage_settings,
    stage_sources,
    state_species,
    with_incar_tags,
)

OUTPUT_HASH_FILES = ("OUTCAR", "vasprun.xml", "CONTCAR")
# Displacement units are verified from OUTCAR (+CONTCAR) only, so pruning never invalidates them.
UNIT_OUTPUT_HASH_FILES = ("OUTCAR", "CONTCAR")
RESTART_FILES = ("WAVECAR", "CHGCAR")
DRIVER_OUTPUT_FILES = ("frequencies.json",)
DEFAULT_UNIT_PRUNE_FILES = (
    "PROCAR",
    "DOSCAR",
    "vasprun.xml",
    "EIGENVAL",
    "CHG",
    "PCDAT",
    "XDATCAR",
    "REPORT",
    "WAVECAR",
)
PROTECTED_UNIT_FILES = frozenset(
    {
        "OUTCAR",
        "OSZICAR",
        "CONTCAR",
        "POSCAR",
        "INCAR",
        "KPOINTS",
        "POTCAR",
        "attempt.json",
        "input_hashes.json",
        "stage.json",
        "continuation.json",
        "stdout.log",
        "stderr.log",
        "previous_attempts",
    }
)
LOCK_FALLBACK_ERRNOS = frozenset({errno.ENOSYS, errno.EOPNOTSUPP, errno.ENOTSUP, errno.ENOLCK, errno.EINVAL})
STALE_OWNERLESS_LOCK_S = 300.0
FINALIZED_NOTE = "bookkeeping finalized after interruption"


def now():
    return dt.datetime.now(dt.timezone.utc).isoformat()


class TimeLimitReached(Exception):
    """Stop cleanly: too little allocation time is left, or a stop signal arrived."""


class LockBusy(RuntimeError):
    """Another live process holds the lock."""


class _UnitFailure(Exception):
    """A displacement unit failed in this run in a way that needs --retry; other units may continue."""


class _UnitHeld(Exception):
    """A displacement unit failed in an earlier run and waits for --retry (or its budget is used up)."""


class StageFailed(RuntimeError):
    """This state needs a decision (failed result, --retry, exhausted budget, force gate).

    Other states are unaffected, so a refilling campaign keeps going."""


class LauncherError(RuntimeError):
    """VASP could not be started: an environment problem that affects every state."""


# ---------------------------------------------------------------------------
# State selection and validation
# ---------------------------------------------------------------------------


def state_directories(campaign, selection=None, limit=None):
    campaign = Path(campaign).resolve()
    paths = sorted(p for p in (campaign / "states").iterdir() if (p / "state.json").is_file())
    for path in paths:
        if path.resolve().parent != (campaign / "states").resolve():
            raise ValueError(f"State directory resolves outside this campaign: {path}")
    if selection is not None and not isinstance(selection, str) and len(selection) == 0:
        raise ValueError("The state selection is empty")
    if selection:
        if isinstance(selection, str):
            selection = [s.strip() for s in selection.split(",") if s.strip()]
        selected = set(selection)
        unknown = selected - {p.name for p in paths}
        if unknown:
            raise ValueError(f"Unknown state IDs: {sorted(unknown)}")
        paths = [p for p in paths if p.name in selected]
    if limit is not None:
        if int(limit) < 1:
            raise ValueError("limit must be positive")
        paths = paths[: int(limit)]
    return paths


def _state_validation(state_dir, config=None):
    from .structure import read_poscar

    state_dir = Path(state_dir)
    meta = read_json(state_dir / "state.json")
    if meta.get("id") != state_dir.name:
        raise ValueError(f"State ID does not match its folder: {state_dir}")
    atoms = read_poscar(state_dir / "POSCAR")
    if list(atoms.symbols) != meta["symbols"]:
        raise ValueError(f"POSCAR/state.json atom-order mismatch in {state_dir}")
    n = len(atoms)
    if len(meta["atom_ids"]) != n or len(set(meta["atom_ids"])) != n:
        raise ValueError("State atom IDs must be unique and match POSCAR")
    for key in ("relax_mobile", "frequency_mobile"):
        flags = np.asarray(meta[key], dtype=bool)
        if flags.shape != (n, 3):
            raise ValueError(f"{key} must have shape ({n},3)")
        if np.any(flags.any(axis=1) != flags.all(axis=1)):
            raise ValueError("This partial-Hessian protocol supports whole-atom TTT/FFF masks only")
    if not np.array_equal(atoms.mobile, np.asarray(meta["relax_mobile"], dtype=bool)):
        raise ValueError(f"Initial POSCAR constraints differ from state.json in {state_dir}")
    state_species(meta, config)
    return meta


# ---------------------------------------------------------------------------
# Preparation
# ---------------------------------------------------------------------------


def _link_potential(stage_dir, target):
    link = Path(stage_dir) / "POTCAR"
    if link.exists() or link.is_symlink():
        if link.is_symlink() and link.resolve() == Path(target).resolve():
            return
        if link.is_file() and file_hash(link) == file_hash(target):
            return
        raise ValueError(f"Refusing to replace different POTCAR at {link}")
    try:
        link.symlink_to(os.path.relpath(target, link.parent))
    except OSError:  # no symlink privilege (Windows without developer mode): an identical copy
        shutil.copy2(target, link)


def _require_current_campaign(campaign):
    """Refuse campaigns whose build report has a schema older than 3 (not written by mechanet).

    Their config.json lacks mechanet's cluster profiles and species handling. Synthetic
    campaigns without a build report are allowed.
    """
    report = Path(campaign) / "build_report.json"
    if report.is_file():
        try:
            schema = int(read_json(report).get("schema_version", 1))
        except (ValueError, TypeError, OSError):
            schema = 1
        if schema < 3:
            raise ValueError(
                f"{campaign} was not generated by mechanet (build_report schema {schema}, mechanet writes 3); "
                "regenerate it with `mechanet generate`"
            )


def prepare(campaign, selection=None, with_potcars=False, limit=None):
    """Write stage inputs and SLURM wrappers; does not submit or run calculations."""
    from .slurm import write_job_script

    campaign = Path(campaign).resolve()
    _require_current_campaign(campaign)
    config = read_json(campaign / "config.json")
    mode = central_mode(config)
    unused = sorted(
        set(config.get("vasp", {}).get("stage_overrides") or {}) & (set(STAGES) - set(protocol_stages(mode)))
    )
    if unused:
        raise ValueError(
            f"vasp.stage_overrides names {unused}, which the frequency.central = {mode!r} protocol "
            "does not run; remove those entries"
        )
    kpoints = campaign / "inputs" / "KPOINTS"
    if not kpoints.is_file():
        raise FileNotFoundError(kpoints)
    prepared, layout, kept = [], [], []
    sbatch = config.get("scheduler") or {}
    cluster_ready = bool((sbatch.get("sbatch") or {}).get("time") or sbatch.get("walltime"))
    for state_dir in state_directories(campaign, selection, limit):
        meta = _state_validation(state_dir, config)
        specs = {name: stage_settings(campaign, meta, name, config) for name in protocol_stages(mode)}
        plan = {
            "schema_version": 2,
            "state_id": meta["id"],
            "state_json_sha256": file_hash(state_dir / "state.json"),
            "initial_poscar_sha256": file_hash(state_dir / "POSCAR"),
            "kpoints_sha256": file_hash(kpoints),
            "stages": specs,
        }
        if mode != "refine":
            plan["central"] = mode  # plans of the default protocol carry no "central" key
        if restart_mode(config) != "fresh":
            plan["restart"] = restart_mode(config)  # plans of the default protocol carry no "restart" key
        factor = carried_moment_factor(config)
        if factor is not None:
            plan["carried_moment_factor"] = factor  # plans without the key: moments are carried as printed
        alone = first_loop_nelm(config) is not None
        if alone:
            # plans without the key: the first loop is part of the relaxation. The plan keeps that the
            # rule is on, not its number of steps, which is a budget of the run like max_attempts.
            plan["first_loop"] = "alone"
        plan["sha256"] = object_hash(plan)
        existing = state_dir / "plan.json"
        if existing.exists() and _comparable_plan(read_json(existing)) != _comparable_plan(plan):
            previous = None
            with contextlib.suppress(OSError, ValueError):
                previous = plan_mode(read_json(existing))
            if previous is not None and previous != mode:
                raise ValueError(
                    f"{state_dir.name} was prepared with frequency.central = {previous!r}, but config.json "
                    f"now says {mode!r}; a prepared state keeps its protocol. Restore the setting, "
                    "or use a new campaign for the other protocol"
                )
            before = None
            with contextlib.suppress(OSError, ValueError):
                before = plan_restart(read_json(existing))
            if before is not None and before != restart_mode(config):
                raise ValueError(
                    f"{state_dir.name} was prepared with vasp.restart = {before!r}, but config.json now says "
                    f"{restart_mode(config)!r}; a prepared state keeps its protocol, so that energies from runs "
                    "that carried the electronic state and from runs that started fresh are not mixed. Restore "
                    "the setting, or use a new campaign for the other protocol"
                )
            copied = (state_dir / "imported.json").is_file()
            tags = _free_differences(read_json(existing), plan) if copied else None
            if copied and tags is None:
                origin = read_json(state_dir / "imported.json").get("campaign")
                raise ValueError(
                    f"{state_dir.name} was copied from {origin}, which was prepared with other settings than "
                    "this campaign has (vasp, frequency or the stage INCARs of project.yaml changed in between): "
                    "its energies would not be comparable with new calculations. Restore the settings and build "
                    "the campaign again, or build it without the finished calculations (`mechanet generate --on "
                    "SURFACE --from none`)"
                )
        else:
            tags = None
        if tags is not None:
            # A copied calculation that differs from this campaign only in tags that leave the energy
            # surface alone (KPAR, NCORE, NELM, ...): its energies compare. It keeps the plan and the
            # INCARs it was prepared with, so that what it ran stays valid; a later stage of it runs
            # with them too.
            plan = read_json(existing)
            specs = plan["stages"]
            kept.append({"state_id": meta["id"], "tags": tags})
        elif existing.exists() and _comparable_plan(read_json(existing)) != _comparable_plan(plan):
            earlier = factor
            with contextlib.suppress(OSError, ValueError):
                earlier = plan_moment_factor(read_json(existing))
            if earlier != factor:
                raise ValueError(
                    f"{state_dir.name} was prepared with vasp.carried_moment_factor = "
                    f"{1 if earlier is None else earlier}, but config.json now says {1 if factor is None else factor}; "
                    "a prepared state keeps its protocol. Restore the setting, or use a new campaign for the other "
                    "factor"
                )
            had = alone
            with contextlib.suppress(OSError, ValueError):
                had = plan_first_loop(read_json(existing))
            if had != alone:
                raise ValueError(
                    f"{state_dir.name} was prepared {'with' if had else 'without'} vasp.first_loop_nelm (the first "
                    "electronic loop of a relaxation runs alone, and the atoms move only once it converged), but "
                    f"config.json now {'sets it' if alone else 'does not set it'}; a prepared state keeps its "
                    "protocol. Restore the setting (its number of steps may change), or use a new campaign"
                )
            raise ValueError(
                f"Prepared protocol changed for {state_dir.name}; use a new campaign to preserve provenance"
            )
        # the layout of the jobs against the INCARs each state runs with (a kept copy: its own)
        layout += [w for w in layout_warnings(config, specs) if w not in layout]
        if not existing.exists():
            write_json(existing, plan)
        potential = provenance = None
        if with_potcars:
            potential, provenance = assemble_potcar(campaign, meta, config)
            write_json(state_dir / "potcar_provenance.json", provenance)
        for name, spec in specs.items():
            folder = state_dir / name
            folder.mkdir(exist_ok=True)
            expected = render_incar(spec["values"])
            incar = folder / "INCAR"
            # vasp.restart = carry: the runner of a state sets ISTART, ICHARG and MAGMOM of its two
            # relaxation stages before every attempt, under the state lock (with vasp.first_loop_nelm
            # and fresh restarts: ICHARG). prepare runs without that
            # lock (submit and every refill call it while jobs run): it accepts such an INCAR as it
            # is and never writes one back, or a job would start from another INCAR than it recorded.
            if incar.exists() and incar.read_text() != expected:
                text = incar.read_text()
                if not _same_incar(text, expected) and not _is_carried_incar(name, plan, text, expected):
                    raise ValueError(f"INCAR was modified after preparation: {incar}; use a new campaign/config")
            if not incar.exists():
                atomic_text(incar, expected)
            kp = folder / "KPOINTS"
            if kp.exists() and file_hash(kp) != file_hash(kpoints):
                raise ValueError(f"KPOINTS changed in {folder}")
            if not kp.exists():
                shutil.copy2(kpoints, kp)
            if not (folder / "stage.json").exists():
                write_json(folder / "stage.json", spec)
            if name == STAGE_LOOSE and not (folder / "POSCAR").exists():
                shutil.copy2(state_dir / "POSCAR", folder / "POSCAR")
            if potential is not None:
                _link_potential(folder, potential)
            if name != STAGE_LOOSE and not (folder / "input_hashes.json").exists():
                write_json(
                    folder / "PENDING.json",
                    {
                        "geometry_source": spec["geometry_source"],
                        "restart_source": spec["restart_source"],
                        "note": "POSCAR is created by run-state from the successful preceding stage, "
                        "not this placeholder.",
                    },
                )
        if cluster_ready and not (state_dir / "run_job.sh").exists():
            write_job_script(state_dir, through="final")
        prepared.append(
            {
                "state_id": meta["id"],
                "path": str(state_dir),
                "plan_sha256": plan["sha256"],
                "potcar_ready": potential is not None,
            }
        )
    result = {"prepared": prepared, "count": len(prepared), "submitted": False}
    if kept:
        # copied calculations kept with the settings they were prepared with (see above)
        result["copies_kept"] = kept
    if layout:
        result["warnings"] = layout
    if not cluster_ready:
        result["note"] = (
            "No cluster profile in config.json, so no job scripts were written; set one with "
            "`mechanet cluster use NAME` (submit writes the job scripts)."
        )
    return result


# ---------------------------------------------------------------------------
# Locks (flock, with an atomic-mkdir fallback for file systems without flock)
# ---------------------------------------------------------------------------


def _pid_alive(pid):
    """Whether a process with this ID exists (an unreadable ID counts as alive: the lock is kept)."""
    try:
        pid = int(pid)
    except (ValueError, TypeError, OverflowError):
        return True
    if pid <= 0:
        # Not a process ID (kill() would address a process group): unreadable, on every system.
        return True
    if os.name == "nt":
        # On Windows os.kill(pid, 0) is not a probe: signal 0 is CTRL_C_EVENT, which interrupts
        # every process of the console, mechanet included. Ask the process table instead.
        return _windows_pid_alive(pid)
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except (PermissionError, OverflowError):
        return True
    return True


def _windows_pid_alive(pid):
    import ctypes
    from ctypes import wintypes

    kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
    kernel32.OpenProcess.restype = wintypes.HANDLE
    kernel32.OpenProcess.argtypes = (wintypes.DWORD, wintypes.BOOL, wintypes.DWORD)
    kernel32.GetExitCodeProcess.argtypes = (wintypes.HANDLE, ctypes.POINTER(wintypes.DWORD))
    kernel32.CloseHandle.argtypes = (wintypes.HANDLE,)
    process_query_limited_information, still_active, access_denied = 0x1000, 259, 5
    if pid > 0xFFFFFFFF:
        return True
    handle = kernel32.OpenProcess(process_query_limited_information, False, pid)
    if not handle:
        return ctypes.get_last_error() == access_denied  # it exists, but belongs to someone else
    try:
        code = wintypes.DWORD()
        if not kernel32.GetExitCodeProcess(handle, ctypes.byref(code)):
            return True
        return code.value == still_active
    finally:
        kernel32.CloseHandle(handle)


def _read_owner(lock_dir):
    try:
        return json.loads((Path(lock_dir) / "owner.json").read_text())
    except (OSError, ValueError):
        return None


def _owner_is_stale(owner, lock_dir):
    """A mkdir lock is stale only when its owner is demonstrably gone."""
    if not owner:
        try:
            age = time.time() - Path(lock_dir).stat().st_mtime
        except FileNotFoundError:
            return False
        return age > STALE_OWNERLESS_LOCK_S
    same_host = owner.get("host") == socket.gethostname()
    job = owner.get("slurm_job_id")
    if job and str(job) == os.environ.get("SLURM_JOB_ID"):
        # An earlier incarnation (requeue) or an earlier step of this very job.
        return (not _pid_alive(owner.get("pid"))) if same_host else True
    if job:
        from .slurm import job_is_active

        try:
            return not job_is_active(job)
        except (RuntimeError, OSError):
            return False
    if same_host:
        return not _pid_alive(owner.get("pid"))
    return False


def _break_stale_lock(lock_dir, stale_owner):
    lock_dir = Path(lock_dir)
    moved = lock_dir.with_name(f"{lock_dir.name}.stale.{uuid.uuid4().hex}")
    try:
        os.rename(lock_dir, moved)
    except OSError:
        return
    current = _read_owner(moved)
    if current and stale_owner and current.get("token") != stale_owner.get("token"):
        # Another process acquired the lock in between: give it back.
        with contextlib.suppress(OSError):
            os.rename(moved, lock_dir)
            return
    shutil.rmtree(moved, ignore_errors=True)


def _mkdir_lock(lock_dir, description, blocking, timeout):
    lock_dir = Path(lock_dir)
    deadline = time.monotonic() + timeout
    while True:
        try:
            os.mkdir(lock_dir)
        except FileExistsError:
            owner = _read_owner(lock_dir)
            if _owner_is_stale(owner, lock_dir):
                _break_stale_lock(lock_dir, owner)
                continue
            if not blocking or time.monotonic() >= deadline:
                raise LockBusy(
                    f"Another runner holds the lock for {description} "
                    f"(directory lock owned by {owner or 'an unknown process'})"
                ) from None
            time.sleep(0.5)
            continue
        owner = {
            "host": socket.gethostname(),
            "pid": os.getpid(),
            "slurm_job_id": os.environ.get("SLURM_JOB_ID"),
            "started_at_utc": now(),
            "token": uuid.uuid4().hex,
        }
        write_json(lock_dir / "owner.json", owner)
        return owner["token"]


def _release_mkdir_lock(lock_dir, token):
    lock_dir = Path(lock_dir)
    owner = _read_owner(lock_dir)
    if not owner or owner.get("token") != token:
        return
    moved = lock_dir.with_name(f"{lock_dir.name}.released.{uuid.uuid4().hex}")
    with contextlib.suppress(OSError):
        os.rename(lock_dir, moved)
        shutil.rmtree(moved, ignore_errors=True)


def _try_flock(handle, description, blocking, timeout):
    if fcntl is None:
        return False
    deadline = time.monotonic() + timeout
    while True:
        try:
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
            return True
        except BlockingIOError as exc:
            if not blocking or time.monotonic() >= deadline:
                raise LockBusy(f"Another runner holds the lock for {description}") from exc
            time.sleep(0.25)
        except OSError as exc:
            if exc.errno in LOCK_FALLBACK_ERRNOS:
                return False
            raise


@contextlib.contextmanager
def exclusive_lock(base, description, blocking=False, timeout=300.0):
    """flock(LOCK_EX|LOCK_NB) on ``base``; atomic ``base.d`` directory lock where flock is unsupported."""
    base = Path(base)
    handle = base.open("a+")
    try:
        has_flock = _try_flock(handle, description, blocking, timeout)
    except BaseException:
        handle.close()
        raise
    if has_flock:
        try:
            yield {"mode": "flock", "path": str(base)}
        finally:
            handle.close()
        return
    handle.close()
    lock_dir = base.with_name(base.name + ".d")
    token = _mkdir_lock(lock_dir, description, blocking, timeout)
    try:
        yield {"mode": "mkdir", "path": str(lock_dir)}
    finally:
        _release_mkdir_lock(lock_dir, token)


def _state_lock(state_dir):
    state_dir = Path(state_dir)
    return exclusive_lock(state_dir / ".run.lock", state_dir.name)


# ---------------------------------------------------------------------------
# Time limit and stop signals
# ---------------------------------------------------------------------------


def job_end_time(environ=None):
    """Allocation end (epoch s): SLURM_JOB_END_TIME, else `squeue -h -j $SLURM_JOB_ID -o %e`, else None."""
    env = os.environ if environ is None else environ
    raw = env.get("SLURM_JOB_END_TIME")
    if raw:
        try:
            return float(raw)
        except ValueError:
            pass
    job = env.get("SLURM_JOB_ID")
    if not job:
        return None
    try:
        proc = subprocess.run(
            ["squeue", "-h", "-j", str(job), "-o", "%e"],
            capture_output=True,
            text=True,
            timeout=60,
            check=False,
            env={k: v for k, v in os.environ.items() if not k.startswith("SQUEUE_")},
        )
    except (OSError, subprocess.SubprocessError):
        return None
    lines = [line.strip() for line in proc.stdout.splitlines() if line.strip()]
    if proc.returncode != 0 or not lines:
        return None
    try:
        return time.mktime(time.strptime(lines[0], "%Y-%m-%dT%H:%M:%S"))
    except ValueError:
        return None


class StopController:
    """Signal-driven graceful stop and allocation-deadline checks for one run."""

    def __init__(self, config, environ=None):
        configured = config.get("scheduler", {}).get("min_remaining_s") or {}
        if not isinstance(configured, dict):
            raise ValueError(
                "scheduler.min_remaining_s must be a mapping such as {relaxation: 1800, single_point: 5400, "
                "displacement: 2700}"
            )
        self.min_remaining = dict(DEFAULT_MIN_REMAINING_S)
        self.min_remaining.update({k: float(v) for k, v in configured.items() if k in DEFAULT_MIN_REMAINING_S})
        self.end_time = job_end_time(environ)
        env = os.environ if environ is None else environ
        try:
            self.start_time = float(env.get("SLURM_JOB_START_TIME")) if env.get("SLURM_JOB_START_TIME") else time.time()
        except ValueError:
            self.start_time = time.time()
        self.requested = None
        self.active = None
        self.events = []
        self._previous = {}

    def install(self):
        # SLURM sends SIGUSR1 before the time limit; Windows has no SIGUSR1 (and no SLURM).
        for sig in [getattr(signal, name) for name in ("SIGUSR1", "SIGTERM") if hasattr(signal, name)]:
            try:
                self._previous[sig] = signal.signal(sig, self._handle)
            except (ValueError, OSError):  # not the main thread
                pass

    def uninstall(self):
        for sig, handler in self._previous.items():
            with contextlib.suppress(ValueError, OSError):
                signal.signal(sig, handler)
        self._previous = {}

    def _handle(self, signum, frame):
        name = signal.Signals(signum).name
        self.requested = self.requested or name
        event = {"signal": name, "at_utc": now()}
        remaining = self.remaining()
        if remaining is not None:
            # A SIGTERM at (or after) the allocation end is the hard time limit; earlier, scancel or preemption.
            event["seconds_to_allocation_end"] = round(remaining, 1)
        active = self.active
        if active is not None:
            event["folder"] = str(active["folder"])
            if active["kind"] == "relaxation":
                with contextlib.suppress(OSError):
                    atomic_text(active["folder"] / "STOPCAR", "LSTOP = .TRUE.\n")
                event["stopcar"] = True
            record = active["attempt"]
            record.update(stop_requested_at_utc=event["at_utc"], stop_signal=name)
            if signum == signal.SIGTERM:
                record.update(
                    status="interrupted", reason="SIGTERM while VASP was running (time limit or cancellation)"
                )
            with contextlib.suppress(OSError, ValueError):
                write_json(active["attempt_path"], record)
        self.events.append(event)

    def remaining(self):
        return None if self.end_time is None else self.end_time - time.time()

    def check(self, kind, measured_s=None, label="the next unit"):
        if self.requested:
            raise TimeLimitReached(f"stop requested by {self.requested} before {label}")
        remaining = self.remaining()
        if remaining is None:
            return
        required = self.min_remaining[kind]
        source = f"min_remaining_s.{kind}"
        if measured_s and 1.25 * float(measured_s) > required:
            required, source = 1.25 * float(measured_s), f"measured duration of {label}, with margin"
        warning = None
        # Never demand more than an allocation can provide: that would stop every future
        # job before launch (exit 0) without anyone noticing. A requirement capped at 90%
        # of the allocation is met at the start of a fresh job, so such a stage runs one per job.
        allocation = self.end_time - self.start_time if self.end_time is not None else None
        if allocation and allocation > 0 and required > 0.9 * allocation:
            warning = (
                f"{label} needs about {required:.0f} s ({source}), more than 90% of this allocation "
                f"({allocation:.0f} s); starting it anyway"
            )
            required = 0.9 * allocation
        if remaining < required:
            raise TimeLimitReached(
                f"{max(remaining, 0):.0f} s left in the allocation; {label} needs at least {required:.0f} s ({kind})"
            )
        if warning:
            self.events.append({"warning": warning, "at_utc": now()})


# ---------------------------------------------------------------------------
# Stage evidence helpers
# ---------------------------------------------------------------------------


def _max_force(forces, mobile):
    if forces is None:
        return None
    f = np.asarray(forces, dtype=float)
    m = np.asarray(mobile, dtype=bool)
    if f.shape != m.shape or not np.isfinite(f).all():
        return None
    return float(np.max(np.linalg.norm(np.where(m, f, 0.0), axis=1)))


def _geometry_valid(path, meta):
    from .structure import read_poscar

    try:
        atoms = read_poscar(path)
        return (
            atoms.symbols == meta["symbols"]
            and np.isfinite(atoms.positions).all()
            and abs(np.linalg.det(atoms.cell)) > 1e-6
        )
    except (ValueError, OSError, IndexError, TypeError):
        return False


def _restart_evidence(folder, stage):
    """Backward-compatible wrapper: stage name -> required restart file."""
    from .results import restart_evidence

    required = {STAGE_REFINE: "CHGCAR", STAGE_STATIC: "CHGCAR", STAGE_FREQ: "WAVECAR"}.get(stage, stage)
    return restart_evidence(folder, required if required in ("CHGCAR", "WAVECAR") else None)


def _read_attempt(folder):
    path = Path(folder) / "attempt.json"
    try:
        return read_json(path) if path.exists() else {}
    except (OSError, ValueError):
        return {"status": "running", "reason": "unreadable attempt.json"}


def _first_loop_refusal(stage, result, folder):
    """Why an attempt of a relaxation stage is not accepted under vasp.first_loop_nelm, or None.

    Two cases. The first electronic loop ran alone and did not converge (or did not end
    normally): the relaxation was never started, and the reason was recorded with the attempt.
    Or the relaxation itself went on from a first loop that did not converge: its atoms were moved
    on the forces of that loop, so nothing after it is used."""
    from .results import first_loop, moved_on_first_loop

    record = first_loop(folder) or {}
    if record.get("alone") and record.get("status") in ("not_converged", "failed"):
        return record.get("reason") or "The first electronic loop, run alone, did not converge"
    if stage in RELAXATION_STAGES and moved_on_first_loop(result):
        nelm = (result.get("incar") or {}).get("NELM")
        return (
            "The first electronic loop of the relaxation did not converge"
            + (f" in NELM = {nelm} steps" if nelm else "")
            + ", and VASP moved the atoms on its forces: with vasp.first_loop_nelm such a run is not used"
        )
    return None


def _first_loop_failure(run, result):
    """Whether a relaxation run with this result is a failed attempt under vasp.first_loop_nelm:
    the state was prepared with the rule, and the run went on from a first electronic loop that
    did not converge. However such a run ended (also stopped at the time limit), it is not
    continued: the next attempt starts from the geometry it started from, after ``--retry``."""
    from .results import moved_on_first_loop

    return plan_first_loop(run.plan) and moved_on_first_loop(result)


def _acceptable(stage, result, folder, meta, spec, attempt=None, first_loop=False):
    """(accepted, reason) for the VASP run of a stage. ``first_loop``: the state was prepared with
    vasp.first_loop_nelm (:func:`_first_loop_refusal`)."""
    folder = Path(folder)
    if attempt is None:
        attempt = _read_attempt(folder)
    if first_loop:
        # first: an attempt that ended with its first loop says why, whatever VASP returned
        refusal = _first_loop_refusal(stage, result, folder)
        if refusal:
            return False, refusal
    if attempt.get("status") == "failed" and attempt.get("returncode") not in (None, 0):
        return False, f"Recorded launcher failure {attempt['returncode']} cannot be accepted as success"
    if not result.get("completed"):
        return False, "VASP did not write a normal completion footer"
    if result.get("input_hashes_valid") is False:
        return False, "Input hash mismatch: outputs do not belong to the current stage inputs"
    if stage in RELAXATION_STAGES:
        if not result.get("last_electronic_converged", False):
            return False, "Required electronic calculation(s) did not converge"
        if not _geometry_valid(folder / "CONTCAR", meta):
            return False, "Missing or incompatible final CONTCAR"
        stopped = (result.get("stopcar_present") or attempt.get("stop_requested_at_utc")) and attempt.get(
            "status"
        ) != "complete"
        if stopped and not result.get("ionic_converged"):
            # Even the loose stage must finish its own NSW/criterion; a STOPCAR stop is an interruption.
            return False, "Relaxation was stopped via STOPCAR before reaching its stopping criterion"
    elif not result.get("electronic_converged", False):
        return False, "Required electronic calculation(s) did not converge"
    if stage in (STAGE_FINAL, STAGE_REFINE):
        label = "Final geometry" if stage == STAGE_FINAL else "Refined geometry"
        if not result.get("ionic_converged"):
            return False, f"{label} did not reach its ionic convergence criterion"
        threshold = -float(spec["values"].get("EDIFFG", "0"))
        if threshold <= 0:
            return False, f"{stage} must use an explicit negative EDIFFG force threshold"
        max_force = _max_force(result.get("forces_eVA"), meta["relax_mobile"])
        if max_force is None or max_force > threshold + 1e-5:
            return False, f"{label}: movable-atom force {max_force} exceeds {threshold} eV/Angstrom"
    if stage == STAGE_FREQ and not result.get("frequency_converged", False):
        return False, "Frequency calculation lacks a complete, SCF-converged partial Hessian"
    evidence = result.get("restart_evidence") or {}
    if evidence.get("fallback"):
        return False, (
            f"VASP reported failure/fallback of required {evidence.get('required')} restart "
            f"({', '.join(evidence.get('markers', []))})"
        )
    return True, "accepted"


def _classify(relaxation, result, folder, attempt, live=False, stop_signal=None, returncode=None):
    """Interrupted (continue automatically), launcher_error (re-launch) or failed (needs --retry)."""
    folder = Path(folder)
    status = attempt.get("status")
    if status == "launcher_error":
        return "launcher_error"
    fatal = bool(result.get("fatal_errors"))
    footer = bool(result.get("completed"))
    stopcar = (folder / "STOPCAR").exists() or bool(attempt.get("stop_requested_at_utc"))
    stopped_relaxation = relaxation and stopcar and footer and not result.get("ionic_converged")
    if status == "interrupted" and not fatal:
        return "interrupted"
    if live:
        if stop_signal and not fatal and (not footer or stopped_relaxation):
            return "interrupted"
        outcar = folder / "OUTCAR"
        if returncode not in (None, 0) and (not outcar.exists() or outcar.stat().st_size == 0):
            return "launcher_error"
        if stopped_relaxation and not fatal:
            return "interrupted"
        return "failed"
    if status in ("running", None):
        # The process that recorded this attempt is gone (we hold the state lock).
        if stopped_relaxation and not fatal:
            return "interrupted"
        if not footer and not fatal and result.get("input_hashes_valid") is not False:
            return "interrupted"
    return "failed"


def _archive_counts(folder):
    counts = {"failed": 0, "interrupted": 0, "launcher_error": 0}
    archives = Path(folder) / "previous_attempts"
    if archives.is_dir():
        for path in archives.iterdir():
            if not path.is_dir() or not path.name.isdigit():
                continue
            info = {}
            with contextlib.suppress(OSError, ValueError):
                info = read_json(path / "archive.json")
            kind = info.get("kind", "failed")  # an archive without a kind is an explicit --retry failure
            counts[kind] = counts.get(kind, 0) + 1
    return counts


def _archive_attempt(folder, kind="failed", reason=None, keep_restart=()):
    """Move one attempt into previous_attempts/NNN; restart-file copies are deleted, not archived.

    ``keep_restart`` names restart files that stay in the stage folder for the attempt that
    follows (vasp.restart = carry: the CHGCAR of a stopped relaxation, which its continuation
    reads and then overwrites with its own). No second copy is made."""
    folder = Path(folder)
    archives = folder / "previous_attempts"
    archives.mkdir(exist_ok=True)
    numbers = [int(p.name) for p in archives.iterdir() if p.is_dir() and p.name.isdigit()]
    target = archives / f"{max(numbers, default=0) + 1:03d}"
    target.mkdir()
    status = _read_attempt(folder).get("status")
    removed, kept = [], []
    for name in RESTART_FILES:
        path = folder / name
        if path.is_file() or path.is_symlink():
            entry = {"name": name, "bytes": path.stat().st_size if path.exists() else 0}
            if name in keep_restart and path.is_file() and entry["bytes"]:
                kept.append(entry)
                continue
            removed.append(entry)
            path.unlink()
    keep = {"previous_attempts", "INCAR", "KPOINTS", "POTCAR", "stage.json", "PENDING.json", "units"}
    keep |= {entry["name"] for entry in kept}
    for path in list(folder.iterdir()):
        if path.name in keep:
            if path.name in ("INCAR", "KPOINTS", "stage.json"):
                shutil.copy2(path, target / path.name)
            continue
        shutil.move(str(path), str(target / path.name))
    write_json(
        target / "archive.json",
        {
            "kind": kind,
            "reason": reason,
            "attempt_status": status,
            "archived_at_utc": now(),
            "removed_restart_files": removed,
            **({"kept_restart_files": kept} if kept else {}),
        },
    )
    return target


def _verify_input_hashes(folder):
    folder = Path(folder)
    path = folder / "input_hashes.json"
    if not path.is_file():
        raise ValueError(
            f"Existing output without mechanet input provenance: {folder}; import separately or start a new state"
        )
    for name, expected in read_json(path)["files"].items():
        if name in RESTART_FILES:
            continue  # restart-file copies are verified before launch only
        current = folder / name
        if not current.is_file() or file_hash(current) != expected:
            raise ValueError(f"Input changed after this attempt: {current}; cannot reuse its output")


def unit_prune_files(config):
    """Files deleted from an accepted displacement unit (empty when pruning is disabled)."""
    freq = config.get("frequency", {})
    if not freq.get("prune_unit_outputs", True):
        return ()
    names = freq.get("unit_prune_files", list(DEFAULT_UNIT_PRUNE_FILES))
    if isinstance(names, str) or not all(isinstance(n, str) for n in names):
        raise ValueError("frequency.unit_prune_files must be a list of file names")
    bad = [n for n in names if n in PROTECTED_UNIT_FILES or not n or n in (".", "..") or any(c in n for c in "/\\*?[")]
    if bad:
        raise ValueError(
            f"frequency.unit_prune_files may not name {bad}: units are verified from OUTCAR, "
            "CONTCAR, POSCAR and their records"
        )
    return tuple(dict.fromkeys(names))


def _prune_unit(unit_dir, names):
    removed = []
    for name in names:
        path = Path(unit_dir) / name
        if path.is_file() and not path.is_symlink():
            removed.append({"name": name, "bytes": path.stat().st_size})
            path.unlink()
    return removed


def _verify_output_hashes(folder, names=OUTPUT_HASH_FILES + DRIVER_OUTPUT_FILES):
    folder = Path(folder)
    attempt = folder / "attempt.json"
    if not attempt.exists():
        return
    for name, expected in read_json(attempt).get("output_hashes", {}).items():
        if name not in names:
            continue  # restart files (and pruned unit outputs) may be deleted after acceptance
        if isinstance(expected, dict):
            expected = expected.get("sha256")
        path = folder / name
        if not path.is_file() or file_hash(path) != expected:
            raise ValueError(f"Accepted output changed after its calculation: {path}; cannot silently reuse it")


def _output_hashes(folder, names=OUTPUT_HASH_FILES):
    return {name: file_hash(Path(folder) / name) for name in names if (Path(folder) / name).is_file()}


def _finalize(folder, attempt, result, names=OUTPUT_HASH_FILES):
    """An attempt recorded as running/interrupted whose VASP run completed acceptably."""
    record = dict(attempt)
    record.update(
        status="complete",
        reason="accepted",
        result=result,
        finished_at_utc=record.get("finished_at_utc") or now(),
        output_hashes=_output_hashes(folder, names),
    )
    record["warnings"] = list(record.get("warnings", [])) + [FINALIZED_NOTE]
    write_json(Path(folder) / "attempt.json", record)
    return record


def _stage_geometry(state_dir, stage, meta, continuation=None, plan=None):
    """Write the stage POSCAR from its geometry source (plan.json; e.g. 04_static reads 03_refine/CONTCAR,
    or 02_final/CONTCAR with frequency.central = "final"). The frequency reference is always the
    04_static central geometry, never a displaced one."""
    from .structure import read_poscar, write_poscar

    relative = ((plan or {}).get("stages", {}).get(stage) or {}).get("geometry_source") or stage_sources(
        plan_mode(plan)
    )[0][stage]
    source = Path(continuation) if continuation is not None else state_dir / relative
    atoms = read_poscar(source)
    if list(atoms.symbols) != meta["symbols"]:
        raise ValueError(f"Stage geometry atom ordering changed at {source}")
    atoms.ids = list(meta["atom_ids"])
    atoms.mobile = np.asarray(meta["frequency_mobile"] if stage == STAGE_FREQ else meta["relax_mobile"], dtype=bool)
    write_poscar(state_dir / stage / "POSCAR", atoms)
    return str(source)


def _copy_restart(source, dest, known_sha=None):
    """Copy (never link) a restart file and verify the copy before launch."""
    source, dest = Path(source), Path(dest)
    if not source.is_file() or source.stat().st_size == 0:
        raise FileNotFoundError(f"A nonempty {source} is required to continue the electronic solution")
    digest = known_sha or file_hash(source)
    if dest.is_symlink():
        dest.unlink()
    shutil.copy2(source, dest)
    if file_hash(dest) != digest:
        raise ValueError(f"Copied restart file {dest} differs from {source}")
    return {"source": str(source), "bytes": source.stat().st_size, "sha256": digest}


def _continuation_geometry(relaxation, archived, result, meta, kind):
    if not relaxation:
        return None, "stage default geometry source"
    contcar, poscar = archived / "CONTCAR", archived / "POSCAR"
    steps = int(result.get("n_completed_ionic_steps") or 0)
    usable = steps >= 1 and _geometry_valid(contcar, meta)
    if kind == "failed":
        usable = usable and bool(result.get("last_electronic_converged"))
    if usable:
        return contcar, f"CONTCAR of {archived.name} after {steps} completed ionic step(s)"
    if _geometry_valid(poscar, meta):
        return poscar, f"input POSCAR of {archived.name} (no usable completed ionic step)"
    return None, "stage default geometry source"


# ---------------------------------------------------------------------------
# Stage execution
# ---------------------------------------------------------------------------


class _Run:
    """Per-run context shared by the stage functions."""

    def __init__(self, state_dir, campaign, config, plan, meta, retry, stopper, command):
        self.state_dir, self.campaign, self.config = state_dir, campaign, config
        self.plan, self.meta, self.retry, self.stopper, self.command = plan, meta, retry, stopper, command
        vasp = config.get("vasp", {})
        self.max_attempts = int(vasp.get("max_attempts", 2))
        self.max_continuations = int(vasp.get("max_continuations", 8))
        self.notes = []
        self.launches = 0
        self._hash_cache = {}

    def source_hash(self, path):
        path = Path(path)
        key = (str(path.resolve()), path.stat().st_size, path.stat().st_mtime_ns)
        if key not in self._hash_cache:
            self._hash_cache[key] = file_hash(path)
        return self._hash_cache[key]

    def attempt_record(self):
        return {
            "status": "running",
            "command": self.command,
            "started_at_utc": now(),
            "config_sha256": file_hash(self.campaign / "config.json"),
            "host": socket.gethostname(),
            "pid": os.getpid(),
            "slurm_job_id": os.environ.get("SLURM_JOB_ID"),
        }

    def launch(self, folder, kind, attempt, attempt_path=None):
        """Run the VASP command; returns (returncode, OSError or None, elapsed seconds).

        ``attempt_path``: where the record of the attempt is kept when it is not in ``folder`` (the
        first electronic loop of a stage runs in a folder of its own and belongs to the attempt
        of the stage)."""
        self.launches += 1
        self.stopper.active = {
            "folder": Path(folder),
            "kind": kind,
            "attempt": attempt,
            "attempt_path": Path(attempt_path) if attempt_path is not None else Path(folder) / "attempt.json",
        }
        started = time.time()
        try:
            with (Path(folder) / "stdout.log").open("w") as out, (Path(folder) / "stderr.log").open("w") as err:
                proc = subprocess.run(self.command, cwd=folder, stdout=out, stderr=err, check=False)
            return proc.returncode, None, time.time() - started
        except OSError as exc:
            return None, exc, time.time() - started
        finally:
            self.stopper.active = None


def _measured_seconds(folder, per_ionic_step):
    """Measured wall time from earlier attempts of this stage.

    Relaxations stop cleanly after their current ionic step, so the longest time per
    completed ionic step is what must fit; a single point cannot be cut short, so
    the longest earlier run is used. Only attempts in which VASP ended normally
    (timing footer written, including STOPCAR stops) count: a run killed at the
    walltime, possibly after hanging, would otherwise inflate the estimate until no
    allocation is ever long enough.
    """
    values = []
    archives = Path(folder) / "previous_attempts"
    paths = [p / "attempt.json" for p in archives.iterdir()] if archives.is_dir() else []
    paths.append(Path(folder) / "attempt.json")  # the attempt about to be archived, if any
    for path in paths:
        with contextlib.suppress(OSError, ValueError, TypeError, ZeroDivisionError, AttributeError):
            record = read_json(path)
            if not record.get("elapsed_s") or record.get("status") == "launcher_error":
                continue
            if not (record.get("result") or {}).get("completed"):
                continue
            if per_ionic_step:
                steps = int(record.get("result", {}).get("n_completed_ionic_steps") or 0)
                if steps:
                    values.append(float(record["elapsed_s"]) / steps)
            else:
                values.append(float(record["elapsed_s"]))
    return max(values) if values else None


def _gate_failures(record, gates, final):
    """Why 05_freq may not start, from 04_static measurements (a fresh check or a BLOCKED.json).

    Every protocol: the largest force on a frequency-active atom. frequency.central = "final"
    in addition: 04_static repeats the converged 02_final point, so its E0 and local moments must
    reproduce 02_final, or the Hessian would belong to another electronic solution than the energy.
    """
    reasons = []
    force, limit = record.get("max_active_force_eVA"), gates["max_force_eVA"]
    if force is None or float(force) > limit:
        reasons.append(
            f"static active force {force} exceeds " + (f"frequency.max_force_eVA = {limit}" if final else f"{limit}")
        )
    if final:
        if "static_minus_final_e0_eV" in record:
            shift = record["static_minus_final_e0_eV"]
            if shift is None or abs(float(shift)) > gates["max_static_e0_shift_eV"]:
                amount = f"{float(shift) * 1000:+.1f} meV" if shift is not None else "an unknown amount (E0 missing)"
                reasons.append(
                    f"04_static E0 differs from the 02_final E0 by {amount} at the same geometry "
                    f"(frequency.max_static_e0_shift_eV = {gates['max_static_e0_shift_eV']})"
                )
        change = record.get("max_moment_change_final_to_static_muB")
        if change is not None and float(change) > gates["max_moment_change_muB"]:
            reasons.append(
                f"a local moment changed by {float(change):.2f} muB from 02_final to 04_static "
                f"(frequency.max_moment_change_muB = {gates['max_moment_change_muB']})"
            )
    return reasons


def _static_force_gate(run):
    """Check 04_static before any frequency single point runs (see _gate_failures)."""
    from .results import parse_run, same_solution

    gates = frequency_gates(run.config)
    final = plan_mode(run.plan) == "final"
    static_result = parse_run(run.state_dir / STAGE_STATIC)
    max_force = _max_force(static_result.get("forces_eVA"), run.meta["frequency_mobile"])
    gate = {
        "max_active_force_eVA": max_force,
        "threshold_eVA": gates["max_force_eVA"],
        "warn_threshold_eVA": gates["warn_force_eVA"],
    }
    if final:
        gate.update(
            same_solution(parse_run(run.state_dir / STAGE_FINAL), static_result),
            max_static_e0_shift_eV=gates["max_static_e0_shift_eV"],
            max_moment_change_muB=gates["max_moment_change_muB"],
        )
    failures = _gate_failures(gate, gates, final)
    if failures:
        write_json(run.state_dir / STAGE_FREQ / "BLOCKED.json", dict(gate, reason="; ".join(failures)))
        if final:
            raise StageFailed(
                f"{run.meta['id']}: " + "; ".join(failures) + ". 04_static repeats the converged 02_final point "
                "with the same settings, so compare the forces, energies and local moments of both stages "
                "(another SCF solution?). If the difference is acceptable, raise the threshold named above and "
                "run again; otherwise leave this state out of the free energies"
            )
        raise StageFailed(f"{run.meta['id']}: {failures[0]}; inspect/reoptimize before frequencies")
    if max_force > gates["warn_force_eVA"]:
        gate["warning"] = (
            f"Static force on a frequency-active atom ({max_force:.4f} eV/A) exceeds "
            f"frequency.warn_force_eVA={gates['warn_force_eVA']}; low modes may be contaminated."
        )
        run.notes.append(gate["warning"])
    return gate


def _assess_existing(run, label, folder, relaxation, evaluate, output_names=OUTPUT_HASH_FILES):
    """Decide what to do with an existing attempt, without archiving anything yet.

    ``evaluate(attempt)`` returns (result, accepted, reason).  Returns
    ("already_complete" | "finalized", None) or ("relaunch", info); raises when the
    attempt needs --retry or a budget is exhausted.
    """
    _verify_input_hashes(folder)
    _verify_output_hashes(folder, tuple(output_names) + DRIVER_OUTPUT_FILES)
    attempt = _with_restart_check(run, folder, _read_attempt(folder))
    label = f"{run.meta['id']} {label}"
    if attempt.get("status") == "launcher_error":
        return "relaunch", {"kind": "launcher_error", "reason": attempt.get("reason"), "result": {}}
    result, accepted, reason = evaluate(attempt)
    if accepted:
        if attempt.get("status") == "complete":
            return "already_complete", None
        _finalize(folder, attempt, result, output_names)
        return "finalized", None
    kind = _classify(relaxation, result, folder, attempt)
    if kind == "interrupted" and relaxation and plan_first_loop(run.plan):
        # A stopped relaxation continues by itself, but not one that went on from a first loop that
        # did not converge: none of its steps is used, and that is for the user to see. The same
        # for an attempt whose first loop, run alone, did not converge, when its runner died
        # before it could say so in attempt.json.
        if _first_loop_refusal(Path(folder).name, result, folder):
            kind = "failed"
    counts = _archive_counts(folder)
    if kind == "interrupted":
        if counts["interrupted"] >= run.max_continuations:
            _record_verdict(folder, attempt, "interrupted", reason)
            raise StageFailed(
                f"{label}: {counts['interrupted']} automatic continuations already used "
                f"(vasp.max_continuations={run.max_continuations}); inspect walltime and "
                "convergence before continuing in a new campaign or with a larger cap"
            )
    else:
        if not run.retry:
            _record_verdict(folder, attempt, "failed", reason)
            raise StageFailed(f"{label}: {reason}. Use --retry for a recorded same-protocol attempt.")
        if counts["failed"] + 1 >= run.max_attempts:
            _record_verdict(folder, attempt, "failed", reason)
            raise StageFailed(f"Maximum recorded attempts reached for {label}")
    return "relaunch", {"kind": kind, "reason": reason, "result": result}


def _record_verdict(folder, attempt, status, reason):
    """Store the verdict on an attempt before refusing to continue it.

    An attempt left "running" by a runner that died (or without attempt.json), or one
    marked "interrupted" by a SIGTERM whose outputs then turn out to be a failure (a
    fatal VASP message), would otherwise look continuable to `submit`, and every new
    job would stop at once. Complete and failed attempts are left untouched.
    """
    stored = attempt.get("status")
    if stored == status or stored not in ("running", None, "interrupted"):
        return
    folder = Path(folder)
    path = folder / "attempt.json"
    if attempt.get("reason") == "unreadable attempt.json" and path.exists():
        os.replace(path, folder / "attempt.unreadable.json")  # keep the evidence
        attempt = {}
    write_json(
        path,
        dict(
            attempt,
            status=status,
            reason=reason,
            verdict_recorded_at_utc=now(),
            verdict_note="the runner that started this attempt had stopped; status recorded by a later run-state",
        ),
    )


def _archive_for_relaunch(run, folder, relaxation, info):
    """Archive the assessed attempt and persist where the next attempt starts from.

    continuation.json survives a stop between archiving and launching; it is removed
    once the next attempt is recorded.
    """
    folder = Path(folder)
    carry = plan_restart(run.plan) == "carry" and folder.name in CARRY_STAGES
    # The charge density of a stopped relaxation stays for its continuation; that of a failed
    # attempt is not handed on (the next attempt starts from the moments of its last sound step).
    keep = ("CHGCAR",) if carry and info["kind"] in ("interrupted", "launcher_error") else ()
    _return_first_loop_density(folder)
    with contextlib.suppress(OSError):
        # the link a runner left that was killed in its first loop: it points nowhere once it is moved
        (folder / FIRST_LOOP_FOLDER / "POTCAR").unlink()
    archived = _archive_attempt(folder, info["kind"], info["reason"], keep_restart=keep)
    if run_time_tags(run.plan, folder.name):
        # between two attempts the folder holds the prepared INCAR; the next one writes its own
        atomic_text(folder / "INCAR", _prepared_incar(run, folder.name))
    if info["kind"] == "launcher_error":
        poscar = archived / "POSCAR"
        geometry = poscar if relaxation and _geometry_valid(poscar, run.meta) else None
        why = "re-launch after a launcher error"
    elif relaxation and _first_loop_failure(run, info["result"]):
        # vasp.first_loop_nelm: every step of this attempt followed a move on the forces of a first
        # loop that did not converge. The next attempt starts where this one started.
        poscar = archived / "POSCAR"
        geometry = poscar if _geometry_valid(poscar, run.meta) else None
        why = (
            f"input POSCAR of {archived.name} (its first electronic loop did not converge: "
            "the steps after it are not used)"
        )
    else:
        geometry, why = _continuation_geometry(relaxation, archived, info["result"], run.meta, info["kind"])
    continuation = {
        "kind": info["kind"],
        "archive": archived.name,
        "geometry": str(geometry) if geometry else None,
        "why": why,
        "previous_completed_ionic_steps": info["result"].get("n_completed_ionic_steps"),
    }
    write_json(Path(folder) / "continuation.json", continuation)
    return continuation


def _free_differences(prepared, plan):
    """The INCAR tags in which a state's prepared plan and the plan of this campaign differ, when
    they differ in nothing but tags that leave the energy surface alone (vasp.ENERGY_SURFACE_FREE_TAGS:
    KPAR, NCORE, NELM, EDIFF, ALGO, LWAVE, MAGMOM, ...) and what follows from those: the overrides
    and notes of a stage, and the hash of its template file. Other tags are compared by value (500
    and 500.0 agree). None when the plans differ in anything else."""
    from .references import _tag_value
    from .vasp import ENERGY_SURFACE_FREE_TAGS

    old, new = _comparable_plan(prepared), _comparable_plan(plan)
    if {k: v for k, v in old.items() if k != "stages"} != {k: v for k, v in new.items() if k != "stages"}:
        return None
    if not isinstance(old.get("stages"), dict) or set(old["stages"]) != set(new.get("stages") or {}):
        return None
    derived = ("values", "overrides", "notes", "template_sha256")
    tags = set()
    for name, mine in new["stages"].items():
        theirs = old["stages"][name]
        if not isinstance(theirs, dict) or {k: v for k, v in mine.items() if k not in derived} != {
            k: v for k, v in theirs.items() if k not in derived
        }:
            return None
        a, b = mine.get("values") or {}, theirs.get("values") or {}
        for tag in set(a) | set(b):
            if tag in ENERGY_SURFACE_FREE_TAGS:
                if a.get(tag) != b.get(tag):
                    tags.add(tag)
            elif _tag_value(a.get(tag), tag) != _tag_value(b.get(tag), tag):
                return None
    return sorted(tags)


def _comparable_plan(plan):
    """A plan as prepare compares it with the one a state was prepared with: without its own hash,
    and without the MPI layout warning that older plans carried among the
    notes of a stage (:func:`mechanet.vasp.layout_warnings`)."""
    out = {k: v for k, v in plan.items() if k != "sha256"}
    stages = out.get("stages")
    if isinstance(stages, dict):
        out["stages"] = {
            name: (
                {**spec, "notes": [n for n in spec["notes"] if not is_layout_note(n)]}
                if isinstance(spec, dict) and isinstance(spec.get("notes"), list)
                else spec
            )
            for name, spec in stages.items()
        }
    return out


def _same_incar(text, prepared):
    """Whether an INCAR sets the same tags to the same values as the prepared one, in any order.

    The tags come in the order of the settings in config.json, which a rewrite of that file could
    change (an older `cluster use` sorted it): the same tags in another order are the same
    input, and the INCAR is kept as it is, with the hash its attempts recorded."""
    try:
        return parse_incar(text) == parse_incar(prepared)
    except ValueError:
        return False


def _is_carried_incar(stage, plan, text, prepared):
    """Whether ``text`` is the prepared INCAR of a stage with the tags a run sets to carry the
    electronic state (vasp.restart = carry: ISTART, ICHARG, MAGMOM), and nothing else changed.

    The run of an attempt writes those tags and records them with its input hashes; the one left
    by a runner that died before recording it is written anew by the next attempt. An INCAR that
    was edited after an attempt ran is caught by that attempt's recorded hash, as before.

    With vasp.first_loop_nelm and fresh restarts the one such tag is ICHARG: the relaxation reads
    the charge density of its first loop (:func:`mechanet.vasp.run_time_tags`)."""
    tags = run_time_tags(plan, stage)
    if not tags:
        return False
    try:
        mine, theirs = parse_incar(text), parse_incar(prepared)
    except ValueError:
        return False
    return {k: v for k, v in mine.items() if k not in tags} == {k: v for k, v in theirs.items() if k not in tags}


def _given_density(folder):
    """SHA-256 of the charge density the attempt in ``folder`` was started from: the one it
    carried from the run before it (vasp.restart = carry), or the one its first electronic loop
    wrote when that ran alone (vasp.first_loop_nelm). None when it was given none."""
    from .results import carried_state

    if folder is None:
        return None
    carried = ((carried_state(folder) or {}).get("density") or {}).get("sha256")
    return carried or _first_loop_density(folder)


def _first_loop_density(folder):
    """SHA-256 of the charge density that the first electronic loop of the attempt in ``folder``
    wrote when it ran alone (vasp.first_loop_nelm), or None. It is the density of the geometry
    the attempt started from: no run that starts from another geometry may read it."""
    from .results import first_loop

    return ((first_loop(folder) or {}).get("density") or {}).get("sha256")


def _first_loop_home(stage_folder, attempt_folder):
    """The folder that holds the run of the first electronic loop of the attempt recorded in
    ``attempt_folder`` (the stage folder, or one of its archived attempts): its own, or that of
    the earlier attempt whose loop it took over. None when its loop did not run alone."""
    from .results import first_loop

    record = first_loop(attempt_folder) or {}
    if not record.get("alone"):
        return None
    if record.get("reused_from"):
        return Path(stage_folder) / str(record["reused_from"])
    return Path(attempt_folder) / FIRST_LOOP_FOLDER


def _return_first_loop_density(folder):
    """Before the attempt in a stage folder is archived: a CHGCAR there that is still the one its
    first electronic loop wrote goes back to the folder of that loop.

    The relaxation was given that density and wrote none of its own (it was never started, or was
    killed). It is the density of the starting geometry, so it is not what a continuation from a
    later geometry may read; but an attempt that starts where this one started can take the loop
    over instead of running it again (:func:`_finished_first_loop`). After this the stage folder
    holds no density of a first loop: where the file cannot go back, it is deleted, and the next
    attempt runs its loop again."""
    folder = Path(folder)
    chgcar, home = folder / "CHGCAR", _first_loop_home(folder, folder)
    given = _first_loop_density(folder)
    if not given or not chgcar.is_file() or chgcar.is_symlink() or file_hash(chgcar) != given:
        return
    if home is not None and home.is_dir() and not (home / "CHGCAR").exists():
        os.replace(chgcar, home / "CHGCAR")
    else:
        chgcar.unlink()


def _refuse_given_density(path):
    """03_refine and 04_static continue the electronic solution of the stage before them from its
    CHGCAR. With vasp.restart = carry that folder can hold the density the stage was started
    from; when its accepted run wrote none of its own, that file must not pass as its result."""
    path = Path(path)
    given = _given_density(path.parent)
    if given and path.is_file() and file_hash(path) == given:
        raise FileNotFoundError(
            f"{path} is the charge density {path.parent.name} was started from, not one its run wrote; "
            "a CHGCAR of that run is required to continue the electronic solution"
        )


def _with_restart_check(run, folder, attempt):
    """The record of an attempt, with its restart check where the runner never made it.

    An attempt that carried the electronic state of another run (vasp.restart = carry) is
    compared with that run when it ends. A runner that was killed with its job, or that died
    between the end of VASP and its bookkeeping, left the record without the comparison, and
    the attempt after it compares itself with this one only: a change of state at this restart
    would be reported nowhere. The comparison is made here, from the files of the attempt, and
    stored with it."""
    from .magnetism import moment_settings
    from .results import carried_state, restart_check

    folder = Path(folder)
    if attempt.get("status") == "launcher_error":
        return attempt
    if not (folder / "attempt.json").is_file() or attempt.get("reason") == "unreadable attempt.json":
        return attempt
    if not (folder / "OUTCAR").is_file():
        return attempt
    late = "by a later run-state: the runner of this attempt stopped before it compared the two"
    record = dict(attempt)
    carried = carried_state(folder)
    if "restart_check" not in attempt and carried is not None:
        check = restart_check(
            folder, carried, run.meta["atom_ids"], run.meta["symbols"], moment_settings(run.config)["moment_change_muB"]
        )
        check["recorded"] = late
        record["restart_check"] = check
        if check["status"] == "changed":
            record["warnings"] = list(record.get("warnings", [])) + [check["text"]]
    if "first_loop_check" not in attempt:
        # the same for the comparison with the first loop that ran alone (vasp.first_loop_nelm)
        check = _first_loop_check(run, folder)
        if check is not None:
            check["recorded"] = late
            record["first_loop_check"] = check
            if check["status"] == "changed":
                record["warnings"] = list(record.get("warnings", [])) + [check["text"]]
    if record == attempt:
        return attempt
    write_json(folder / "attempt.json", record)
    return record


def _first_loop_check(run, folder):
    """Whether the relaxation in a stage folder went on in the state its first electronic loop had
    reached when that loop ran alone (vasp.first_loop_nelm): the first ionic step of the
    relaxation with a converged loop against the loop that ran alone, at the same geometry
    (:func:`mechanet.results.restart_check`). Reported, never a reason to stop: it says whether
    handing on the charge density was enough. None when the loop did not run alone, or did not
    converge."""
    from .magnetism import moment_settings
    from .results import first_loop, restart_check

    folder = Path(folder)
    record = first_loop(folder) or {}
    if not record.get("alone") or record.get("status") != "converged":
        return None
    given = {
        "source": f"{folder.name}/{record.get('reused_from') or FIRST_LOOP_FOLDER}",
        "kind": "first_loop",
        "ionic_step": 1,
        "energy_e0_eV": record.get("energy_e0_eV"),
        "moments_muB": record.get("moments_muB"),
    }
    return restart_check(
        folder, given, run.meta["atom_ids"], run.meta["symbols"], moment_settings(run.config)["moment_change_muB"]
    )


def _prepared_incar(run, stage):
    """The INCAR text prepare writes for a stage of this state: its tags in the order of the
    templates (plan.json keeps the same tags, sorted).

    A copied calculation that prepare kept with the settings it was prepared with (they differ from
    those of this campaign only in tags that leave the energy surface alone, such as KPAR) runs
    with those, the values of its plan.json, so that its INCARs agree with its plan."""
    values = stage_settings(run.campaign, run.meta, stage, run.config)["values"]
    planned = ((run.plan.get("stages") or {}).get(stage) or {}).get("values")
    if planned and planned != values and (Path(run.state_dir) / "imported.json").is_file():
        kept = {tag: planned[tag] for tag in values if tag in planned}
        kept.update({tag: value for tag, value in planned.items() if tag not in kept})
        values = kept
    return render_incar(values)


def _carry_source(run, stage, folder, continuation):
    """Where the electrons of the next attempt of ``stage`` start from: the run its geometry comes from.

    * the attempt continues an archived one from its CONTCAR: that attempt, at its last ionic
      step with a converged electronic loop. Its charge density is in the folder when it was
      stopped (not when it failed);
    * the attempt repeats the start of an archived one that completed no usable step: what that
      attempt had carried, if anything;
    * 02_final after 01_loose: 01_loose, at its last converged step;
    * 01_loose from the generated start: nothing (None), a fresh start.
    """
    from .results import carried_state, restart_endpoints

    archive = None
    if continuation and continuation.get("archive"):
        archive = Path(folder) / "previous_attempts" / str(continuation["archive"])
    geometry = Path(continuation["geometry"]) if continuation and continuation.get("geometry") else None
    stopped = bool(continuation) and continuation.get("kind") in ("interrupted", "launcher_error")
    if archive is not None and geometry is not None and geometry.name == "CONTCAR":
        return {
            "kind": "continuation",
            "source": f"{stage}/previous_attempts/{archive.name}",
            "endpoint": restart_endpoints(archive)["last"],
            "density": "own" if stopped else "failed",
            "archive": archive,
        }
    if archive is not None:
        earlier = carried_state(archive)
        if earlier is not None:
            return {
                "kind": earlier.get("kind"),
                "source": earlier.get("source"),
                "record": earlier,
                "density": "own" if stopped else "failed",
            }
    if stage == STAGE_FINAL:
        return {
            "kind": "stage",
            "source": STAGE_LOOSE,
            "endpoint": restart_endpoints(run.state_dir / STAGE_LOOSE)["last"],
            "density": "loose",
        }
    return None


def _carry_state(run, stage, folder, spec, continuation):
    """Start the next attempt of 01_loose or 02_final from the electronic state of the run its
    geometry comes from (vasp.restart = carry).

    The local moments that run printed last become MAGMOM, atom by atom (by atom ID). Its charge
    density is put in place (ICHARG = 1) when it can be relied on: the CHGCAR a stopped attempt of
    the same stage left in the folder, or that of 01_loose for 02_final when both stages use the
    same grids (:func:`mechanet.vasp.same_grid`). Where no density is handed on, the moments are
    multiplied by vasp.carried_moment_factor of the plan, if it has one: the printed moments are
    those inside the atomic spheres and add up to less than the moment of the cell. The record
    keeps the moments as they were printed, which is what the run is compared with afterwards.
    The INCAR of the attempt is written here.
    Returns the record for input_hashes.json, or None when the attempt starts fresh (the first run
    of 01_loose, or a run before which nothing was recorded).
    """
    folder = Path(folder)
    meta, values = run.meta, spec["values"]
    source = _carry_source(run, stage, folder, continuation)
    chgcar = folder / "CHGCAR"
    moments = energy = step = density = why = None
    if source is not None:
        if "record" in source:
            earlier = source["record"]
            moments, energy, step = earlier.get("moments_muB"), earlier.get("energy_e0_eV"), earlier.get("ionic_step")
        elif source["endpoint"] is not None:
            end = source["endpoint"]
            energy, step = end["energy_e0_eV"], end["ionic_step"]
            if end["magmoms"] is not None and len(end["magmoms"]) == len(meta["atom_ids"]):
                moments = {aid: float(m) for aid, m in zip(meta["atom_ids"], end["magmoms"])}
        if source["density"] == "own":
            if chgcar.is_file() and chgcar.stat().st_size > 0:
                digest = file_hash(chgcar)
                if digest == _given_density(source.get("archive")):
                    # a job that was killed wrote none: the file is the density of the attempt before
                    # it, and belongs to another step than the moments carried from this one
                    why = "the attempt before wrote no charge density of its own (the CHGCAR is the one it was given)"
                else:
                    density = {"source": str(chgcar), "bytes": chgcar.stat().st_size, "sha256": digest}
                    density["written_by"] = source["source"]
            else:
                why = "the stopped attempt left no CHGCAR"
        elif source["density"] == "loose":
            origin = run.state_dir / STAGE_LOOSE / "CHGCAR"
            if not same_grid(run.plan["stages"][STAGE_LOOSE]["values"], values):
                why = "01_loose and 02_final differ in a tag that sets the grids (PREC, ENCUT, ...)"
            elif not origin.is_file() or origin.stat().st_size == 0:
                why = "01_loose wrote no CHGCAR (LCHARG)"
            elif file_hash(origin) == _first_loop_density(run.state_dir / STAGE_LOOSE):
                # vasp.first_loop_nelm: the file is the density of the geometry 01_loose started
                # from, which its first loop wrote; the relaxation wrote none at the one it reached
                why = "01_loose wrote no CHGCAR of its own (the one in its folder is that of its first electronic loop)"
            else:
                density = _copy_restart(origin, chgcar)
                density["written_by"] = STAGE_LOOSE
        else:
            why = "the attempt before failed: its charge density is not handed on"
    if density is None and (chgcar.is_file() or chgcar.is_symlink()):
        chgcar.unlink()  # a leftover that no run may read
    spin = int(float(values.get("ISPIN", 1))) == 2
    ordered = None
    if spin and moments and all(aid in moments for aid in meta["atom_ids"]):
        ordered = [moments[aid] for aid in meta["atom_ids"]]
    prepared = _prepared_incar(run, stage)
    if ordered is None and density is None:
        atomic_text(folder / "INCAR", prepared)
        return None
    factor = plan_moment_factor(run.plan) if ordered is not None and density is None else None
    start = ordered if factor is None else scaled_moments(ordered, meta["symbols"], factor)
    carried = carried_incar(values, start, density is not None)
    tags = {tag: carried[tag] for tag in CARRIED_TAGS if tag in carried}
    atomic_text(folder / "INCAR", with_incar_tags(prepared, tags))
    record = {
        "source": source["source"],
        "kind": source["kind"],
        "ionic_step": step,
        "energy_e0_eV": energy,
        "moments_muB": moments,
        "moments_as_MAGMOM": ordered is not None,
        "density": density,
        "no_density_because": why,
        "incar": tags,
    }
    if factor is not None:
        record["moment_factor"] = factor  # MAGMOM is moments_muB times this (per element where it is a map)
    return record


def _same_start(first, second, tolerance_A=1e-6):
    """Whether two POSCAR files hold one structure (elements, cell, positions within
    ``tolerance_A``): the geometry a first electronic loop ran at, and the one an attempt starts
    from. Not their bytes: a POSCAR that is read and written again can differ in a last digit."""
    from .structure import read_poscar

    try:
        a, b = read_poscar(first), read_poscar(second)
    except (OSError, ValueError, IndexError, TypeError):
        return False
    return (
        list(a.symbols) == list(b.symbols)
        and np.allclose(a.cell, b.cell, rtol=0.0, atol=tolerance_A)
        and np.allclose(a.positions, b.positions, rtol=0.0, atol=tolerance_A)
    )


def _finished_first_loop(folder, continuation, loop_incar):
    """The run of the first electronic loop made by the attempt this one repeats, when it can stand
    for this attempt's (vasp.first_loop_nelm): it converged, with the INCAR this attempt would
    give it and at the geometry this attempt starts from, and its charge density is in its folder
    (the relaxation after it wrote none of its own: it was never started, or was killed, see
    :func:`_return_first_loop_density`). Returns the folder of that run, or None.

    Without it a job whose time limit falls between the loop and the relaxation would run the
    loop again in every job that follows."""
    from .results import first_loop, parse_run

    if not continuation or not continuation.get("archive"):
        return None
    folder = Path(folder)
    archive = folder / "previous_attempts" / str(continuation["archive"])
    record = first_loop(archive) or {}
    home = _first_loop_home(folder, archive)
    if home is None or record.get("status") != "converged":
        return None
    density = home / "CHGCAR"
    try:
        if not density.is_file() or density.is_symlink() or density.stat().st_size == 0:
            return None
        if (home / "INCAR").read_text() != loop_incar:
            return None
        if file_hash(density) != (record.get("density") or {}).get("sha256"):
            return None
    except OSError:
        return None
    if not _same_start(home / "POSCAR", folder / "POSCAR"):
        return None
    # its own files still say what the record says: a normal end, the loop converged, inputs unchanged
    result = parse_run(home)
    flags = result.get("scf_convergence_flags") or []
    return home if result.get("completed") and flags and all(flags) else None


def _run_first_loop(run, stage, folder, attempt, loop_incar, reuse, record):
    """Run the first electronic loop of an attempt of ``stage`` alone (vasp.first_loop_nelm), or
    take over the one an earlier attempt ran for the same start (``reuse``,
    :func:`_finished_first_loop`).

    VASP has no step limit of its own for the first loop and does not stop when a loop ends at
    NELM, so the loop is a VASP run by itself, in ``<stage>/first_loop``: the INCAR the
    relaxation starts its electrons with (``loop_incar``: no ionic step, its own NELM, the charge
    density written; :func:`mechanet.vasp.first_loop_tags`), the same POSCAR, KPOINTS and
    POTCAR. It belongs to the attempt of the stage, whose record a stop signal marks.

    Converged: its CHGCAR is moved into the stage folder, where the relaxation reads it
    (ICHARG = 1 in the INCAR of the stage, written before this run). ``record``, the
    ``first_loop`` entry of the attempt's input_hashes.json, is completed with what the loop
    gave. Returns None then, and otherwise how the attempt ends here, as (status, reason, return
    code): "failed" (the loop did not converge within its limit, or did not end normally; no
    atom was moved), "interrupted" or "launcher_error".
    """
    from .results import parse_run, restart_endpoints

    folder = Path(folder)
    returncode = launch_error = None
    if reuse is not None:
        home = reuse
        record["reused_from"] = home.relative_to(folder).as_posix()
    else:
        home = folder / FIRST_LOOP_FOLDER
        if home.exists():
            # No recorded attempt belongs to it: an archive that was cut while it moved the files
            # of an attempt. It is set aside next to the archives, not erased.
            archives = folder / "previous_attempts"
            archives.mkdir(exist_ok=True)
            shutil.move(str(home), str(archives / f"{FIRST_LOOP_FOLDER}.left.{uuid.uuid4().hex[:8]}"))
        home.mkdir()
        atomic_text(home / "INCAR", loop_incar)
        for name in ("POSCAR", "KPOINTS"):
            shutil.copy2(folder / name, home / name)
        _link_potential(home, (folder / "POTCAR").resolve())
        write_json(
            home / "input_hashes.json",
            {
                # the POTCAR is that of the stage (a link, taken away again below): its hash is kept
                # apart, so that the three files here verify wherever the folder is moved to
                "files": {f: file_hash(home / f) for f in ("INCAR", "POSCAR", "KPOINTS")},
                "potcar_sha256": file_hash(home / "POTCAR"),
                "first_loop_of": stage,
                "state_json_sha256": file_hash(run.state_dir / "state.json"),
                "plan_sha256": run.plan["sha256"],
                "started_at_utc": now(),
            },
        )
        try:
            returncode, launch_error, elapsed = run.launch(
                home, "single_point", attempt, attempt_path=folder / "attempt.json"
            )
        finally:
            with contextlib.suppress(OSError):
                (home / "POTCAR").unlink()
        record.update(elapsed_s=round(elapsed, 3), returncode=returncode)
    result = parse_run(home)
    flags = result.get("scf_convergence_flags") or []
    record["iterations"] = result.get("n_scf_iterations")
    chgcar = home / "CHGCAR"

    def ends(status, reason):
        """The attempt ends with its loop: ``status`` is that of the loop, and the attempt of the
        stage is failed, interrupted or a launcher error, as for any run of VASP."""
        # a density that is not that of a converged loop is read by nothing
        for name in ("CHGCAR", "CHG", "WAVECAR"):
            with contextlib.suppress(FileNotFoundError):
                (home / name).unlink()
        record.update(status=status, reason=reason)
        return ("failed" if status == "not_converged" else status), reason, returncode

    if launch_error is not None:
        return ends("launcher_error", f"Could not start the VASP launcher {run.command[0]!r}: {launch_error}")
    kept = "no atom was moved and the relaxation was not started"
    ended = bool(result.get("completed")) and bool(flags) and returncode in (None, 0)
    # A loop that used every step it was given is taken as not converged, whatever the output says
    # of it: how a loop that ended at NELM is marked differs between versions of VASP, the count
    # does not. (One that converged in its very last step is run again with more steps.)
    at_limit = not all(flags) or int(record["iterations"] or 0) >= int(record["nelm"])
    if not ended or at_limit:
        if ended:
            return ends(
                "not_converged",
                f"The first electronic loop, run alone at the starting geometry, did not converge in {record['nelm']} "
                f"steps (vasp.first_loop_nelm): {kept}. A larger vasp.first_loop_nelm in config.json gives the loop "
                "more steps at a --retry; other electronic settings (starting moments, ALGO, mixing) need new INCAR "
                "templates and a new campaign",
            )
        status = _classify(
            False, result, home, attempt, live=True, stop_signal=run.stopper.requested, returncode=returncode
        )
        if status == "interrupted":
            return ends(status, f"interrupted ({run.stopper.requested or 'stop'}) during the first electronic loop")
        if status == "launcher_error":
            return ends(
                status,
                f"VASP did not start (launcher returned {returncode}, no OUTCAR); inspect "
                f"{FIRST_LOOP_FOLDER}/stderr.log",
            )
        why = "; ".join(result.get("fatal_errors") or []) or (
            f"VASP launcher returned {returncode}"
            if returncode not in (None, 0)
            else "VASP did not write a normal completion footer"
        )
        return ends("failed", f"The first electronic loop, run alone, did not end normally ({why}): {kept}")
    if not chgcar.is_file() or chgcar.is_symlink() or chgcar.stat().st_size == 0:
        return ends("failed", f"The first electronic loop converged and wrote no charge density (CHGCAR): {kept}")
    end = restart_endpoints(home)["last"] or {}
    moments = end.get("magmoms")
    if moments is not None and len(moments) == len(run.meta["atom_ids"]):
        moments = {aid: float(m) for aid, m in zip(run.meta["atom_ids"], moments)}
    else:
        moments = None
    density = {
        "source": str(chgcar),
        "bytes": chgcar.stat().st_size,
        "sha256": file_hash(chgcar),
        "written_by": f"{stage}/{record.get('reused_from') or FIRST_LOOP_FOLDER}",
    }
    # PENDING(first-loop-wavefunctions): the density is what the relaxation gets. Its orbitals start
    # from scratch in that density; a WAVECAR of the loop would be handed on here as well.
    os.replace(chgcar, folder / "CHGCAR")
    for name in ("CHG", "WAVECAR"):  # copies of what the relaxation was given, or what nothing reads
        with contextlib.suppress(FileNotFoundError):
            (home / name).unlink()
    record.update(
        status="converged",
        energy_e0_eV=end.get("energy_e0_eV", result.get("energy_e0_eV")),
        moments_muB=moments,
        density=density,
    )
    return None


def _pending_continuation(folder):
    path = Path(folder) / "continuation.json"
    if not path.is_file():
        return None
    continuation = read_json(path)
    if continuation.get("geometry") and not Path(continuation["geometry"]).is_file():
        continuation["geometry"] = None
    return continuation


def _run_vasp_stage(run, stage):
    from .results import parse_run

    state_dir, meta = run.state_dir, run.meta
    folder = state_dir / stage
    spec = run.plan["stages"][stage]
    relaxation = stage in RELAXATION_STAGES
    kind = "relaxation" if relaxation else "single_point"
    # vasp.first_loop_nelm: no relaxation of this state goes on from a first loop that did not converge
    rule = relaxation and plan_first_loop(run.plan)

    def evaluate(attempt):
        result = parse_run(folder)
        return (result,) + _acceptable(stage, result, folder, meta, spec, attempt, first_loop=rule)

    info = None
    if any((folder / f).exists() for f in ("OUTCAR", "vasprun.xml", "stdout.log", "attempt.json")):
        action, info = _assess_existing(run, stage, folder, relaxation, evaluate)
        if action != "relaunch":
            return action
    run.stopper.check(kind, _measured_seconds(folder, per_ionic_step=relaxation), label=stage)
    gate = _static_force_gate(run) if stage == STAGE_FREQ else None
    continuation = (
        _archive_for_relaunch(run, folder, relaxation, info) if info is not None else _pending_continuation(folder)
    )
    source = _stage_geometry(state_dir, stage, meta, continuation["geometry"] if continuation else None, plan=run.plan)
    restart_files = {}
    # Electronic restart source from plan.json: 03_refine reads 02_final/CHGCAR; 04_static reads
    # 03_refine/CHGCAR (02_final/CHGCAR with frequency.central = "final"); 05_freq reads 04_static/WAVECAR.
    restart = spec.get("restart_source", stage_sources(plan_mode(run.plan))[1][stage])
    carry = plan_restart(run.plan) == "carry" and stage in CARRY_STAGES
    carried = None
    if restart and Path(restart).name == "CHGCAR":
        if (folder / "WAVECAR").exists():
            raise ValueError(f"{stage} must start from CHGCAR only; unexpected WAVECAR")
        _refuse_given_density(state_dir / restart)
        restart_files["CHGCAR"] = _copy_restart(state_dir / restart, folder / "CHGCAR")
    elif restart and Path(restart).name == "WAVECAR":
        wave = state_dir / restart
        restart_files["WAVECAR"] = _copy_restart(
            wave, folder / "WAVECAR", run.source_hash(wave) if wave.is_file() else None
        )
    elif carry:
        # vasp.restart = carry: the electrons start from the run the geometry comes from.
        if (folder / "WAVECAR").exists():
            raise ValueError(f"Unexpected WAVECAR in {folder}: no run of {stage} reads one")
        carried = _carry_state(run, stage, folder, spec, continuation)
        if carried is not None and carried["density"] is not None:
            restart_files["CHGCAR"] = carried["density"]
    else:
        # Fresh stages must never accidentally inherit an old electronic restart.
        for name in RESTART_FILES:
            if (folder / name).exists():
                raise ValueError(f"Unexpected restart file in a fresh-start stage: {folder / name}")
        if rule and stage in CARRY_STAGES:
            # the INCAR a runner left that died before it recorded its attempt may ask for a density
            atomic_text(folder / "INCAR", _prepared_incar(run, stage))
    first = loop_incar = reuse = None
    if rule and stage in CARRY_STAGES and "CHGCAR" not in restart_files:
        # vasp.first_loop_nelm: no charge density starts this run, so its first electronic loop runs
        # alone first. The relaxation will read the density of that loop: its INCAR is written now,
        # before anything is recorded, and differs from the one of the loop in ICHARG and in the
        # tags that make the loop a run without ionic step (first_loop_tags).
        nelm = first_loop_nelm(run.config)
        if nelm is None:
            raise ValueError(f"{meta['id']} was prepared with vasp.first_loop_nelm, and config.json does not set it")
        start_incar = (folder / "INCAR").read_text()
        tags = first_loop_tags(nelm)
        loop_incar = with_incar_tags(start_incar, tags)
        reuse = _finished_first_loop(folder, continuation, loop_incar)
        if reuse is None:
            # a single point cannot be stopped cleanly: it needs the time of one
            run.stopper.check("single_point", None, label=f"the first electronic loop of {stage}")
        atomic_text(folder / "INCAR", with_incar_tags(start_incar, {"ICHARG": "1"}))
        if carried is not None:
            carried["incar"] = {**carried["incar"], "ICHARG": "1"}  # the INCAR of the attempt, as recorded below
        first = {"alone": True, "status": "running", "nelm": nelm, "incar": tags}
    elif rule:
        origin = (restart_files["CHGCAR"].get("written_by") if "CHGCAR" in restart_files else None) or (
            Path(restart).parent.name if restart else None
        )
        first = {"alone": False, "because": f"the run starts from the charge density of {origin}"}
    with contextlib.suppress(FileNotFoundError):
        (folder / "STOPCAR").unlink()
    input_record = {
        "files": {f: file_hash(folder / f) for f in ("INCAR", "POSCAR", "KPOINTS", "POTCAR")},
        "restart_files": restart_files,
        "state_json_sha256": file_hash(state_dir / "state.json"),
        "plan_sha256": run.plan["sha256"],
        "geometry_source": source,
        "continuation": continuation,
        "restart_wavecar": restart_files.get("WAVECAR"),
        "restart_chgcar": restart_files.get("CHGCAR"),
        "static_force_check": gate,
        "started_at_utc": now(),
    }
    if carry:
        input_record["carried_state"] = carried  # None: this attempt started fresh
    if rule:
        input_record["first_loop"] = first  # what was done about the first electronic loop of this run
    write_json(folder / "input_hashes.json", input_record)
    for pending in (folder / "PENDING.json", folder / "BLOCKED.json"):
        with contextlib.suppress(FileNotFoundError):
            pending.unlink()
    if run.stopper.requested:
        raise TimeLimitReached(f"stop requested by {run.stopper.requested} before launching {stage}")
    attempt = run.attempt_record()
    write_json(folder / "attempt.json", attempt)
    with contextlib.suppress(FileNotFoundError):
        (folder / "continuation.json").unlink()
    if first is not None and first["alone"]:
        ended = _run_first_loop(run, stage, folder, attempt, loop_incar, reuse, first)
        if ended is None:
            restart_files["CHGCAR"] = input_record["restart_chgcar"] = first["density"]
            if run.stopper.requested:
                ended = (
                    "interrupted",
                    f"stop requested by {run.stopper.requested} after the first electronic loop had converged, "
                    "before the relaxation",
                    None,
                )
        write_json(folder / "input_hashes.json", input_record)  # with what the loop gave
        if ended is not None:
            # the attempt ends with its first loop: the relaxation was not started
            status, reason, returncode = ended
            attempt = dict(attempt)
            attempt.update(
                status=status,
                returncode=returncode,
                finished_at_utc=now(),
                reason=reason,
                result=parse_run(folder),
                restart_evidence={},
                warnings=[],
            )
            write_json(folder / "attempt.json", attempt)
            if status == "interrupted":
                raise TimeLimitReached(f"{meta['id']} {stage} {reason}; the next run continues automatically")
            if status == "launcher_error":
                raise LauncherError(
                    f"{meta['id']} {stage}: {reason}. Fix the environment; the next run re-launches "
                    "this stage without --retry and without using an attempt."
                )
            raise StageFailed(f"{meta['id']} {stage}: {reason}; subsequent stages were not started")
    returncode, launch_error, elapsed = run.launch(folder, kind, attempt)
    attempt = dict(attempt)
    result = parse_run(folder)
    accepted, reason = _acceptable(stage, result, folder, meta, spec, attempt, first_loop=rule)
    warnings = list(run.notes) if stage == STAGE_FREQ else []
    evidence = result.get("restart_evidence", {})
    if evidence.get("required") and evidence.get("verified") is None and not evidence.get("fallback"):
        warnings.append(
            "Restart input was provided, but this VASP build's successful-read message was not recognized; "
            "inspect startup output."
        )
    if (evidence.get("first_loop") or {}).get("not_read"):
        warnings.append(
            "VASP did not read the charge density of the first electronic loop: the relaxation started its "
            "electrons from scratch."
        )
    if launch_error is not None:
        status, reason = "launcher_error", f"Could not start the VASP launcher {run.command[0]!r}: {launch_error}"
    else:
        if returncode != 0 and accepted:
            accepted, reason = False, f"VASP launcher returned {returncode}"
        if accepted:
            status = "complete"
        else:
            status = _classify(
                relaxation, result, folder, attempt, live=True, stop_signal=run.stopper.requested, returncode=returncode
            )
            if status == "interrupted" and rule and _first_loop_failure(run, result):
                status = "failed"  # stopped or not, none of its steps is used (_assess_existing does the same)
            if status == "launcher_error":
                reason = f"VASP did not start (launcher returned {returncode}, no OUTCAR); inspect stderr.log"
            elif status == "interrupted":
                reason = f"interrupted ({run.stopper.requested or 'STOPCAR'}): {reason}"
    attempt.update(
        status=status,
        returncode=returncode,
        finished_at_utc=now(),
        elapsed_s=round(elapsed, 3),
        reason=reason,
        result=result,
        restart_evidence=evidence,
        warnings=warnings,
    )
    if carried is not None and launch_error is None:
        # did the run go on in the state it was given? Reported, never a reason to stop.
        from .magnetism import moment_settings
        from .results import restart_check

        check = restart_check(
            folder, carried, meta["atom_ids"], meta["symbols"], moment_settings(run.config)["moment_change_muB"]
        )
        attempt["restart_check"] = check
        if check["status"] == "changed":
            attempt["warnings"] = warnings + [check["text"]]
    if first is not None and first["alone"] and launch_error is None:
        # and in the state its first loop had reached when that ran alone? Reported as well.
        check = _first_loop_check(run, folder)
        if check is not None:
            attempt["first_loop_check"] = check
            if check["status"] == "changed":
                attempt["warnings"] = list(attempt["warnings"]) + [check["text"]]
    if status == "complete":
        attempt["output_hashes"] = _output_hashes(folder)
    write_json(folder / "attempt.json", attempt)
    if status == "complete":
        return "complete"
    if status == "interrupted":
        raise TimeLimitReached(f"{meta['id']} {stage} {reason}; the next run continues automatically")
    if status == "launcher_error":
        raise LauncherError(
            f"{meta['id']} {stage}: {reason}. Fix the environment; the next run re-launches "
            "this stage without --retry and without using an attempt."
        )
    raise StageFailed(f"{meta['id']} {stage}: {reason}; subsequent stages were not started")


# ---------------------------------------------------------------------------
# 05_freq, method "displacements"
# ---------------------------------------------------------------------------


def _unit_ids(freq_dir):
    """IDs of the displacement units of a started 05_freq (from units.json); [] when none."""
    with contextlib.suppress(OSError, ValueError, KeyError, TypeError):
        return [unit["id"] for unit in read_json(Path(freq_dir) / "units.json").get("units", [])]
    return []


def _unit_durations(units_dir):
    values = []
    if units_dir.is_dir():
        for path in units_dir.iterdir():
            with contextlib.suppress(OSError, ValueError, TypeError):
                record = read_json(path / "attempt.json")
                if record.get("status") == "complete" and record.get("elapsed_s"):
                    values.append(float(record["elapsed_s"]))
    return values


def _run_unit(run, freq_dir, unit, central, wavecar, durations):
    from .results import displaced_structure, displacement_error, unit_status
    from .structure import read_poscar, write_poscar

    unit_dir = freq_dir / "units" / unit["id"]
    label = f"{run.meta['id']} 05_freq unit {unit['id']}"
    delete_wavecar = run.config.get("frequency", {}).get("delete_wavecar_after_use", True)
    prune = unit_prune_files(run.config)

    def tidy_accepted():
        if delete_wavecar:
            with contextlib.suppress(FileNotFoundError):
                (unit_dir / "WAVECAR").unlink()
        return _prune_unit(unit_dir, prune)

    def evaluate(attempt):
        status = unit_status(unit_dir, central, unit)
        if attempt.get("status") == "failed" and attempt.get("returncode") not in (None, 0):
            return status["result"] or {}, False, f"Recorded launcher failure {attempt['returncode']}"
        return status["result"] or {}, status["done"], status["reason"]

    info = None
    if any((unit_dir / f).exists() for f in ("OUTCAR", "vasprun.xml", "stdout.log", "attempt.json")):
        try:
            action, info = _assess_existing(
                run, f"05_freq unit {unit['id']}", unit_dir, False, evaluate, output_names=UNIT_OUTPUT_HASH_FILES
            )
        except StageFailed as exc:
            # An earlier failure waiting for --retry (or an exhausted budget): skip this unit
            # without counting it against this job's failure allowance.
            raise _UnitHeld(str(exc)) from exc
        if action != "relaunch":
            tidy_accepted()
            return action
    run.stopper.check("displacement", max(durations) if durations else None, label=f"unit {unit['id']}")
    continuation = _archive_for_relaunch(run, unit_dir, False, info) if info is not None else None
    unit_dir.mkdir(parents=True, exist_ok=True)
    shutil.copy2(freq_dir / "INCAR", unit_dir / "INCAR")
    shutil.copy2(freq_dir / "KPOINTS", unit_dir / "KPOINTS")
    _link_potential(unit_dir, (freq_dir / "POTCAR").resolve())
    displaced = displaced_structure(central, unit)
    write_poscar(unit_dir / "POSCAR", displaced)
    error = displacement_error(central, read_poscar(unit_dir / "POSCAR"), unit)
    if error:
        raise ValueError(f"{label}: displaced POSCAR failed verification: {error}")
    restart = _copy_restart(wavecar, unit_dir / "WAVECAR", run.source_hash(wavecar))
    with contextlib.suppress(FileNotFoundError):
        (unit_dir / "STOPCAR").unlink()
    write_json(
        unit_dir / "input_hashes.json",
        {
            "files": {f: file_hash(unit_dir / f) for f in ("INCAR", "POSCAR", "KPOINTS", "POTCAR")},
            "restart_files": {"WAVECAR": restart},
            "restart_wavecar": restart,
            "central_poscar_sha256": file_hash(freq_dir / "POSCAR"),
            "unit": unit,
            "state_json_sha256": file_hash(run.state_dir / "state.json"),
            "plan_sha256": run.plan["sha256"],
            "continuation": continuation or _pending_continuation(unit_dir),
            "started_at_utc": now(),
        },
    )
    if run.stopper.requested:
        raise TimeLimitReached(f"stop requested by {run.stopper.requested} before unit {unit['id']}")
    attempt = run.attempt_record()
    attempt["unit"] = unit
    write_json(unit_dir / "attempt.json", attempt)
    with contextlib.suppress(FileNotFoundError):
        (unit_dir / "continuation.json").unlink()
    returncode, launch_error, elapsed = run.launch(unit_dir, "single_point", attempt)
    attempt = dict(attempt)
    status_info = unit_status(unit_dir, central, unit)
    result = status_info["result"] or {}
    accepted, reason = status_info["done"], status_info["reason"]
    warnings = []
    evidence = result.get("restart_evidence", {})
    if evidence.get("required") and evidence.get("verified") is None and not evidence.get("fallback"):
        warnings.append("WAVECAR restart was provided, but the successful-read message was not recognized.")
    if launch_error is not None:
        status, reason = "launcher_error", f"Could not start the VASP launcher {run.command[0]!r}: {launch_error}"
    else:
        if returncode != 0 and accepted:
            accepted, reason = False, f"VASP launcher returned {returncode}"
        if accepted:
            status = "complete"
        else:
            status = _classify(
                False, result, unit_dir, attempt, live=True, stop_signal=run.stopper.requested, returncode=returncode
            )
            if status == "launcher_error":
                reason = f"VASP did not start (launcher returned {returncode}, no OUTCAR)"
    attempt.update(
        status=status,
        returncode=returncode,
        finished_at_utc=now(),
        elapsed_s=round(elapsed, 3),
        reason=reason,
        result=result,
        restart_evidence=evidence,
        warnings=warnings,
    )
    if status == "complete":
        attempt["output_hashes"] = _output_hashes(unit_dir, UNIT_OUTPUT_HASH_FILES)
        attempt["pruned_outputs"] = tidy_accepted()
    write_json(unit_dir / "attempt.json", attempt)
    if status == "complete":
        durations.append(elapsed)
        return "complete"
    if status == "interrupted":
        raise TimeLimitReached(f"{label} interrupted ({run.stopper.requested}); the next run continues it")
    if status == "launcher_error":
        raise LauncherError(f"{label}: {reason}. Fix the environment; the next run re-launches without --retry.")
    raise _UnitFailure(f"{label}: {reason}. Use --retry for a recorded same-protocol attempt.")


def _run_freq_displacements(run):
    from .results import compute_displacement_frequencies, displacement_units, parse_run
    from .structure import read_poscar

    state_dir, meta = run.state_dir, run.meta
    folder = state_dir / STAGE_FREQ
    spec = run.plan["stages"][STAGE_FREQ]
    unit_prune_files(run.config)  # reject an unsafe prune list before any unit runs
    driver = _read_attempt(folder)
    if driver.get("status") == "complete":
        _verify_input_hashes(folder)
        _verify_output_hashes(folder)
        result = parse_run(folder)
        if result["frequency_converged"]:
            return "already_complete"
        raise RuntimeError(
            f"{meta['id']} 05_freq is recorded complete but its displacement set no longer "
            f"verifies: {result['warnings'][:3]}"
        )
    wavecar = state_dir / STAGE_STATIC / "WAVECAR"
    if (folder / "input_hashes.json").exists():
        _verify_input_hashes(folder)
        record = read_json(folder / "input_hashes.json")
        static_poscar = state_dir / STAGE_STATIC / "POSCAR"
        if record.get("central_source_sha256") and file_hash(static_poscar) != record["central_source_sha256"]:
            raise ValueError(f"{meta['id']}: 04_static/POSCAR changed after the displacement set was started")
    else:
        run.stopper.check("displacement", None, label="05_freq set-up")
        gate = _static_force_gate(run)
        source = _stage_geometry(state_dir, STAGE_FREQ, meta, plan=run.plan)
        if not wavecar.is_file() or wavecar.stat().st_size == 0:
            raise FileNotFoundError(f"A nonempty {wavecar} is required to continue the electronic solution")
        write_json(
            folder / "input_hashes.json",
            {
                "files": {f: file_hash(folder / f) for f in ("INCAR", "POSCAR", "KPOINTS", "POTCAR")},
                "restart_files": {
                    "WAVECAR": {
                        "source": str(wavecar),
                        "bytes": wavecar.stat().st_size,
                        "sha256": run.source_hash(wavecar),
                    }
                },
                "central_source_sha256": file_hash(state_dir / STAGE_STATIC / "POSCAR"),
                "state_json_sha256": file_hash(state_dir / "state.json"),
                "plan_sha256": run.plan["sha256"],
                "geometry_source": source,
                "static_force_check": gate,
                "method": "displacements",
                "displacement_A": spec["displacement_A"],
                "started_at_utc": now(),
            },
        )
        for pending in (folder / "PENDING.json", folder / "BLOCKED.json"):
            with contextlib.suppress(FileNotFoundError):
                pending.unlink()
    central = read_poscar(folder / "POSCAR")
    units = displacement_units(central, spec["displacement_A"])
    plan_units = {"schema_version": 1, "displacement_A": spec["displacement_A"], "units": units}
    if (folder / "units.json").exists() and read_json(folder / "units.json") != plan_units:
        raise ValueError(f"{meta['id']}: 05_freq/units.json does not match the central geometry and mask")
    if not (folder / "units.json").exists():
        write_json(folder / "units.json", plan_units)
    driver = {
        "status": "running",
        "method": "displacements",
        "started_at_utc": driver.get("started_at_utc") or now(),
        "n_units": len(units),
        "host": socket.gethostname(),
        "slurm_job_id": os.environ.get("SLURM_JOB_ID"),
    }
    durations = _unit_durations(folder / "units")
    failures, held, completed = [], [], []
    max_failures = int(run.config.get("frequency", {}).get("max_unit_failures_per_job", 3))

    def progress(status, **extra):
        done = sum(1 for u in units if _read_attempt(folder / "units" / u["id"]).get("status") == "complete")
        driver.update(status=status, n_units_complete=done, updated_at_utc=now(), **extra)
        write_json(folder / "attempt.json", driver)

    progress("running")
    pending = [u["id"] for u in units if _read_attempt(folder / "units" / u["id"]).get("status") != "complete"]
    if pending and (not wavecar.is_file() or wavecar.stat().st_size == 0):
        progress("incomplete", error=f"{wavecar} missing")
        raise FileNotFoundError(f"A nonempty {wavecar} is required for the {len(pending)} remaining displacement units")
    try:
        for unit in units:
            try:
                if _run_unit(run, folder, unit, central, wavecar, durations) in ("complete", "finalized"):
                    completed.append(unit["id"])
            except _UnitHeld as exc:
                held.append(str(exc))
            except _UnitFailure as exc:
                failures.append(str(exc))
                if len(failures) >= max_failures:
                    break
    except TimeLimitReached:
        progress("incomplete", failures=failures, held=held, completed_this_run=len(completed))
        raise
    except BaseException as exc:
        progress("incomplete", failures=failures, held=held, completed_this_run=len(completed), error=str(exc))
        raise
    if failures or held:
        progress("failed_units", failures=failures, held=held, completed_this_run=len(completed))
        waiting = f" and {len(held)} earlier unit failure(s) wait for --retry" if held else ""
        raise StageFailed(
            f"{meta['id']} 05_freq: {len(failures)} displacement unit(s) failed in this run{waiting}; "
            "they need attention: " + " | ".join((failures + held)[:3])
        )
    report, _ = compute_displacement_frequencies(folder)
    if not report["complete"]:
        progress("incomplete", error="units accepted but Hessian incomplete")
        raise RuntimeError(f"{meta['id']} 05_freq: Hessian incomplete after all units: {report['warnings'][:3]}")
    gate = read_json(folder / "input_hashes.json").get("static_force_check") or {}
    report["static_force_check"] = gate
    if gate.get("warning"):
        report["warnings"].append(gate["warning"])
    write_json(folder / "frequencies.json", report)
    result = parse_run(folder)
    if not result["frequency_converged"]:
        progress("incomplete", error="frequency set did not verify")
        raise RuntimeError(f"{meta['id']} 05_freq: displacement frequencies did not verify: {result['warnings'][:3]}")
    driver.update(
        status="complete",
        finished_at_utc=now(),
        reason="accepted",
        output_hashes=_output_hashes(folder, DRIVER_OUTPUT_FILES),
        result={
            "frequencies_cm1": result["frequencies_cm1"],
            "n_displacements_done": result["n_displacements_done"],
            "mass_source": result["mass_source"],
            "warnings": result["warnings"],
        },
    )
    driver["n_units_complete"] = len(units)
    write_json(folder / "attempt.json", driver)
    return "complete"


# ---------------------------------------------------------------------------
# Entry points
# ---------------------------------------------------------------------------


def run_state(state_dir, through="final", execute=False, retry=False):
    """Run selected state stages synchronously inside a compute allocation.

    Interrupted stages continue automatically; --retry archives and retries an
    unsuccessful stage using unchanged settings, at most vasp.max_attempts total.
    It never invents new convergence parameters.  A stop signal or an exhausted
    allocation ends the run with status "incomplete_time_limit" (not an error).
    """
    state_dir = Path(state_dir).resolve()
    campaign = find_campaign(state_dir)
    config = read_json(campaign / "config.json")
    through = resolve_through(through, config)
    stages = protocol_stages(config)
    wanted = stages[: stages.index(through) + 1]
    command = config.get("vasp", {}).get("command")
    if not command:
        raise ValueError(
            "No VASP launch command: set vasp_command in the cluster profile (e.g. "
            "[mpirun, -n, '128', vasp_std]) and regenerate or edit <campaign>/config.json"
        )
    if not isinstance(command, list) or not all(isinstance(v, str) for v in command):
        raise ValueError("vasp.command must be an explicit list of executable/arguments, not shell text")
    if execute:
        from .clusters import expand_command

        command = expand_command(command)
    if not execute:
        return {
            "state_id": state_dir.name,
            "execute": False,
            "stages": list(wanted),
            "command": command,
            "note": "No VASP process started; run inside a compute allocation with --execute.",
        }
    stopper = StopController(config)
    stopper.install()  # early: SIGUSR1's default action would terminate the runner
    if os.environ.get("SLURM_JOB_ID") and (campaign / "refill.json").is_file():
        with contextlib.suppress(Exception):
            from .slurm import note_job_started

            note_job_started(campaign, os.environ["SLURM_JOB_ID"])
    record = failure = None
    try:
        record = _run_locked(state_dir, campaign, config, through, wanted, retry, command, stopper)
        return record
    except BaseException as exc:
        failure = exc
        raise
    finally:
        # Top the campaign up to its job cap (docs/user-guide/cluster.md, "Refill"). The stop handlers stay
        # installed meanwhile, so a late SIGUSR1/SIGTERM cannot kill a finished run, and a
        # SIGTERM stops further submissions (except the time limit's: that job is continued).
        # Nothing here may replace the run's own result.
        with contextlib.suppress(Exception):
            if (campaign / "refill.json").is_file():
                from .slurm import refill_after_run

                refill_after_run(
                    campaign,
                    state_dir,
                    record,
                    failure,
                    stop_check=lambda: any(e.get("signal") == "SIGTERM" for e in stopper.events),
                )
        stopper.uninstall()


def _run_locked(state_dir, campaign, config, through, wanted, retry, command, stopper):
    with _state_lock(state_dir) as lock:
        prepare(campaign, [state_dir.name], with_potcars=True)
        meta = _state_validation(state_dir, config)
        plan = read_json(state_dir / "plan.json")
        record = {
            "state_id": meta["id"],
            "through": through,
            "started_at_utc": now(),
            "stages": [],
            "status": "running",
            "host": socket.gethostname(),
            "slurm_job_id": os.environ.get("SLURM_JOB_ID"),
            "config_sha256": file_hash(campaign / "config.json"),
            "lock": lock["mode"],
            "allocation_end_utc": (
                dt.datetime.fromtimestamp(stopper.end_time, dt.timezone.utc).isoformat() if stopper.end_time else None
            ),
        }
        write_json(state_dir / "run.json", record)
        run = _Run(state_dir, campaign, config, plan, meta, retry, stopper, command)
        current = None
        try:
            for stage in wanted:
                current = stage
                if stage == STAGE_FREQ and plan["stages"][stage].get("method") == "displacements":
                    outcome = _run_freq_displacements(run)
                else:
                    outcome = _run_vasp_stage(run, stage)
                record["stages"].append({"stage": stage, "status": outcome})
                write_json(state_dir / "run.json", record)
            record.update(status="complete", finished_at_utc=now(), vasp_launches=run.launches, signals=stopper.events)
        except TimeLimitReached as exc:
            record.update(
                status="incomplete_time_limit",
                stopped_stage=current,
                reason=str(exc),
                finished_at_utc=now(),
                signals=stopper.events,
                vasp_launches=run.launches,
            )
        except BaseException as exc:
            kind = (
                "stage" if isinstance(exc, StageFailed) else "launcher" if isinstance(exc, LauncherError) else "other"
            )
            record.update(
                status="failed",
                failed_stage=current,
                reason=str(exc),
                finished_at_utc=now(),
                signals=stopper.events,
                vasp_launches=run.launches,
                failure_kind=kind,
            )
            write_json(state_dir / "run.json", record)
            raise
        write_json(state_dir / "run.json", record)
        return record


def _stage_complete(folder):
    return _read_attempt(folder).get("status") == "complete"


def _attempt_verdict(folder, label, retry, max_attempts, max_continuations):
    """(status, reason) when an existing attempt cannot continue without the user, else (None, None)."""
    attempt = _read_attempt(folder)
    status = attempt.get("status")
    if status not in ("failed", "interrupted"):
        return None, None  # absent, launcher_error, running (dead runner: the runner decides) or complete
    counts = _archive_counts(folder)
    if status == "interrupted":
        if counts["interrupted"] >= max_continuations:
            return "skipped_exhausted", (
                f"{label}: {counts['interrupted']} automatic continuations used "
                f"(vasp.max_continuations={max_continuations})"
            )
        return None, None
    if counts["failed"] + 1 >= max_attempts:
        return "skipped_exhausted", f"{label}: all vasp.max_attempts={max_attempts} attempts used"
    if not retry:
        return "skipped_needs_retry", f"{label} failed: {attempt.get('reason') or 'see attempt.json'}; use --retry"
    return None, None


def submission_check(state_dir, through, retry=False, config=None):
    """Would a job for this state make progress now?  Read-only mirror of the runner's rules.

    Nothing is run, archived, finalized or hashed. Returns a dict with ``action``
    ("submit", "skip" or "complete"), ``status`` (for a skip: skipped_needs_retry,
    skipped_exhausted or skipped_blocked), ``stage``, ``reason``, ``progress`` (the
    state has attempts in any stage) and ``rank`` (2 x index of the stage a job would
    run next, +1 when that stage has already started): `submit` runs the highest first.
    """
    state_dir = Path(state_dir)
    if config is None:
        config = read_json(find_campaign(state_dir) / "config.json")
    vasp = config.get("vasp", {})
    max_attempts = int(vasp.get("max_attempts", 2))
    max_continuations = int(vasp.get("max_continuations", 8))
    through = resolve_through(through, config)
    stages = protocol_stages(config)
    started = any((state_dir / stage / "attempt.json").is_file() for stage in STAGES)

    def answer(action, status, stage, reason=None, progress=started, begun=False):
        return {
            "action": action,
            "status": status,
            "stage": stage,
            "reason": reason,
            "progress": progress,
            "rank": 2 * STAGES.index(stage) + int(bool(begun)),
        }

    for stage in stages[: stages.index(through) + 1]:
        folder = state_dir / stage
        if _stage_complete(folder):
            continue
        if stage == STAGE_FREQ:
            plan = {}
            with contextlib.suppress(OSError, ValueError):
                plan = read_json(state_dir / "plan.json")
            blocked = folder / "BLOCKED.json"
            if blocked.is_file():
                info = {}
                with contextlib.suppress(OSError, ValueError):
                    info = read_json(blocked)
                # The recorded 04_static measurements against the current thresholds (raising one releases it).
                final = (plan_mode(plan) if plan else central_mode(config)) == "final"
                failures = _gate_failures(info, frequency_gates(config), final)
                if failures:
                    return answer("skip", "skipped_blocked", stage, "; ".join(failures))
            method = (plan.get("stages", {}).get(STAGE_FREQ) or {}).get(
                "method", config.get("frequency", {}).get("method", "displacements")
            )
            if method == "displacements":
                units = []
                with contextlib.suppress(OSError, ValueError):
                    units = read_json(folder / "units.json").get("units", [])
                runnable, waiting = 0, []
                for unit in units:
                    unit_dir = folder / "units" / unit["id"]
                    if _stage_complete(unit_dir):
                        continue
                    status, reason = _attempt_verdict(
                        unit_dir, f"unit {unit['id']}", retry, max_attempts, max_continuations
                    )
                    if status is None:
                        runnable += 1
                    else:
                        waiting.append((status, reason))
                if units and not runnable and waiting:
                    status = (
                        "skipped_needs_retry"
                        if any(s == "skipped_needs_retry" for s, _ in waiting)
                        else "skipped_exhausted"
                    )
                    return answer(
                        "skip",
                        status,
                        stage,
                        f"{len(waiting)} displacement unit(s) wait: " + "; ".join(r for _, r in waiting[:3]),
                        True,
                    )
                return answer(
                    "submit",
                    "runnable",
                    stage,
                    progress=started or bool(units),
                    begun=bool(units) or (folder / "attempt.json").is_file(),
                )
        status, reason = _attempt_verdict(folder, stage, retry, max_attempts, max_continuations)
        if status:
            return answer("skip", status, stage, reason, True)
        return answer(
            "submit",
            "runnable",
            stage,
            begun=(folder / "attempt.json").is_file() or (folder / "continuation.json").is_file(),
        )
    return answer("complete", "complete", through, progress=True)


def remaining_displacements(state_dir, config=None):
    """Displacement single points 05_freq still has to run (method "displacements"); None otherwise."""
    state_dir = Path(state_dir)
    if config is None:
        config = read_json(find_campaign(state_dir) / "config.json")
    folder = state_dir / STAGE_FREQ
    plan = {}
    with contextlib.suppress(OSError, ValueError):
        plan = read_json(state_dir / "plan.json")
    method = (plan.get("stages", {}).get(STAGE_FREQ) or {}).get(
        "method", config.get("frequency", {}).get("method", "displacements")
    )
    if method != "displacements":
        return None
    if _stage_complete(folder):
        return 0
    units = []
    with contextlib.suppress(OSError, ValueError):
        units = read_json(folder / "units.json").get("units", [])
    if units:
        return sum(1 for unit in units if not _stage_complete(folder / "units" / unit["id"]))
    meta = read_json(state_dir / "state.json")
    return 2 * sum(1 for row in meta["frequency_mobile"] for flag in row if flag)  # +h and -h per coordinate


def cleanup(campaign, selection=None, execute=False):
    """List (dry run) or delete WAVECAR/CHGCAR files that no pending downstream stage needs,
    and the bulky outputs of accepted displacement units (frequency.prune_unit_outputs)."""
    campaign = Path(campaign).resolve()
    config = read_json(campaign / "config.json")
    prune, mode = unit_prune_files(config), central_mode(config)
    report = {"execute": execute, "states": [], "skipped_running": [], "total_bytes": 0, "n_files": 0}
    for state_dir in state_directories(campaign, selection):
        # A dry run writes nothing, not even a lock file: a runner that holds a state's lock has
        # made the file, so where there is none no runner is at work, and listing needs no lock.
        unlocked = not execute and not (state_dir / ".run.lock").exists()
        try:
            with contextlib.nullcontext() if unlocked else _state_lock(state_dir):
                files = _cleanup_candidates(state_dir, prune, mode)
                for item in files:
                    if execute:
                        with contextlib.suppress(FileNotFoundError):
                            Path(item["path"]).unlink()
                if files:
                    size = sum(item["bytes"] for item in files)
                    report["states"].append({"state_id": state_dir.name, "files": files, "bytes": size})
                    report["total_bytes"] += size
                    report["n_files"] += len(files)
        except LockBusy:
            report["skipped_running"].append(state_dir.name)
    return report


def _restart_consumers(mode):
    """{(stage, restart file): the stage that still needs it}, from the protocol's restart sources.

    A restart file is needed until the stage that reads it is complete; the copy inside the
    reading stage is needed until that stage itself is complete.
    """
    needed = {}
    for stage, source in stage_sources(mode)[1].items():
        if source:
            upstream, name = source.split("/")
            needed[(upstream, name)] = stage
            needed.setdefault((stage, name), stage)
    return needed


def _cleanup_candidates(state_dir, prune=(), mode="refine"):
    done = {stage: _stage_complete(state_dir / stage) for stage in STAGES}
    plan = {}
    with contextlib.suppress(OSError, ValueError):
        plan = read_json(state_dir / "plan.json")
    # refine: 02_final/CHGCAR until 03_refine, 03_refine/CHGCAR until 04_static; final: 02_final/CHGCAR
    # until 04_static; 04_static/WAVECAR until 05_freq. A prepared state follows its plan.json.
    needed_until = _restart_consumers(plan_mode(plan) if plan else mode)
    if plan and plan_restart(plan) == "carry":
        # vasp.restart = carry: 02_final may read the density of 01_loose, and a continuation
        # reads the one its stopped attempt left in the stage folder
        needed_until.setdefault((STAGE_LOOSE, "CHGCAR"), STAGE_FINAL)
    if plan and plan_first_loop(plan):
        # vasp.first_loop_nelm: until 01_loose is done, the density in its folder can be the one its
        # first loop wrote, which an attempt that starts again from the same geometry takes over
        needed_until.setdefault((STAGE_LOOSE, "CHGCAR"), STAGE_LOOSE)
    candidates, seen = [], set()

    def add(path, why):
        if path.is_file() and not path.is_symlink() and str(path) not in seen:
            seen.add(str(path))
            candidates.append({"path": str(path), "bytes": path.stat().st_size, "reason": why})

    for stage in STAGES:
        folder = state_dir / stage
        if not folder.is_dir():
            continue
        for name in RESTART_FILES:
            consumer = needed_until.get((stage, name))
            if consumer is None:
                add(folder / name, "no stage reads this file")
            elif done[consumer]:
                add(folder / name, f"{consumer} is complete")
        # The charge density of a first electronic loop that ran alone (vasp.first_loop_nelm) stays
        # with an archived attempt only when its relaxation wrote none of its own. The attempt
        # that follows can take that loop over, so it is kept while one is waiting to start.
        waiting = (folder / "continuation.json").is_file()
        for archived in folder.glob("previous_attempts/*"):
            for name in RESTART_FILES:
                add(archived / name, "archived attempt")
                if not waiting:
                    add(archived / FIRST_LOOP_FOLDER / name, "first loop of an archived attempt")
        units = folder / "units"
        if stage == STAGE_FREQ and units.is_dir():
            static_wave = (state_dir / STAGE_STATIC / "WAVECAR").is_file()
            for unit_dir in sorted(units.iterdir()):
                accepted = _stage_complete(unit_dir)
                for name in RESTART_FILES:
                    if name == "WAVECAR" and not (accepted or static_wave):
                        continue
                    add(unit_dir / name, "unit complete" if accepted else "redundant copy of 04_static/WAVECAR")
                if accepted:
                    for name in prune:
                        add(unit_dir / name, "bulky output of an accepted unit (frequency.unit_prune_files)")
                for archived in unit_dir.glob("previous_attempts/*"):
                    for name in RESTART_FILES:
                        add(archived / name, "archived attempt")
    return candidates
