"""VASP stage protocols and input writing.

Every state runs through staged calculations built from the user's own INCAR templates
(``inputs/INCAR_loose`` and ``inputs/INCAR_final`` of the campaign):

======== ===================================================================
01_loose preliminary relaxation (the loose template)
02_final final relaxation (the final template); writes the magnetic CHGCAR
03_refine short re-relaxation with reciprocal-space projectors (protocol "refine" only)
04_static single point that seeds the frequency displacements
05_freq  restartable finite-difference partial Hessian (or VASP IBRION=5)
======== ===================================================================

``frequency.central`` selects the protocol: ``"final"`` (frequencies at the 02_final
geometry with the 02_final Hamiltonian; node energy = 02_final E0) or ``"refine"`` (the
default; node energy = 04_static E0 after 03_refine). Every generated stage records its
values, overrides and reasons in ``stage.json``. No licensed PAW data are bundled.

``vasp.restart`` says how the electrons of 01_loose and 02_final start when a run follows
another (02_final after 01_loose, a continuation after the time limit, a retry): ``"fresh"``
(the default: from atomic densities and the configured MAGMOM, every time) or ``"carry"``
(from the local moments, and where it can be read the charge density, of the run the geometry
comes from; see :func:`carried_incar` and ``runner._carry_state``).

``vasp.first_loop_nelm`` keeps a relaxation from moving its atoms on a first electronic loop
that did not converge. VASP has no tag for that: NELM caps the electronic steps of an ionic
step, and the forces are computed and the atoms moved whether the loop converged or not. With
the key, a run of 01_loose or 02_final that starts without a charge density runs that loop
alone first (:func:`first_loop_tags`, at most that many steps), and the relaxation starts from
its charge density once it converged (``runner._run_first_loop``).
"""

from __future__ import annotations

import hashlib
import re
import time
from pathlib import Path

from .fileio import atomic_bytes, file_hash, read_json, write_json

STAGES = ("01_loose", "02_final", "03_refine", "04_static", "05_freq")
STAGE_LOOSE, STAGE_FINAL, STAGE_REFINE, STAGE_STATIC, STAGE_FREQ = STAGES
RELAXATION_STAGES = (STAGE_LOOSE, STAGE_FINAL, STAGE_REFINE)
THROUGH_NAMES = {
    "loose": STAGE_LOOSE,
    "final": STAGE_FINAL,
    "refine": STAGE_REFINE,
    "static": STAGE_STATIC,
    "freq": STAGE_FREQ,
}
FREQUENCY_METHODS = ("displacements", "vasp_ibrion5")
CENTRAL_MODES = ("refine", "final")
GEOMETRY_SOURCE = {
    STAGE_LOOSE: "POSCAR",
    STAGE_FINAL: f"{STAGE_LOOSE}/CONTCAR",
    STAGE_REFINE: f"{STAGE_FINAL}/CONTCAR",
    STAGE_STATIC: f"{STAGE_REFINE}/CONTCAR",
    STAGE_FREQ: f"{STAGE_STATIC}/POSCAR",
}
RESTART_SOURCE = {
    STAGE_LOOSE: None,
    STAGE_FINAL: None,
    STAGE_REFINE: f"{STAGE_FINAL}/CHGCAR",
    STAGE_STATIC: f"{STAGE_REFINE}/CHGCAR",
    STAGE_FREQ: f"{STAGE_STATIC}/WAVECAR",
}
FINAL_GEOMETRY_SOURCE = {
    **{k: v for k, v in GEOMETRY_SOURCE.items() if k != STAGE_REFINE},
    STAGE_STATIC: f"{STAGE_FINAL}/CONTCAR",
}
FINAL_RESTART_SOURCE = {
    **{k: v for k, v in RESTART_SOURCE.items() if k != STAGE_REFINE},
    STAGE_STATIC: f"{STAGE_FINAL}/CHGCAR",
}
NON_SCF_ALGOS = frozenset(
    {
        "EIGENVAL",
        "EXACT",
        "NONE",
        "NOTHING",
        "CHI",
        "G0W0",
        "GW0",
        "GW",
        "SCGW0",
        "SCGW",
        "EVGW0",
        "EVGW",
        "QPGW0",
        "QPGW",
        "ACFDT",
        "ACFDTR",
        "RPA",
        "RPAR",
        "BSE",
        "TDHF",
        "TIMEEV",
        "CRPA",
    }
)
# With frequency.central = "final", 04_static and 05_freq may differ from 02_final only in
# these tags (restart, SCF tolerance and algorithm, symmetry, ionic control, output and
# parallelization); every other tag defines the energy surface and must be identical.
FINAL_HAMILTONIAN_FREE_TAGS = frozenset(
    {
        "SYSTEM",
        "ISTART",
        "ICHARG",
        "EDIFF",
        "EDIFFG",
        "NELM",
        "NELMIN",
        "NELMDL",
        "ISYM",
        "IBRION",
        "NSW",
        "POTIM",
        "NFREE",
        "ISIF",
        "LWAVE",
        "LCHARG",
        "LMAXMIX",
        "LAECHG",
        "LVTOT",
        "LVHAR",
        "LORBIT",
        "LELF",
        "NWRITE",
        "LDAUPRINT",
        "ALGO",
        "AMIX",
        "BMIX",
        "AMIX_MAG",
        "BMIX_MAG",
        "AMIN",
        "IMIX",
        "MAXMIX",
        "INIMIX",
        "MIXPRE",
        "WC",
        "TIME",
        "IWAVPR",
        "NCORE",
        "NPAR",
        "KPAR",
        "NSIM",
        "LPLANE",
        "LSCALU",
        "LSCALAPACK",
        "NBLOCK",
        "KBLOCK",
    }
)
# Tags that leave the energy surface of a relaxation alone: those above and the starting moments,
# which choose where it starts. Two campaigns that differ only in them compare (mechanet record), and
# prepare keeps a copied calculation that differs from its campaign only in them.
ENERGY_SURFACE_FREE_TAGS = FINAL_HAMILTONIAN_FREE_TAGS | frozenset({"MAGMOM"})
F_ELEMENTS = frozenset("La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Ac Th Pa U Np Pu Am Cm".split())
RESTART_MODES = ("fresh", "carry")
# The stages vasp.restart acts on. The later stages continue a density by protocol (RESTART_SOURCE).
CARRY_STAGES = ("01_loose", "02_final")
# The tags a run that carries the electronic state changes in the prepared INCAR of its stage.
CARRIED_TAGS = ("ISTART", "ICHARG", "MAGMOM")
# The folder, inside a stage folder, of the run of the first electronic loop alone
# (vasp.first_loop_nelm), and the one tag the relaxation after it changes in its INCAR.
FIRST_LOOP_FOLDER = "first_loop"
FIRST_LOOP_TAGS = ("ICHARG",)
# The step limit `mechanet init` writes for vasp.first_loop_nelm. A loop that starts from atomic
# densities needs more steps than the loops after it; VASP's own default for every loop is 60.
# A starting value, not a fitted one.
DEFAULT_FIRST_LOOP_NELM = 200
MAX_FIRST_LOOP_NELM = 10000
# INCAR tags that set the FFT grids and the spin treatment of a run. A charge density is handed
# from one run to the next only when they are the same in both: VASP does not document what it
# does with a CHGCAR written on another grid.
GRID_TAGS = (
    "ENCUT",
    "ENAUG",
    "PREC",
    "NGX",
    "NGY",
    "NGZ",
    "NGXF",
    "NGYF",
    "NGZF",
    "ADDGRID",
    "ISPIN",
    "LNONCOLLINEAR",
    "LSORBIT",
)
FORCE_GATE_DEFAULTS = {"refine": (0.03, 0.02), "final": (0.035, 0.03)}
DEFAULT_MAX_STATIC_E0_SHIFT_EV = 0.01
DEFAULT_MAX_MOMENT_CHANGE_MUB = 0.5


def find_campaign(state_dir):
    state_dir = Path(state_dir).resolve()
    campaign = state_dir.parent.parent
    if state_dir.parent.name != "states" or not (campaign / "config.json").is_file():
        raise ValueError(f"Expected campaign/states/STATE with campaign/config.json: {state_dir}")
    return campaign


def read_incar(path):
    return parse_incar(Path(path).read_text(), path)


def parse_incar(text, source="INCAR"):
    """{TAG: value} of an INCAR text: comments dropped, tags in upper case, values as written."""
    values = {}
    for line in text.splitlines():
        line = re.split(r"[#!]", line, maxsplit=1)[0]
        for statement in line.split(";"):
            if "=" not in statement:
                continue
            key, value = statement.split("=", 1)
            key, value = key.strip().upper(), value.strip()
            if key in values:
                raise ValueError(f"Repeated INCAR tag {key} in {source}; make the intended value explicit")
            if key and value:
                values[key] = value
    return values


def incar_value(value):
    if isinstance(value, bool):
        return ".TRUE." if value else ".FALSE."
    if isinstance(value, (list, tuple)):
        return " ".join(incar_value(v) for v in value)
    return str(value)


def render_incar(values):
    return "# Generated by mechanet; the original templates are in <campaign>/inputs.\n" + "".join(
        f"{key} = {incar_value(value)}\n" for key, value in values.items()
    )


def expand_values(value):
    out = []
    for token in str(value).split():
        if "*" in token:
            number, scalar = token.split("*", 1)
            out.extend([float(scalar)] * int(number))
        else:
            out.append(float(token))
    return out


def species_order(config):
    return list((config or {}).get("slab", {}).get("species_order") or [])


def state_species(meta, config=None):
    """Species of a state in POSCAR order; atoms must be grouped (builder order)."""
    symbols = meta["symbols"]
    species = list(dict.fromkeys(symbols))
    grouped = [s for s in species for _ in range(symbols.count(s))]
    if grouped != symbols:
        raise ValueError("State atoms must be grouped by element; reorder metadata and masks together")
    order = species_order(config)
    if order:
        expected = [s for s in order if s in species] + sorted(s for s in species if s not in order)
        if expected != species:
            raise ValueError(f"State species order {species} differs from the campaign order {expected}")
    return species


def template_path(campaign, stage):
    return Path(campaign) / "inputs" / ("INCAR_loose" if stage == STAGE_LOOSE else "INCAR_final")


def frequency_method(config):
    method = str(config.get("frequency", {}).get("method", "displacements"))
    if method not in FREQUENCY_METHODS:
        raise ValueError(f"frequency.method must be one of {FREQUENCY_METHODS}, not {method!r}")
    return method


def central_mode(config):
    """frequency.central of a configuration: "refine" (default) or "final"."""
    mode = str((config or {}).get("frequency", {}).get("central", "refine"))
    if mode not in CENTRAL_MODES:
        raise ValueError(f"frequency.central must be one of {CENTRAL_MODES}, not {mode!r}")
    return mode


def energy_stage(config, energy_source=None):
    """The stage whose E0 the node energies use: 02_final when frequency.central = "final" or
    for a 02_final screening (``energy_source="final"``), otherwise 04_static."""
    if energy_source == "final" or central_mode(config) == "final":
        return STAGE_FINAL
    return STAGE_STATIC


def configured_incar(campaign, stage, config, template=None):
    """The INCAR tags configured for ``stage``, the same for every state: its template with
    vasp.common_overrides and vasp.stage_overrides[stage] applied. :func:`stage_settings` adds
    the per-state moments and DFT+U arrays and the protocol's fixed switches on top.
    ``template``: another INCAR file to start from (the project's, before a campaign exists)."""
    values = read_incar(template if template is not None else template_path(campaign, stage))
    vasp = (config or {}).get("vasp") or {}
    for overrides in (vasp.get("common_overrides") or {}, (vasp.get("stage_overrides") or {}).get(stage) or {}):
        values.update({str(k).upper(): incar_value(v) for k, v in overrides.items()})
    return values


def frequency_gates(config):
    """Checks on 04_static before 05_freq starts (and again in collect); defaults follow the protocol."""
    freq = (config or {}).get("frequency", {})
    mode = central_mode(config)
    limit, warn = FORCE_GATE_DEFAULTS[mode]
    return {
        "max_force_eVA": float(freq.get("max_force_eVA", limit)),
        "warn_force_eVA": float(freq.get("warn_force_eVA", warn)),
        "max_static_e0_shift_eV": float(freq.get("max_static_e0_shift_eV", DEFAULT_MAX_STATIC_E0_SHIFT_EV)),
        "max_moment_change_muB": float(freq.get("max_moment_change_muB", DEFAULT_MAX_MOMENT_CHANGE_MUB)),
        "same_solution_as_final": mode == "final",
    }


def force_gate(config):
    gates = frequency_gates(config)
    return gates["max_force_eVA"], gates["warn_force_eVA"]


def plan_mode(plan):
    """The frequency.central a prepared plan.json was written for (plans without the key: "refine")."""
    mode = str((plan or {}).get("central", "refine"))
    if mode not in CENTRAL_MODES:
        raise ValueError(f"plan.json names an unknown frequency.central {mode!r}")
    return mode


def restart_mode(config):
    """vasp.restart of a configuration: "fresh" (the default) or "carry"."""
    mode = ((config or {}).get("vasp") or {}).get("restart")
    mode = "fresh" if mode is None else str(mode)
    if mode not in RESTART_MODES:
        raise ValueError(f"vasp.restart must be one of {RESTART_MODES}, not {mode!r}")
    return mode


def plan_restart(plan):
    """The vasp.restart a prepared plan.json was written for (plans without the key: "fresh")."""
    mode = str((plan or {}).get("restart", "fresh"))
    if mode not in RESTART_MODES:
        raise ValueError(f"plan.json names an unknown vasp.restart {mode!r}")
    return mode


# The factor `mechanet init` writes for vasp.carried_moment_factor. The moments a run prints are
# those inside the atomic spheres and add up to less than the moment of the cell, and VASP's
# documentation advises starting moments slightly above the expected ones (1.2 to 1.5 times):
# this is the lower end of that range. A starting value, not a fitted one.
DEFAULT_CARRIED_MOMENT_FACTOR = 1.2
MAX_CARRIED_MOMENT_FACTOR = 3.0


def moment_factor(value):
    """A checked vasp.carried_moment_factor: None (carried moments start the next run as they were
    printed), a number for every atom, or {element: number} (1 for an element it does not name).
    A factor of 1, for all atoms or for every element named, is None."""

    def number(x):
        if isinstance(x, bool) or not isinstance(x, (int, float)) or not 0 < float(x) <= MAX_CARRIED_MOMENT_FACTOR:
            raise ValueError(
                f"vasp.carried_moment_factor must be a number above 0 and at most {MAX_CARRIED_MOMENT_FACTOR:g}, "
                "or one per element such as {Fe: 1.2} (1 or null: moments are carried as they were printed)"
            )
        return float(x)

    if value is None:
        return None
    if isinstance(value, dict):
        factors = {str(element): number(x) for element, x in sorted(value.items(), key=lambda item: str(item[0]))}
        return {element: x for element, x in factors.items() if x != 1.0} or None
    factor = number(value)
    return None if factor == 1.0 else factor


def carried_moment_factor(config):
    """vasp.carried_moment_factor of a configuration (:func:`moment_factor`). None without
    vasp.restart = carry, where no moments are carried."""
    if restart_mode(config) != "carry":
        return None
    return moment_factor(((config or {}).get("vasp") or {}).get("carried_moment_factor"))


def plan_moment_factor(plan):
    """The vasp.carried_moment_factor a prepared plan.json was written for (plans without the key:
    none, the moments are carried as they were printed)."""
    return moment_factor((plan or {}).get("carried_moment_factor"))


def factor_text(factor):
    """A factor of :func:`moment_factor` in words: "1.2", or "Fe 1.2, Ni 1.5"."""
    if isinstance(factor, dict):
        return ", ".join(f"{element} {x:g}" for element, x in factor.items())
    return f"{factor:g}"


def scaled_moments(moments, symbols, factor):
    """``moments`` (POSCAR order, muB) times ``factor`` (:func:`moment_factor`): the number, or for
    each atom the number of its element (1 for an element the map does not name)."""
    if isinstance(factor, dict):
        return [float(m) * factor.get(symbol, 1.0) for m, symbol in zip(moments, symbols)]
    return [float(m) * (1.0 if factor is None else factor) for m in moments]


def first_loop_steps(value):
    """A checked vasp.first_loop_nelm: None (the rule is off: the first electronic loop of a
    relaxation is part of the relaxation, as it always was), or the number of electronic steps
    that loop may take when it runs alone."""
    if value is None:
        return None
    if isinstance(value, bool) or not isinstance(value, int) or not 1 <= value <= MAX_FIRST_LOOP_NELM:
        raise ValueError(
            f"vasp.first_loop_nelm must be a whole number of electronic steps from 1 to {MAX_FIRST_LOOP_NELM} "
            "(null: off, a relaxation then moves its atoms also when its first loop did not converge)"
        )
    return value


def first_loop_nelm(config):
    """vasp.first_loop_nelm of a configuration (:func:`first_loop_steps`): None when the rule is off."""
    return first_loop_steps(((config or {}).get("vasp") or {}).get("first_loop_nelm"))


def plan_first_loop(plan):
    """Whether a prepared plan.json was written with vasp.first_loop_nelm (plans without the key:
    no). The plan keeps that the rule is on, not the number of steps, which can be raised for a
    retry like the other budgets of a run."""
    value = (plan or {}).get("first_loop")
    if value is None:
        return False
    if value != "alone":
        raise ValueError(f"plan.json names an unknown first_loop {value!r}")
    return True


def first_loop_tags(nelm):
    """The INCAR tags that turn the first run of a relaxation into its first electronic loop alone:
    no ionic step, ``nelm`` electronic steps at most, and the charge density written for the
    relaxation that follows (no WAVECAR: nothing reads one). Every other tag stays as the
    relaxation has it, MAGMOM included, so that both runs see the same symmetry."""
    # PENDING(first-loop-wavefunctions): the relaxation gets the density of this run and builds its
    # orbitals anew in it. Handing on the WAVECAR as well would save those steps and cost a file
    # of some GB per structure; `collect` counts how often the two runs differ (docs/pending.md).
    return {"IBRION": "-1", "NSW": "0", "NELM": str(int(nelm)), "LCHARG": ".TRUE.", "LWAVE": ".FALSE."}


def run_time_tags(plan, stage):
    """The INCAR tags that the run of a state sets for an attempt of ``stage``, under the lock of the
    state, so that its INCAR differs from the prepared one in them and in nothing else: those of
    a carried electronic state (vasp.restart = carry), or ICHARG alone where only the first loop
    hands a density on (vasp.first_loop_nelm). None for the other stages and protocols."""
    if stage not in CARRY_STAGES:
        return ()
    if plan_restart(plan) == "carry":
        return CARRIED_TAGS
    return FIRST_LOOP_TAGS if plan_first_loop(plan) else ()


def same_grid(first, second):
    """Whether two runs, given by their INCAR tags, use the same FFT grids and spin treatment
    (:data:`GRID_TAGS`), so that one can read the charge density the other wrote."""
    return all(
        _canonical_tag_value(first.get(tag, "")) == _canonical_tag_value(second.get(tag, "")) for tag in GRID_TAGS
    )


def density_handover(loose, final):
    """Why 02_final cannot start from the charge density of 01_loose under vasp.restart = carry,
    read from the INCAR tags of the two stages; None when it can.

    It then starts from the last local moments of 01_loose alone: a new electronic start that is
    pointed at the state before, not a continuation of it. The runner decides the same way when
    the job runs and records the reason (``no_density_because``); this says it before.

    Returns {"reason": a clause, "differ": the grid tags in which the two stages differ, as
    {tag: {"01_loose": value, "02_final": value}} with None for a tag a stage does not set (the
    method card records these, not the clause), "stage_override": the tags of
    ``vasp.stage_overrides`` for 01_loose that hand the density on, or None where no override of
    01_loose can (a tag only it sets), "writes_density": whether 01_loose writes a charge density
    by its tags}."""
    differ = [
        tag for tag in GRID_TAGS if _canonical_tag_value(loose.get(tag, "")) != _canonical_tag_value(final.get(tag, ""))
    ]
    values = {tag: {STAGE_LOOSE: loose.get(tag), STAGE_FINAL: final.get(tag)} for tag in differ}
    override = {}
    writes = not ("LCHARG" in loose and not _flag(loose["LCHARG"]))  # not set: VASP writes the file
    if differ:
        shown = ", ".join(
            f"{tag} ({loose.get(tag, 'not set')} in 01_loose, {final.get(tag, 'not set')} in 02_final)"
            for tag in differ
        )
        reason = f"the two stages differ in {shown}, and a charge density is read only on the grids it was written on"
        if any(tag not in final for tag in differ):
            override = None
        else:
            override = {tag: final[tag] for tag in differ}
    elif not writes:
        reason = "01_loose writes no charge density (LCHARG = .FALSE. in its INCAR)"
    else:
        return None
    if override is not None and not writes:
        override["LCHARG"] = ".TRUE."
    return {"reason": reason, "differ": values, "stage_override": override, "writes_density": writes}


def carried_incar(values, moments=None, density=False):
    """The INCAR tags of a run that starts from the electronic state of the run before it.

    ``values`` are the prepared tags of the stage. ``moments`` (POSCAR order, muB) become MAGMOM:
    the local moments the earlier run printed last, which are the moments inside the atomic
    spheres, a starting guess that points VASP at that solution and not a constraint. ``density``
    says that the earlier run's CHGCAR is in the folder: ICHARG = 1, so VASP reads it and
    extrapolates it to the new positions; MAGMOM then only fixes the symmetry. ISTART stays 0:
    no stage reads a WAVECAR of 01_loose or 02_final.
    """
    # PENDING(carried-moments-scale): without a density the run starts from the moments inside the
    # spheres, times vasp.carried_moment_factor where a project sets it (the runner scales them).
    # Whether 1.2 keeps the state more often than 1 is not measured yet (docs/pending.md).
    out = dict(values)
    out.update(ISTART="0", ICHARG="1" if density else "2")
    if moments is not None:
        out["MAGMOM"] = " ".join(f"{float(m):.8g}" for m in moments)
    return out


def with_incar_tags(text, tags):
    """An INCAR as :func:`render_incar` writes it, with ``tags`` set: a tag that is there keeps
    its line, a new one is added at the end. The prepared INCAR of a stage becomes the INCAR of a
    run that carries the electronic state this way, so the two differ in those lines only."""
    done, lines = set(), []
    for line in text.splitlines():
        key = None if line.lstrip().startswith("#") or "=" not in line else line.split("=", 1)[0].strip().upper()
        if key in tags:
            lines.append(f"{key} = {incar_value(tags[key])}")
            done.add(key)
        else:
            lines.append(line)
    lines += [f"{key} = {incar_value(value)}" for key, value in tags.items() if key not in done]
    return "\n".join(lines) + "\n"


def without_incar_tags(text, names):
    """The lines of an INCAR text without those that set one of ``names``."""
    return [
        line
        for line in text.splitlines()
        if line.lstrip().startswith("#") or "=" not in line or line.split("=", 1)[0].strip().upper() not in names
    ]


def protocol_stages(config_or_mode):
    """The stages of the protocol, in order (no 03_refine when frequency.central = "final")."""
    mode = config_or_mode if isinstance(config_or_mode, str) else central_mode(config_or_mode)
    if mode not in CENTRAL_MODES:
        raise ValueError(f"frequency.central must be one of {CENTRAL_MODES}, not {mode!r}")
    return tuple(s for s in STAGES if s != STAGE_REFINE) if mode == "final" else STAGES


def stage_sources(mode):
    return (FINAL_GEOMETRY_SOURCE, FINAL_RESTART_SOURCE) if mode == "final" else (GEOMETRY_SOURCE, RESTART_SOURCE)


def resolve_through(through, config_or_mode):
    """The stage folder a --through value names, checked against the protocol."""
    mode = config_or_mode if isinstance(config_or_mode, str) else central_mode(config_or_mode)
    stage = THROUGH_NAMES.get(through, through)
    if stage not in STAGES:
        raise ValueError(f"Unknown final stage {through}; choose one of {', '.join(THROUGH_NAMES)}")
    if stage not in protocol_stages(mode):
        names = ", ".join(k for k, v in THROUGH_NAMES.items() if v in protocol_stages(mode))
        raise ValueError(
            f"{stage} is not part of this campaign's protocol (frequency.central = {mode!r}: "
            f"04_static follows 02_final directly); choose one of {names}"
        )
    return stage


def _flag(value):
    return str(value).strip().upper().strip(".") in ("T", "TRUE")


def _num(values, key):
    return int(float(values[key]))


def layout_warnings(config, specs):
    """Warnings on the MPI layout of the jobs: MPI ranks / KPAR not divisible by NCORE.

    The layout follows from the cluster profile (nodes, tasks per node) and is no part of the method,
    so it is kept out of a state's plan: a change of nodes or tasks would otherwise read as another
    protocol. ``specs`` are the stage settings of one state (:func:`stage_settings`)."""
    ranks = mpi_ranks(config)
    out = []
    for spec in specs.values():
        values = spec["values"]
        ncore, kpar = int(values.get("NCORE", 1)), int(values.get("KPAR", 1))
        if ranks and (ranks % kpar or (ranks // kpar) % ncore):
            text = f"{ranks} MPI ranks / KPAR={kpar} is not divisible by NCORE={ncore}"
            if text not in out:
                out.append(text)
    return out


def is_layout_note(note):
    """Whether a note of a stage plan is the MPI layout warning that older plans carried (see
    :func:`layout_warnings`)."""
    return isinstance(note, str) and note.startswith("WARNING: ") and " MPI ranks / KPAR=" in note


def mpi_ranks(config):
    sched = config.get("scheduler", {})
    if sched.get("mpi_ranks"):
        return int(sched["mpi_ranks"])
    sbatch = sched.get("sbatch", {})
    if sbatch.get("ntasks"):
        return int(sbatch["ntasks"])
    nodes = int(sbatch.get("nodes", 1) or 1)
    if sbatch.get("ntasks-per-node"):
        return nodes * int(sbatch["ntasks-per-node"])
    return None


def _dft_u_arrays(values, species, config):
    """LDAUL/LDAUU/LDAUJ for the present species, from vasp.dft_u or the template arrays."""
    table = config.get("vasp", {}).get("dft_u")
    if table:
        rows = [table.get(s, {}) for s in species]
        return {
            "LDAUL": " ".join(str(int(r.get("L", -1))) for r in rows),
            "LDAUU": " ".join(f"{float(r.get('U', 0.0)):g}" for r in rows),
            "LDAUJ": " ".join(f"{float(r.get('J', 0.0)):g}" for r in rows),
        }
    order = config.get("vasp", {}).get("template_species_order") or species_order(config)
    out = {}
    for tag in ("LDAUL", "LDAUU", "LDAUJ"):
        if tag not in values:
            continue
        parts = values[tag].split()
        if len(parts) != len(order):
            raise ValueError(
                f"{tag} in the INCAR template has {len(parts)} entries, but the template species order "
                f"{order} has {len(order)}; set vasp.template_species_order or vasp.dft_u"
            )
        lookup = dict(zip(order, parts))
        default = {"LDAUL": "-1", "LDAUU": "0", "LDAUJ": "0"}[tag]
        out[tag] = " ".join(lookup.get(s, default) for s in species)
    return out


def stage_settings(campaign, meta, stage, config=None):
    if stage not in STAGES:
        raise ValueError(f"Unknown stage {stage}")
    config = config or read_json(Path(campaign) / "config.json")
    mode = central_mode(config)
    if stage not in protocol_stages(mode):
        raise ValueError(f"{stage} is not part of the frequency.central = {mode!r} protocol")
    vasp = config.get("vasp", {})
    freq = config.get("frequency", {})
    refine = config.get("refine", {})
    original = read_incar(template_path(campaign, stage))
    values = dict(original)
    notes = []
    species = state_species(meta, config)
    values.update(_dft_u_arrays(values, species, config))
    if vasp.get("dft_u") and "LDAU" not in values:
        values.update(LDAU=".TRUE.", LDAUTYPE="2")
        notes.append("DFT+U arrays from vasp.dft_u (LDAUTYPE 2).")
    common = {str(k).upper(): incar_value(v) for k, v in vasp.get("common_overrides", {}).items()}
    values.update(common)
    if "NCORE" in common:
        notes.append("NCORE runtime override is numerical parallelization only; the template is retained.")
    method = frequency_method(config) if stage == STAGE_FREQ else None
    lmaxmix = "6" if set(species) & F_ELEMENTS else "4"
    carry = restart_mode(config) == "carry"
    if stage in (STAGE_LOOSE, STAGE_FINAL):
        values.update(ISTART="0", ICHARG="2")
        notes.append("Fresh atomic-density SCF start, as in the two-stage loose/final procedure.")
        if carry:
            notes.append(
                "vasp.restart = carry: these tags are for a run that follows no other. A run that follows one "
                "(02_final after 01_loose, a continuation, a retry) starts from the local moments of the run its "
                "geometry comes from (MAGMOM) and, where it can be read, from its charge density (ICHARG = 1); "
                "input_hashes.json records what was carried and the tags that differ from these."
            )
    first_loop = first_loop_nelm(config) is not None
    if stage == STAGE_LOOSE and carry:
        values.update(LMAXMIX=lmaxmix)
        notes.append("LMAXMIX as in 02_final, so that a charge density 01_loose writes keeps the d/f on-site density.")
    elif stage == STAGE_LOOSE and first_loop:
        values.update(LMAXMIX=lmaxmix)
        notes.append(
            "LMAXMIX as in 02_final, so that the charge density of the first electronic loop keeps the d/f "
            "on-site density when the relaxation reads it."
        )
    if first_loop and stage in RELAXATION_STAGES:
        # The number of steps is not named: it is a budget of the run, read when the run starts.
        if stage in CARRY_STAGES:
            notes.append(
                "vasp.first_loop_nelm: a run that starts without a charge density runs its first electronic loop "
                f"alone first (no ionic step, in {FIRST_LOOP_FOLDER}/) and the relaxation reads the charge density "
                "of that loop (ICHARG = 1) once it converged; if it did not, no atom is moved and the attempt "
                "fails. input_hashes.json records what was done."
            )
        notes.append(
            "vasp.first_loop_nelm: a relaxation whose own first electronic loop did not converge is not accepted, "
            "and the next attempt starts from the geometry it started from."
        )
    if stage == STAGE_FINAL:
        values.update(LWAVE=".FALSE.", LCHARG=".TRUE.", LMAXMIX=lmaxmix)
        notes.append(
            "Write the magnetic CHGCAR only (LMAXMIX keeps the d/f on-site density for DFT+U density "
            "restarts); no WAVECAR is written because no stage reads it."
        )
    if stage == STAGE_REFINE:
        values.update(
            ISTART="0",
            ICHARG="1",
            PREC="Accurate",
            LREAL=".FALSE.",
            ISYM="0",
            EDIFF=str(refine.get("ediff", 1e-6)),
            EDIFFG=str(refine.get("ediffg", -0.015)),
            IBRION=str(refine.get("ibrion", 2)),
            NSW=str(refine.get("nsw", 60)),
            LWAVE=".FALSE.",
            LCHARG=".TRUE.",
            LMAXMIX=lmaxmix,
        )
        notes.append(
            "Short re-relaxation with the static/frequency projector settings (LREAL=.FALSE., ISYM=0), "
            "starting from the 02_final magnetic CHGCAR, so the central geometry is stationary under the "
            "settings used for the energy and Hessian."
        )
    if stage in (STAGE_STATIC, STAGE_FREQ) and mode == "refine":
        values.update(
            ISTART="0",
            ICHARG="1",
            EDIFF=str(freq.get("ediff", 1e-7)),
            NELM=str(freq.get("nelm", 120)),
            PREC="Accurate",
            LREAL=".FALSE.",
            ISYM="0",
            IBRION="-1",
            NSW="0",
            LWAVE=".TRUE.",
            LCHARG=".FALSE.",
            LMAXMIX=lmaxmix,
        )
        notes.append("Tighter electronic tolerance and reciprocal-space projectors for central energy and Hessian.")
        notes.append("ISYM=0 avoids imposing crystal symmetry during electronic continuation/displacements.")
    if stage in (STAGE_STATIC, STAGE_FREQ) and mode == "final":
        values.update(
            ISTART="0",
            ICHARG="1",
            EDIFF=str(freq.get("ediff", 1e-7)),
            NELM=str(freq.get("nelm", 120)),
            ISYM="0",
            IBRION="-1",
            NSW="0",
            LWAVE=".TRUE.",
            LCHARG=".FALSE.",
            LMAXMIX=lmaxmix,
        )
        notes.append(
            "frequency.central = final: the 02_final Hamiltonian at the 02_final geometry; only EDIFF "
            "(frequency.ediff), NELM and ISYM differ, so the Hessian belongs to the energy surface on which "
            "02_final was relaxed."
        )
        notes.append("ISYM=0 avoids imposing crystal symmetry during electronic continuation/displacements.")
    if stage == STAGE_STATIC and mode == "refine":
        notes.append("Continue the 03_refine magnetic CHGCAR using ISTART=0, ICHARG=1; WAVECAR is written for 05_freq.")
    if stage == STAGE_STATIC and mode == "final":
        notes.append(
            "Single point at 02_final/CONTCAR continuing the 02_final magnetic CHGCAR (ISTART=0, ICHARG=1); "
            "it seeds the displacements (WAVECAR) and supplies the force check. The node energy is the "
            "02_final E0."
        )
    if stage == STAGE_FREQ:
        values.update(ISTART="1", ICHARG="0", LWAVE=".FALSE.", LCHARG=".FALSE.")
        notes.append("Restart the 04_static WAVECAR (same cell, basis, k-points and ISYM).")
        if method == "vasp_ibrion5":
            values.update(
                IBRION="5", NSW="1", NFREE=str(freq.get("nfree", 2)), POTIM=str(freq.get("potim", 0.015)), ISIF="2"
            )
            notes.append("Native VASP partial Hessian (IBRION=5); only frequency-active atoms are displaced.")
        else:
            notes.append(
                "Restartable finite differences: one single point per active Cartesian coordinate "
                "and sign (+h, -h); WAVECAR is copied into every unit."
            )
    explicit = {str(k).upper(): incar_value(v) for k, v in vasp.get("stage_overrides", {}).get(stage, {}).items()}
    values.update(explicit)
    moments = vasp.get("magmom_by_element")
    per_atom = vasp.get("magmom_by_id") or {}
    own = (meta.get("starting_moments") or {}).get("values")
    if own:
        # a start of a spin campaign (mechanet.spin): its own starting moments, atom by atom
        missing = [atom_id for atom_id in meta["atom_ids"] if atom_id not in own]
        if missing:
            raise ValueError(
                f"starting_moments of {meta.get('id', 'this structure')} name no moment for {', '.join(missing[:4])}"
            )
        values["MAGMOM"] = " ".join(f"{float(own[atom_id]):.8g}" for atom_id in meta["atom_ids"])
        varied = meta["starting_moments"].get("varied") or {}
        notes.append(
            "Starting moments of this start (state.json starting_moments, a spin campaign"
            + (f": {varied['atom']} from {varied['start_muB']:+g} muB" if varied.get("atom") else "")
            + "); not a local-spin or oxidation constraint."
        )
    elif moments is not None or per_atom:
        moments = moments or {}
        default = vasp.get("magmom_default")
        vals = []
        for atom_id, symbol in zip(meta["atom_ids"], meta["symbols"]):
            if atom_id in per_atom:
                val = per_atom[atom_id]
            elif symbol in moments:
                val = moments[symbol]
            elif default is not None:
                val = default
            else:
                raise ValueError(
                    f"Explicit MAGMOM map has no value for {atom_id} ({symbol}); add it to "
                    "vasp.magmom_by_element or set vasp.magmom_default"
                )
            vals.append(float(val))
        values["MAGMOM"] = " ".join(f"{v:.8g}" for v in vals)
        notes.append("Explicit user-configured moment initialization; not a local-spin or oxidation constraint.")
    elif "MAGMOM" in values and len(expand_values(values["MAGMOM"])) != len(meta["symbols"]):
        raise ValueError(
            f"MAGMOM of the {stage} template has {len(expand_values(values['MAGMOM']))} values for the "
            f"{len(meta['symbols'])} atoms of {meta.get('id', 'this structure')}: a list fits only the structures "
            "with that many atoms. Set vasp.magmom_by_element (or vasp.magmom_by_id) in project.yaml and generate "
            "the campaign again"
        )
    else:
        notes.append("MAGMOM is absent in the active tags; VASP's default applies unless configured.")
    _check_stage_consistency(stage, values, method, freq, mode)
    if mode == "final" and stage in (STAGE_STATIC, STAGE_FREQ):
        _check_same_hamiltonian(stage, values, stage_settings(campaign, meta, STAGE_FINAL, config)["values"])
    overrides = {k: {"original": original.get(k), "generated": v} for k, v in values.items() if original.get(k) != v}
    # the MPI layout is a property of the job, not of the method: layout_warnings reports it
    geometry_sources, restart_sources = stage_sources(mode)
    spec = {
        "stage": stage,
        "values": values,
        "overrides": overrides,
        "notes": notes,
        "template_sha256": file_hash(template_path(campaign, stage)),
        "species": species,
        "geometry_source": geometry_sources[stage],
        "restart_source": restart_sources[stage],
    }
    if stage == STAGE_FREQ:
        spec["method"] = method
        if method == "displacements":
            spec["displacement_A"] = float(freq.get("potim", 0.015))
            spec["nfree"] = int(freq.get("nfree", 2))
    return spec


def _check_stage_consistency(stage, values, method, freq, mode="refine"):
    """Reject overrides that would silently change the documented stage protocol."""
    if int(float(values.get("ISPIN", 1))) not in (1, 2) or _flag(values.get("LNONCOLLINEAR", "F")):
        raise ValueError("This protocol supports collinear ISPIN = 1 or 2 only")
    # Avoid a misleading declaration that a new-charge or constrained-spin run is the same protocol.
    if "NELECT" in values or "NUPDOWN" in values or "I_CONSTRAINED_M" in values:
        raise ValueError("NELECT/NUPDOWN/local-spin constraints need a separately defined protocol")
    istart, icharg = _num(values, "ISTART"), _num(values, "ICHARG")
    if stage in (STAGE_LOOSE, STAGE_FINAL) and (istart != 0 or icharg != 2):
        raise ValueError("Loose/final stages must keep a fresh ISTART=0, ICHARG=2 start in this protocol")
    if stage in (STAGE_REFINE, STAGE_STATIC) and (istart != 0 or icharg != 1):
        raise ValueError(f"{stage} must continue the preceding CHGCAR with ISTART=0, ICHARG=1")
    if stage == STAGE_FREQ and (istart != 1 or icharg != 0):
        raise ValueError("Frequency stage must continue the static WAVECAR with ISTART=1, ICHARG=0")
    if stage in (STAGE_FINAL, STAGE_REFINE) and not _flag(values.get("LCHARG", "F")):
        raise ValueError(f"{stage} must write CHGCAR (LCHARG=.TRUE.) for the next density restart")
    if (
        _flag(values.get("LDAU", "F"))
        and stage in (STAGE_FINAL, STAGE_REFINE, STAGE_STATIC, STAGE_FREQ)
        and int(float(values.get("LMAXMIX", 2))) < 4
    ):
        raise ValueError(f"{stage} needs LMAXMIX>=4 so DFT+U on-site densities survive the restart chain")
    if stage in RELAXATION_STAGES:
        if _num(values, "IBRION") not in (1, 2, 3) or _num(values, "NSW") < 1:
            raise ValueError(f"{stage} must be an ionic relaxation (IBRION 1/2/3, NSW>=1)")
    if stage in (STAGE_FINAL, STAGE_REFINE) and float(values.get("EDIFFG", "0")) >= 0:
        raise ValueError(f"{stage} must use an explicit negative (force-based) EDIFFG")
    reciprocal = (STAGE_REFINE, STAGE_STATIC, STAGE_FREQ) if mode == "refine" else (STAGE_REFINE,)
    if stage in reciprocal and (
        _flag(values.get("LREAL", "F")) or str(values.get("LREAL", "")).strip().upper() in ("AUTO", "A", "O", "ON")
    ):
        raise ValueError(f"{stage} must use reciprocal-space projectors (LREAL=.FALSE.)")
    if stage in (STAGE_REFINE, STAGE_STATIC, STAGE_FREQ) and _num(values, "ISYM") != 0:
        raise ValueError(f"{stage} must use ISYM=0 so WAVECAR/CHGCAR k-point sets stay compatible")
    algo = str(values.get("ALGO", "Normal")).strip().upper()
    if stage in (STAGE_STATIC, STAGE_FREQ) and (
        algo in NON_SCF_ALGOS or algo.startswith(("EIG", "EXA", "NONE", "NOTH"))
    ):
        raise ValueError(f"{stage} needs a self-consistent electronic algorithm, not ALGO = {values['ALGO']}")
    if stage == STAGE_STATIC:
        if _num(values, "IBRION") != -1 or _num(values, "NSW") != 0:
            raise ValueError("04_static must be a single point (IBRION=-1, NSW=0)")
        if not _flag(values.get("LWAVE", "F")):
            raise ValueError("04_static must write WAVECAR (LWAVE=.TRUE.) for 05_freq")
    if stage == STAGE_FREQ:
        if method == "vasp_ibrion5":
            if _num(values, "IBRION") != 5:
                raise ValueError("vasp_ibrion5 frequencies require IBRION=5")
            if int(values["NFREE"]) not in (2, 4):
                raise ValueError("Only central-difference NFREE=2 or 4 is supported")
        else:
            if _num(values, "IBRION") != -1 or _num(values, "NSW") != 0:
                raise ValueError("Displacement units must be single points (IBRION=-1, NSW=0)")
            if int(freq.get("nfree", 2)) != 2:
                raise ValueError("The displacements method implements central differences only (frequency.nfree=2)")
            if not 0 < float(freq.get("potim", 0.015)) < 0.1:
                raise ValueError("frequency.potim must be a small positive displacement in Angstrom")


def _canonical_tag_value(value):
    text = str(value).strip()
    if text.upper().strip(".") in ("T", "TRUE", "F", "FALSE"):
        return _flag(text)
    try:
        return tuple(expand_values(text))
    except ValueError:
        return text.upper()


def _check_same_hamiltonian(stage, values, final_values):
    """frequency.central = "final": 04_static/05_freq must use the energy surface of 02_final."""
    differ = sorted(
        tag
        for tag in set(values) | set(final_values)
        if tag not in FINAL_HAMILTONIAN_FREE_TAGS
        and (
            tag not in values
            or tag not in final_values
            or _canonical_tag_value(values[tag]) != _canonical_tag_value(final_values[tag])
        )
    )
    if differ:
        shown = "; ".join(
            f"{tag}: 02_final {final_values.get(tag, '(unset)')}, {stage} {values.get(tag, '(unset)')}"
            for tag in differ
        )
        raise ValueError(
            f"frequency.central = 'final' computes the Hessian with the 02_final Hamiltonian, but "
            f"{stage} differs from 02_final in {shown}. Remove the override, or use "
            "frequency.central = 'refine' (03_refine re-relaxes with the frequency settings)."
        )


# ---------------------------------------------------------------------------
# POTCAR
# ---------------------------------------------------------------------------


def potcar_records(path):
    """(element, POMASS) for every dataset in a (concatenated) POTCAR, in file order."""
    text = Path(path).read_bytes().decode("latin-1")
    records = []
    for block in text.split("End of Dataset"):
        element = re.search(r"VRHFIN\s*=\s*([A-Za-z]+)\s*:", block)
        mass = re.search(r"POMASS?\s*=\s*([0-9]+(?:\.[0-9]*)?)", block)
        if element:
            records.append((element.group(1), float(mass.group(1)) if mass else None))
    return records


def potcar_paths(config, species):
    """Element -> POTCAR path from vasp.potcars, or vasp.potcar_dir plus vasp.potcar_variants."""
    vasp = config.get("vasp", {})
    explicit = vasp.get("potcars") or {}
    root = vasp.get("potcar_dir")
    variants = vasp.get("potcar_variants") or {}
    out = {}
    for element in species:
        if element in explicit:
            out[element] = Path(explicit[element]).expanduser()
        elif root:
            out[element] = Path(root).expanduser() / variants.get(element, element) / "POTCAR"
        else:
            raise ValueError(f"No POTCAR for {element}: set vasp.potcars.{element} or vasp.potcar_dir")
    return out


def assemble_potcar(campaign, meta, config=None):
    """Validate one dataset per species, cache the concatenation, return (path, provenance)."""
    campaign = Path(campaign).resolve()
    config = config or read_json(campaign / "config.json")
    species = state_species(meta, config)
    paths = potcar_paths(config, species)
    variants = config.get("vasp", {}).get("potcar_variants") or {}
    parts, records = [], []
    for element in species:
        path = paths[element]
        if not path.is_file():
            raise FileNotFoundError(f"Licensed PAW dataset unavailable here: {path}. Assemble on your HPC system.")
        data = path.read_bytes()
        text = data.decode("latin-1")
        labels = re.findall(r"TITEL\s*=\s*(.+)", text)
        rhfin = re.findall(r"RHFIN\s*=\s*([A-Za-z]+)\s*:", text)
        if len(labels) != 1 or len(rhfin) != 1 or rhfin[0] != element:
            raise ValueError(f"Expected one {element} dataset in {path}; TITEL={labels}, RHFIN={rhfin}")
        if "PAW" not in labels[0] or "End of Dataset" not in text:
            raise ValueError(f"Expected a complete PAW dataset: {path}")
        variant = variants.get(element)
        if variant and not re.search(rf"\b{re.escape(variant)}\b", labels[0]):
            raise ValueError(f"vasp.potcar_variants asks for {variant}, but TITEL is {labels[0]}")
        digest = hashlib.sha256(data).hexdigest()
        records.append({"element": element, "path": str(path), "titel": labels[0].strip(), "sha256": digest})
        parts.append(data + (b"\n" if not data.endswith(b"\n") else b""))
    combined = b"".join(parts)
    digest = hashlib.sha256(combined).hexdigest()
    cache = campaign / "potcars" / digest
    cache.mkdir(parents=True, exist_ok=True)
    target = cache / "POTCAR"

    def cached():
        if file_hash(target) != digest:
            raise ValueError(f"POTCAR cache hash mismatch: {target}")
        return True

    _shared_cache_file(target, lambda: atomic_bytes(target, combined), cached)
    provenance = {"species_order": species, "sha256": digest, "datasets": records}
    record = cache / "provenance.json"

    def recorded():
        try:
            return read_json(record) == provenance
        except ValueError:
            return False  # unreadable: written again

    _shared_cache_file(record, lambda: write_json(record, provenance), recorded)
    return target, provenance


def _shared_cache_file(path, write, holds, attempts=6):
    """Make ``path`` hold what ``holds()`` checks, writing it with ``write()`` only when it does not.

    The POTCAR cache of a campaign is shared by every job that prepares a state, and jobs prepare
    at the same time. On Windows a file cannot be replaced while another process reads or replaces
    it ("Access is denied"), so a refused read or write is tried again after a moment; a file that
    already holds the right content is left alone, which keeps such clashes rare."""
    for attempt in range(attempts):
        try:
            if path.is_file() and holds():
                return False
            write()
            return True
        except PermissionError:
            if attempt == attempts - 1:
                raise
            time.sleep(0.05 * (attempt + 1))
    return False  # pragma: no cover - the loop returns or raises
