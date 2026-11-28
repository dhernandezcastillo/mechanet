#!/usr/bin/env python3
"""Build the demo data behind the example figures of the documentation: illustrative numbers only.

Nothing here is a DFT result. Every calculation is run by the test suite's stand-in for VASP
(tests/support.py, FAKE_VASP): it writes VASP-formatted files whose energies, forces and local
magnetic moments are set below (energies through its ``ctl/eshift_<stage>`` markers, forces from a
harmonic model in ``harmonic.json``, moments from ``moments.json``). SLURM is stood in for too:
``sbatch`` hands out job numbers and ``squeue`` lists the jobs this script declares, so the job
states of the status page are made up. Every picture with energies says "illustrative numbers".

Everything else is MechaNet itself, run through its command line (``mechanet.cli.main``; the
stand-in jobs run ``mechanet run-state`` in interpreters of their own, as jobs do) on the public
RuO2(110) example (`mechanet examples RuO2_110`, `mechanet init --yes`), in a temporary folder:

1. analysis: the adsorbate-evolution (aem) campaign of tutorial 4. Designed formation free
   energies on the open Ru site m0038 at the screening level (02_final energy plus tabulated
   ZPE - TS): steps of 0.80, 1.60, 1.40 and 1.12 eV at 0 V vs RHE. Frequencies (04_static,
   05_freq) come from a harmonic model, so `mechanet thermo` reaches the free-energy level, where
   the steps move by a few hundredths of an eV. Synthetic local moments for the panel under the
   profile.
2. status: an aem + bifunctional campaign caught in the middle of a run: finished, running, queued,
   to continue (stopped at the time limit), needs you (failed attempts), not started, and one
   finished structure that the last collect did not accept (its proton moved to the bridging O).
3. surface: tutorial 6. A coverage campaign (bridging O: O, OH; open Ru: empty, O, OH) with
   designed formation energies, its surface Pourbaix diagram and candidates, and the mechanism
   campaign built on the first candidate.

Written into OUT (the docs folder of this checkout unless --out is given):

    OUT/_extra/status-example.html     the page `mechanet status` writes (made-up job states)
    OUT/images/*.png, *.svg            figures and screenshots (headless Edge or Chrome, if found)
    OUT/data/demo/*.txt, report.md     what each command printed (stderr, then stdout), with the
                                       temporary folder written as ... (.../ruo2/campaign), as the
                                       tutorials print paths

Run it from the checkout (it imports src/ and tests/support.py there; it writes nothing else into
the checkout). It takes a few minutes:

    python -B docs/data/make_demo.py
    python -B docs/data/make_demo.py --out /tmp/demo --keep /tmp/demo-work
"""

from __future__ import annotations

import argparse
import contextlib
import csv
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from unittest import mock

HERE = Path(__file__).resolve().parent
NOTE = "illustrative numbers"
JOB_ID0 = 48211  # the first job number the stand-in sbatch hands out
START_GAP_S = 0.4  # between the starts of two stand-in jobs

# Molecular references in the format `mechanet references --collect` writes. Synthetic values.
REFERENCES = {
    "temperature_K": 298.15,
    "protocol_id": "illustrative numbers of the MechaNet documentation, not a DFT protocol",
    "H2": {"energy_e0_eV": -6.77, "free_energy_correction_eV": -0.04, "phase": "gas"},
    "H2O": {
        "energy_e0_eV": -14.22,
        "free_energy_correction_eV": -0.01,
        "phase": "liquid",
        "Gcorr_pressure_bar": 0.035,
    },
    "oxygen_reference": {"method": "water_formation", "delta_G_2H2O_to_O2_2H2_eV": 4.92, "temperature_K": 298.15},
}
MU_H2O = REFERENCES["H2O"]["energy_e0_eV"] + REFERENCES["H2O"]["free_energy_correction_eV"]
HALF_H2 = 0.5 * (REFERENCES["H2"]["energy_e0_eV"] + REFERENCES["H2"]["free_energy_correction_eV"])
TABULATED = {"O": 0.05, "H": 0.30}  # thermodynamics.electronic_mode_corrections (the defaults)
HARMONIC_K = 10.0  # eV/A^2 on every coordinate: H modes at 1649 cm-1, O modes at 412 cm-1

# 1. Formation free energy (eV, 0 V vs RHE, screening level) of each intermediate on m0038.
# Steps 0.80 (*OH), 1.60 (*O), 1.40 (*OOH), 1.12 (O2 release); bound O2 lies 0.08 eV above O2 gone.
AEM_LEVELS = {None: 0.0, "OH": 0.80, "O": 2.40, "OOH": 3.80, "OO": 5.00}
# Synthetic local moments (muB) along the cycle. Every atom not named has 0. "bridge" is the bridging
# O nearest to the site metal, "neighbour" the nearest other Ru.
MOMENTS = {
    None: {"metal": 0.00, "bridge": 0.00, "neighbour": 0.00},
    "OH": {"metal": 0.42, "bound": 0.12, "bridge": 0.04, "neighbour": 0.03},
    "O": {"metal": 0.61, "bound": 0.68, "bridge": 0.15, "neighbour": 0.08},
    "OOH": {"metal": 0.28, "bound": 0.06, "outer": 0.03, "bridge": 0.02, "neighbour": 0.02},
    "OO": {"metal": 0.35, "bound": 0.31, "outer": 0.47, "bridge": 0.05, "neighbour": 0.04},
}

# 2. What each start of the status campaign went through, by intermediate (the sites that differ
# from the slab as given) and start, in the order of the state IDs:
#   finished        submitted, ran through 02_final
#   moved           as finished, but its H moved to the bridging O: the collect does not accept it
#   running_final   submitted, 01_loose done; squeue lists the job as running (02_final)
#   running_loose   submitted; squeue lists the job as running (01_loose)
#   queued          submitted; squeue lists the job as pending
#   stopped_final   submitted, 02_final stopped at the time limit (STOPCAR)
#   stopped_loose   submitted, 01_loose stopped at the time limit
#   loose_only      submitted, only 01_loose ran (the job ended before 02_final began)
#   failed_final    submitted, 02_final failed (forces above the criterion)
#   failed_loose    submitted, 01_loose failed (VASP ended without its footer)
#   idle            never submitted
STATUS_PLAN = {
    (): ["finished"],
    (("m0038", "OH"),): ["moved"],
    (("m0038", "O"),): ["finished"],
    (("m0038", "OOH"),): ["finished", "finished", "running_final", "stopped_final"],
    (("m0038", "OO"),): ["finished", "running_loose", "queued", "queued"],
    (("a0016", "OH"),): ["finished"],
    (("a0016", "OH"), ("m0046", "OH")): ["finished"],
    (("a0016", "OH"), ("m0046", "O")): ["finished"],
    (("a0016", "OH"), ("m0046", "OOH")): ["finished", "failed_final", "idle", "idle"],
    (("a0016", "OH"), ("m0046", "OO")): ["running_final", "running_loose", "queued", "idle"],
    (("m0038", "OH"), ("m0046", "OH")): ["finished"],
    (("m0038", "O"), ("m0046", "OH")): ["running_final", "queued"],
    (("m0038", "O"), ("m0046", "O")): ["queued"],
    (("m0038", "O"), ("m0046", "OOH")): ["loose_only", "idle", "idle", "idle"],
    (("m0038", "OH"), ("m0046", "OOH")): ["stopped_loose", "failed_loose", "idle", "idle"],
    (("m0038", "OH"), ("m0046", "OO")): ["idle", "idle", "idle", "idle"],
}
SUBMITTED = {
    "finished",
    "moved",
    "running_final",
    "running_loose",
    "queued",
    "stopped_final",
    "stopped_loose",
    "loose_only",
    "failed_final",
    "failed_loose",
}
RUNNING_FOR = ["9:41:07", "6:15:52", "3:02:19", "1:48:33", "0:22:10", "0:05:41"]  # elapsed, 24 h walltime
PENDING_WHY = ["Priority", "Priority", "Resources", "Priority", "Priority", "Priority"]
OPENED_CYCLE = "bifunctional_m0038_a0019_BF2"  # the cycle opened in the screenshot (five steps, one chemical)

# 3. Coverage: formation free energy (eV, 0 V vs RHE, screening level) of a site state counted
# from the slab as given, and the interaction of two changed sites within the pair distance.
COVERAGE = {"states": {"bridge": ["O", "OH"], "open_metal": ["empty", "O", "OH"]}}
SITE_TERMS = {"bridge": {"OH": -0.55}, "open_metal": {"OH": 0.80, "O": 2.10}}
PAIR_TERMS = {
    ("bridge", "OH", "bridge", "OH"): 0.10,
    ("bridge", "OH", "open_metal", "O"): -0.10,
    ("bridge", "OH", "open_metal", "OH"): -0.05,
    ("open_metal", "O", "open_metal", "O"): 0.10,
    ("open_metal", "O", "open_metal", "OH"): -0.05,
    ("open_metal", "OH", "open_metal", "OH"): -0.05,
}
WINDOW = "1.0:1.8"

PROFILE = """mechanet_cluster: 1
name: hpc
description: stand-in profile of the documentation demo (no real cluster)
sbatch: {nodes: 1, ntasks: 64, time: "24:00:00"}
vasp_command: [%s, -I, %s]
"""
JOB_CODE = "import sys; sys.path.insert(0, %r); from mechanet.cli import main; sys.exit(main(sys.argv[1:]))"


# ---------------------------------------------------------------------------
# Running MechaNet
# ---------------------------------------------------------------------------


class Demo:
    def __init__(self, repo, work, out):
        self.repo, self.work, self.out = repo, work, out
        self.text_dir, self.image_dir, self.extra_dir = out / "data" / "demo", out / "images", out / "_extra"
        for folder in (self.text_dir, self.image_dir, self.extra_dir):
            folder.mkdir(parents=True, exist_ok=True)
        self.written, self.roots, self.problems, self.retried = [], [], [], []
        self.job_id = JOB_ID0 - 1
        from mechanet.cli import main

        self.main = main

    # -- the command line -------------------------------------------------

    def run(self, args, cwd, ok=(0,)):
        """mechanet ARGS in folder CWD: (stdout, stderr). Stops on an unexpected exit code."""
        out, err = io.StringIO(), io.StringIO()
        before = os.getcwd()
        os.chdir(cwd)
        try:
            with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
                code = self.main([str(a) for a in args])
        finally:
            os.chdir(before)
        if code not in ok:
            raise SystemExit(
                f"mechanet {' '.join(map(str, args))} exited {code} in {cwd}:\n{out.getvalue()}\n{err.getvalue()}"
            )
        return out.getvalue(), err.getvalue()

    def show(self, name, args, cwd, ok=(0,)):
        """Run mechanet and keep what it printed in NAME.txt (stderr first, as a terminal shows it)."""
        out, err = self.run(args, cwd, ok)
        command = "$ mechanet " + " ".join(str(a) for a in args)
        text = "\n".join(p.rstrip("\n") for p in (command, self.tidy(err), self.tidy(out)) if p.strip())
        self.save_text(f"{name}.txt", text + "\n")
        return out, err

    def tidy(self, text):
        """TEXT without the temporary folders, as the tutorials print paths: .../ruo2/campaign, with /."""
        for root in sorted(self.roots, key=len, reverse=True):
            text = text.replace(root, "...")
        if os.sep == "\\":
            text = text.replace("\\", "/")
        return text

    def save_text(self, name, text):
        path = self.text_dir / name
        path.write_text(text, encoding="utf-8", newline="\n")
        self.written.append(path)
        return path

    def keep_root(self, folder):
        for spelling in (str(folder), str(Path(folder).resolve()), os.path.realpath(folder)):
            if spelling not in self.roots:
                self.roots.append(spelling)

    # -- stand-ins --------------------------------------------------------

    def setup(self):
        """The stand-in VASP, synthetic PAW files and a cluster profile that runs the stand-in."""
        from support import FAKE_VASP, write_potcars

        self.keep_root(self.work)
        config = self.work / "config"
        (config / "clusters").mkdir(parents=True)
        os.environ["MECHANET_CONFIG_DIR"] = str(config)
        self.fake = self.work / "fake_vasp.py"
        self.fake.write_text(FAKE_VASP, encoding="utf-8")
        self.potcars = write_potcars(self.work, ("Ru", "O", "H"))
        profile = PROFILE % (json.dumps(sys.executable), json.dumps(str(self.fake)))
        (config / "clusters" / "hpc.yaml").write_text(profile, encoding="utf-8")

    def project(self, name, scope, coverage=None, record=None):
        """`mechanet examples RuO2_110` and `mechanet init --yes` in WORK/NAME (their output kept as
        RECORD-examples.txt and RECORD-init.txt when RECORD is given), then the stand-in's PAW files
        and the synthetic references in project.yaml. The cluster profile is `hpc`, as in tutorial 3."""
        import yaml

        parent = self.work / name
        parent.mkdir()
        self.keep_root(parent)
        steps = (
            ("examples", ["examples", "RuO2_110"]),
            ("init", ["init", "RuO2_110.vasp", "ruo2", "--scope", scope, "--cluster", "hpc", "--yes"]),
        )
        for step, args in steps:
            if record:
                self.show(f"{record}-{step}", args, parent)
            else:
                self.run(args, parent)
        project = parent / "ruo2"
        data = yaml.safe_load((project / "project.yaml").read_text(encoding="utf-8"))
        data["vasp"]["potcars"] = dict(self.potcars)  # synthetic files, titled PAW_PBE Ru etc.
        data["vasp"].pop("potcar_dir", None)
        data["vasp"].pop("potcar_variants", None)
        data["thermodynamics"]["references"] = "inputs/references.json"
        if coverage:
            data["scope"]["coverage"] = coverage
        (project / "project.yaml").write_text(yaml.safe_dump(data, sort_keys=False), encoding="utf-8")
        (project / "inputs" / "references.json").write_text(json.dumps(REFERENCES, indent=1), encoding="utf-8")
        return project

    @contextlib.contextmanager
    def slurm(self, listing=()):
        """sbatch and squeue stand-ins: sbatch hands out job numbers, squeue --user prints LISTING
        (job|state|folder|elapsed|left|name|reason, as many fields as its --format asks for) and
        knows no other job."""
        real_run, real_which = subprocess.run, shutil.which

        def run(command, *args, **kwargs):
            if isinstance(command, (list, tuple)) and command and command[0] in ("sbatch", "squeue"):
                if command[0] == "sbatch":
                    self.job_id += 1
                    return subprocess.CompletedProcess(command, 0, f"{self.job_id}\n", "")
                if any(str(a).startswith("--user=") for a in command):
                    form = next((str(a) for a in command if str(a).startswith("--format=")), "--format=" + "|" * 6)
                    fields = form.count("|") + 1
                    lines = ["|".join(line.split("|")[:fields]) + "\n" for line in listing]
                    return subprocess.CompletedProcess(command, 0, "".join(lines), "")
                return subprocess.CompletedProcess(command, 1, "", "slurm_load_jobs error: Invalid job id specified\n")
            return real_run(command, *args, **kwargs)

        def which(name, *args, **kwargs):
            return f"/usr/bin/{name}" if name in ("sbatch", "squeue") else real_which(name, *args, **kwargs)

        with mock.patch("subprocess.run", run), mock.patch("shutil.which", which):
            yield

    def jobs(self, campaign, items, workers=None):
        """`mechanet run-state` for many states at once, each in an interpreter of its own, as the jobs
        of a run on an HPC system. ITEMS: (state ID, through, True if it must succeed).

        The PAW files are assembled once before (`mechanet prepare --potcars`), and the jobs start at
        least START_GAP_S apart. On Windows two jobs that rewrite the same cached file of the PAW files
        at the same moment can still fail with "Access is denied" before anything ran (a file that is
        being replaced cannot be open elsewhere there); such a job is started again."""
        self.run(["prepare", campaign, "--potcars", "--states", ",".join(sorted({i[0] for i in items}))], campaign)
        code = JOB_CODE % str(self.repo / "src")
        env = {k: v for k, v in os.environ.items() if not k.startswith("SLURM_")}
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        gate, next_start = threading.Lock(), [0.0]

        def one(item):
            state_id, through, _ = item
            args = ["run-state", str(campaign / "states" / state_id), "--through", through, "--execute"]
            for attempt in range(6):
                with gate:
                    time.sleep(max(0.0, next_start[0] - time.time()))
                    next_start[0] = time.time() + START_GAP_S
                done = subprocess.run(
                    [sys.executable, "-I", "-B", "-c", code, *args],
                    capture_output=True,
                    text=True,
                    env=env,
                    cwd=campaign,
                    timeout=3600,
                )
                denied = any(
                    w in done.stderr for w in ("Permission denied", "Access is denied", "WinError 5", "WinError 32")
                )
                raced = done.returncode == 2 and denied and "potcars" in done.stderr
                if not raced:
                    break
                self.retried.append(f"{state_id}: {done.stderr.strip()[:160]}")
                time.sleep(0.5 + attempt)
            return done

        with ThreadPoolExecutor(max_workers=workers or max(2, min(8, (os.cpu_count() or 2) - 1))) as pool:
            for item, done in zip(items, pool.map(one, items)):
                if (done.returncode == 0) != item[2]:
                    raise SystemExit(f"run-state {item} exited {done.returncode}:\n{done.stdout}\n{done.stderr}")

    @staticmethod
    def harmonic(state):
        """Forces F = -K (x - x0) around the start: every stage converges where it starts, and the
        partial Hessian is K."""
        from mechanet.structure import read_poscar

        positions = read_poscar(state / "POSCAR").positions.reshape(-1)
        n = len(positions)
        stiffness = [[HARMONIC_K if i == j else 0.0 for j in range(n)] for i in range(n)]
        (state / "harmonic.json").write_text(json.dumps({"x0": positions.tolist(), "K": stiffness}))

    @staticmethod
    def set_energy(state, target, stages=("02_final", "04_static", "05_freq")):
        """E0 of TARGET in these stages: the stand-in's E0 (sigma -> 0) is -100.003 + shift after the
        last ionic step of a relaxation, -100.002 + shift in a single point."""
        ctl = state / "ctl"
        ctl.mkdir(exist_ok=True)
        for stage in stages:
            offset = 100.003 if stage in ("01_loose", "02_final") else 100.002
            (ctl / f"eshift_{stage}").write_text(f"{target + offset:.6f}")

    @staticmethod
    def screening_target(meta, level):
        """The 02_final E0 that gives formation free energy LEVEL at 0 V vs RHE at the screening level:
        G = E0 + 0.05 eV per added O + 0.30 eV per added H, counted from the slab as given (E0 = -100)."""
        delta = {k: v for k, v in (meta.get("delta_atoms") or {}).items() if v}
        n_o, n_h = delta.get("O", 0), delta.get("H", 0)
        target = -100.0 + n_o * MU_H2O - (2 * n_o - n_h) * HALF_H2 + level
        return target - TABULATED["O"] * n_o - TABULATED["H"] * n_h

    # -- pictures ---------------------------------------------------------

    def keep_image(self, source, name, note=True):
        """Copy a figure into OUT/images, with "illustrative numbers" drawn on it."""
        target = self.image_dir / name
        if Path(source).suffix == ".svg":
            text = Path(source).read_text(encoding="utf-8")
            target.write_text(stamp_svg(text) if note else text, encoding="utf-8", newline="\n")
        else:
            from PIL import Image

            image = Image.open(source).convert("RGB")
            (stamp_png(image) if note else image).save(target, optimize=True)
        self.written.append(target)
        return target

    def card(self, source, name, crop=None, note=True, size=(1200, 900)):
        """A gallery card (4:3): the figure, or its CROP box in pixels, fitted on its own background."""
        from PIL import Image

        image = Image.open(source).convert("RGB")
        if crop:
            image = image.crop(tuple(round(v) for v in crop))
        width, height = size
        scale = min(width / image.width, height / image.height)
        fitted = image.resize((round(image.width * scale), round(image.height * scale)), Image.LANCZOS)
        canvas = Image.new("RGB", size, image.getpixel((2, 2)))
        canvas.paste(fitted, ((width - fitted.width) // 2, (height - fitted.height) // 2))
        if note:
            canvas = stamp_png(canvas)
        target = self.image_dir / name
        canvas.save(target, optimize=True)
        self.written.append(target)
        return target


def stamp_png(image, text=NOTE):
    """TEXT in small grey letters in the top right corner of IMAGE."""
    from PIL import ImageDraw, ImageFont

    size = max(14, round(image.width / 64))
    try:
        import matplotlib

        font = ImageFont.truetype(str(Path(matplotlib.get_data_path()) / "fonts" / "ttf" / "DejaVuSans.ttf"), size)
    except (ImportError, OSError):
        font = ImageFont.load_default()
    draw = ImageDraw.Draw(image)
    box = draw.textbbox((0, 0), text, font=font)
    margin = round(size * 0.7)
    draw.text((image.width - (box[2] - box[0]) - margin, margin - box[1]), text, fill=(137, 135, 129), font=font)
    return image


def stamp_svg(text, note=NOTE):
    """The same note as a <text> element in the top right corner of a matplotlib SVG."""
    match = re.search(r'viewBox="([-\d.]+) ([-\d.]+) ([\d.]+) ([\d.]+)"', text)
    width = float(match.group(3)) if match else 500.0
    element = (
        f'<text x="{width - 6:.1f}" y="13" text-anchor="end" font-family="DejaVu Sans, Arial, sans-serif" '
        f'font-size="8" fill="#898781">{note}</text>\n'
    )
    head, tail = text.rsplit("</svg>", 1)
    return head + element + "</svg>" + tail


def changed_sites(occupancy, native):
    """The sites of OCCUPANCY that differ from the slab as given, as a sorted tuple of (site, state)."""
    return tuple(sorted((site, state) for site, state in (occupancy or {}).items() if state != native.get(site)))


def states_of(campaign):
    from mechanet.fileio import read_json

    return [(p.parent, read_json(p)) for p in sorted((campaign / "states").glob("*/state.json"))]


# ---------------------------------------------------------------------------
# 1. The analysis campaign (tutorial 4)
# ---------------------------------------------------------------------------


def analysis(demo):
    import numpy as np

    from mechanet.fileio import read_json, write_json
    from mechanet.structure import minimum_image, read_poscar

    project = demo.project("oer-tutorial", "aem")
    demo.run(["generate"], project)
    campaign = project / "campaign"
    states = states_of(campaign)
    for state, meta in states:
        occupancy = meta.get("occupancy") or {}
        status = occupancy.get("m0038")
        if set(occupancy) - {"m0038"} or status not in AEM_LEVELS:
            raise SystemExit(f"unexpected intermediate in the aem campaign: {meta['node_id']} {occupancy}")
        demo.set_energy(state, demo.screening_target(meta, AEM_LEVELS[status]))
        demo.harmonic(state)
        structure = read_poscar(state / "POSCAR")
        ids = meta["atom_ids"]
        where = dict(zip(ids, structure.positions))
        ruthenium = [x for x, element in zip(ids, structure.symbols) if element == "Ru" and x != "a0038"]

        def distance(atom, where=where, cell=structure.cell):
            return float(np.linalg.norm(minimum_image(where[atom] - where["a0038"], cell)))

        roles = {
            "metal": "a0038",
            "bound": "m0038",
            "outer": "d_m0038",
            "bridge": min(["a0016", "a0019"], key=distance),
            "neighbour": min(ruthenium, key=distance),
        }
        values = {roles[role]: value for role, value in MOMENTS[status].items()}
        write_json(state / "moments.json", [values.get(x, 0.0) for x in ids])
    demo.run(["prepare"], project)
    demo.jobs(campaign, [(state.name, "final", True) for state, _ in states])

    demo.show("collect", ["collect"], project)
    demo.show("thermo-electronic-only", ["thermo", "--electronic-only"], project)
    demo.show("select", ["select"], project)
    chosen = read_json(campaign / "thermo_selection.json")["state_ids"]
    demo.jobs(campaign, [(sid, "freq", True) for sid in chosen])
    demo.show("collect-frequencies", ["collect"], project)
    demo.show("thermo", ["thermo"], project)
    demo.show("show-cycle", ["show-cycle", "aem_m0038_AEM"], project)
    demo.show("plot-profile", ["plot-profile", "aem_m0038_AEM", "--potential", "1.23", "--no-moments"], project)
    figure = max((campaign / "analysis").glob("profile_*.png"), key=lambda p: p.stat().st_mtime)
    demo.keep_image(figure, "profile-ruo2.png")
    demo.keep_image(figure.with_suffix(".svg"), "profile-ruo2.svg")
    demo.card(figure, "gallery-profile.png")
    demo.show("plot-profile-moments", ["plot-profile", "aem_m0038_AEM", "--potential", "1.23"], project)
    demo.keep_image(figure, "profile-moments-ruo2.png")
    demo.keep_image(figure.with_suffix(".svg"), "profile-moments-ruo2.svg")
    demo.show("pathways-rank", ["pathways", "--rank"], project)
    demo.show("pourbaix-plot", ["pourbaix", "--plot"], project)
    diagram = campaign / "pourbaix" / "pourbaix.png"
    demo.keep_image(diagram, "pourbaix-ruo2.png")
    demo.keep_image(diagram.with_suffix(".svg"), "pourbaix-ruo2.svg")
    demo.card(diagram, "gallery-pourbaix.png")
    demo.show("report", ["report"], project)
    demo.save_text("report.md", demo.tidy((campaign / "report.md").read_text(encoding="utf-8")))
    with demo.slurm():
        demo.show("status", ["status"], project)
        demo.show("status-cycles", ["status", "--cycles"], project)


# ---------------------------------------------------------------------------
# 2. A campaign in the middle of a run (the status page)
# ---------------------------------------------------------------------------


def move_proton(demo, campaign, state_id, pattern, rename):
    """The relaxed structure of STATE_ID becomes PATTERN, as a relaxation can change it: each atom goes
    where the builder puts the atom it is renamed to (RENAME, else itself), and the run record keeps
    the new CONTCAR's hash (as tests/test_surface_campaign.py does)."""
    from mechanet.builder import Builder
    from mechanet.fileio import file_hash, read_json, write_json
    from mechanet.plugins import default_registry
    from mechanet.structure import read_poscar, write_poscar

    config = read_json(campaign / "config.json")
    builder = Builder(config, demo.work / "builder", base_dir=campaign, registry=default_registry())
    target = builder.structure(dict(pattern), None)[0]
    where = dict(zip(target.ids, target.positions))
    state = campaign / "states" / state_id
    ids = read_json(state / "state.json")["atom_ids"]
    contcar = state / "02_final" / "CONTCAR"
    relaxed = read_poscar(contcar)
    for k, atom in enumerate(ids):
        relaxed.positions[k] = where[rename.get(atom, atom)]
    write_poscar(contcar, relaxed)
    attempt = read_json(state / "02_final" / "attempt.json")
    recorded = attempt["output_hashes"]
    if isinstance(recorded.get("CONTCAR"), dict):
        recorded["CONTCAR"]["sha256"] = file_hash(contcar)
    else:
        recorded["CONTCAR"] = file_hash(contcar)
    write_json(state / "02_final" / "attempt.json", attempt)


def status(demo):
    from mechanet.fileio import read_json

    project = demo.project("status-example", "aem+bifunctional")
    demo.run(["generate"], project)
    campaign = project / "campaign"
    native = {s["id"]: s["native"] for s in read_json(campaign / "sites.json")["sites"]}
    plan, seen = {}, {}
    for state, meta in states_of(campaign):
        key = changed_sites(meta.get("occupancy"), native)
        k = seen[key] = seen.get(key, -1) + 1
        groups = STATUS_PLAN.get(key, [])
        plan[state.name] = groups[k] if k < len(groups) else "idle"
        demo.harmonic(state)
        for group, marker in (
            ("stopped_final", "stop_02_final"),
            ("stopped_loose", "stop_01_loose"),
            ("failed_final", "fail_02_final"),
            ("failed_loose", "crash_first_loop_01_loose"),
        ):
            if plan[state.name] == group:
                (state / "ctl").mkdir(exist_ok=True)
                (state / "ctl" / marker).write_text("")
    missing = sorted(set(STATUS_PLAN) - set(seen))
    if missing:
        demo.problems.append(f"status: intermediates of the plan not in the campaign: {missing}")
    demo.run(["prepare"], project)
    submitted = sorted(sid for sid, group in plan.items() if group in SUBMITTED)
    (campaign / "submitted.txt").write_text("\n".join(submitted) + "\n")
    with demo.slurm():
        demo.run(["submit", "--states", "@campaign/submitted.txt", "--execute"], project)
    runs = []
    for sid, group in sorted(plan.items()):
        if group in ("finished", "moved", "stopped_final", "stopped_loose"):
            runs.append((sid, "final", True))
        elif group in ("running_final", "loose_only"):
            runs.append((sid, "loose", True))
        elif group in ("failed_final", "failed_loose"):
            runs.append((sid, "final", False))
    demo.jobs(campaign, runs)
    for sid, group in plan.items():
        if group == "moved":  # *OH on m0038: its H ends on the bridging O next to it (a0019)
            move_proton(demo, campaign, sid, {"m0038": "O", "a0019": "OH"}, {"h_m0038": "h_a0019"})
    demo.run(["collect"], project)

    # What squeue says: job|state|folder|elapsed|time left|name|reason, the earliest job running longest.
    ledger = {e["state_id"]: e for e in read_json(campaign / "submissions.json")["entries"]}
    listing, running, pending = [], 0, 0
    for sid, group in sorted(plan.items(), key=lambda item: int(ledger.get(item[0], {}).get("job_id") or 0)):
        job, folder = ledger.get(sid, {}).get("job_id"), campaign.resolve() / "states" / sid
        if group.startswith("running"):
            elapsed = RUNNING_FOR[running % len(RUNNING_FOR)]
            h, m, s = (int(x) for x in elapsed.split(":"))
            left = 24 * 3600 - (3600 * h + 60 * m + s)
            left = f"{left // 3600}:{left // 60 % 60:02d}:{left % 60:02d}"
            listing.append(f"{job}|RUNNING|{folder}|{elapsed}|{left}|mn_{sid}|None")
            running += 1
        elif group == "queued":
            why = PENDING_WHY[pending % len(PENDING_WHY)]
            listing.append(f"{job}|PENDING|{folder}|0:00|1-00:00:00|mn_{sid}|{why}")
            pending += 1
    with demo.slurm(listing):
        demo.show("status-example", ["status"], project)
        demo.show("status-example-cycles", ["status", "--cycles"], project)
    page = demo.extra_dir / "status-example.html"
    page.write_text(demo.tidy((campaign / "status.html").read_text(encoding="utf-8")), encoding="utf-8", newline="\n")
    demo.written.append(page)
    groups = {}
    for group in plan.values():
        groups[group] = groups.get(group, 0) + 1
    return page, groups


# ---------------------------------------------------------------------------
# 3. Surface first (tutorial 6)
# ---------------------------------------------------------------------------


def surface(demo):
    import numpy as np

    from mechanet.fileio import read_json
    from mechanet.structure import minimum_image, read_poscar

    project = demo.project("surface-tutorial", "aem", coverage=COVERAGE, record="surface-0")
    demo.show("surface-1-count", ["generate", "--coverage", "--count"], project)
    demo.show("surface-2-generate", ["generate", "--coverage"], project)
    coverage = project / "coverage"
    sites = {s["id"]: s for s in read_json(coverage / "sites.json")["sites"]}
    native = {sid: s["native"] for sid, s in sites.items()}
    reference = coverage / "states" / "ref"
    ref = read_poscar(reference / "POSCAR")
    where = dict(zip(read_json(reference / "state.json")["atom_ids"], ref.positions))

    def place(site):  # an open metal site sits on its metal
        return where[sites[site].get("metal") or ("a" + site[1:] if site.startswith("m") else site)]

    def near(a, b):
        return float(np.linalg.norm(minimum_image(place(a) - place(b), ref.cell))) <= 3.3

    levels = {}
    for state, meta in states_of(coverage):
        changes = changed_sites(meta.get("occupancy"), native)
        level = sum(SITE_TERMS[sites[s]["kind"]][x] for s, x in changes)
        for i, (a, x) in enumerate(changes):
            for b, y in changes[i + 1 :]:
                pair = tuple(sorted([(sites[a]["kind"], x), (sites[b]["kind"], y)]))
                key = (pair[0][0], pair[0][1], pair[1][0], pair[1][1])
                if near(a, b):
                    level += PAIR_TERMS.get(key, 0.0)
        levels[meta["node_id"]] = level
        demo.set_energy(state, demo.screening_target(meta, level), stages=("02_final",))
        demo.harmonic(state)
    with demo.slurm():
        demo.show("surface-3-submit", ["submit", "coverage", "--execute"], project)
    demo.jobs(coverage, [(state.name, "final", True) for state, _ in states_of(coverage)])
    with demo.slurm():
        demo.show("surface-4-status", ["status", "coverage"], project)
    demo.show("surface-5-review", ["review", "coverage"], project)
    demo.show(
        "surface-6-pourbaix",
        ["pourbaix", "coverage", "--screening", "--scale", "RHE", "--window", WINDOW, "--figures"],
        project,
    )
    lines = coverage / "pourbaix" / "pourbaix_lines.png"
    demo.keep_image(lines, "surface-lines.png")
    demo.keep_image(lines.with_suffix(".svg"), "surface-lines.svg")
    demo.show("surface-7-select", ["select", "coverage", "--candidates"], project)
    with (coverage / "pourbaix" / "candidates.csv").open(newline="", encoding="utf-8") as stream:
        first = next(csv.DictReader(stream))["node_id"]
    demo.show("surface-8-generate-on", ["generate", "--on", first], project)
    return levels, first


# ---------------------------------------------------------------------------
# Screenshots of the status page
# ---------------------------------------------------------------------------

MEASURE = """<script>(function(){
  var main = document.querySelector("main").getBoundingClientRect();
  var out = {page: [0, 0, document.documentElement.scrollWidth, main.bottom + scrollY]};
  function box(name, first, last) {
    if (!first) return;
    var a = first.getBoundingClientRect(), b = (last || first).getBoundingClientRect();
    out[name] = [Math.min(a.left, b.left) + scrollX, a.top + scrollY, Math.max(a.right, b.right) + scrollX,
                 b.bottom + scrollY];
  }
  var heads = Array.prototype.slice.call(document.querySelectorAll("h2, h3"));
  function head(text, tag) { return heads.filter(function(h){ return h.tagName === tag &&
    h.textContent.trim().indexOf(text) === 0; })[0]; }
  function panelAfter(h) {
    var n = h && h.nextElementSibling;
    while (n && !n.classList.contains("panel")) n = n.nextElementSibling;
    return n;
  }
  var aem = head("aem", "H3"), bf = head("bifunctional", "H3");
  box("top", document.querySelector("main h1"), panelAfter(aem));
  box("aem", aem, panelAfter(aem));
  box("bifunctional", bf, panelAfter(bf));
  var held = head("Finished, but not accepted", "H2");
  box("not_accepted", held, panelAfter(aem));
  box("cycle", document.getElementById(%s));
  var pre = document.createElement("pre"); pre.id = "mn-boxes"; pre.textContent = JSON.stringify(out);
  document.body.appendChild(pre);
})();</script>"""


def browser():
    """A Chromium browser that can run headless (Edge or Chrome), or None."""
    names = [
        "msedge",
        "microsoft-edge",
        "microsoft-edge-stable",
        "google-chrome",
        "google-chrome-stable",
        "chromium",
        "chromium-browser",
        "chrome",
    ]
    for name in names:
        found = shutil.which(name)
        if found:
            return found
    for path in (
        r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe",
        r"C:\Program Files\Microsoft\Edge\Application\msedge.exe",
        r"C:\Program Files\Google\Chrome\Application\chrome.exe",
        "/Applications/Microsoft Edge.app/Contents/MacOS/Microsoft Edge",
        "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    ):
        if Path(path).is_file():
            return path
    return None


def screenshots(demo, page, width=1040, scale=2):
    """status-page, status-grid, status-cycle, status-not-accepted and gallery-status from the page."""
    exe = browser()
    if exe is None:
        demo.problems.append("no Edge or Chrome found: the screenshots of the status page were not made")
        return None
    from PIL import Image

    shots = demo.work / "shots"
    shots.mkdir(exist_ok=True)
    profile = shots / "profile"
    common = [
        exe,
        "--headless=new",
        f"--user-data-dir={profile}",
        "--no-first-run",
        "--no-default-browser-check",
        "--disable-extensions",
        "--hide-scrollbars",
        "--blink-settings=preferredColorScheme=1",
        "--virtual-time-budget=6000",
    ]
    # The page is laid out at WIDTH CSS pixels whatever the browser's window: a headless window does not
    # give its page the same width when it dumps the DOM as when it takes a screenshot.
    html = page.read_text(encoding="utf-8").replace(
        "</head>",
        f"<style>html,body{{width:{width}px!important;min-width:{width}px}}html{{overflow:hidden}}</style></head>",
        1,
    )
    copy = shots / "status.html"
    copy.write_text(html, encoding="utf-8")
    measure = shots / "measure.html"
    measure.write_text(html.replace("</body>", MEASURE % json.dumps("c-" + OPENED_CYCLE) + "</body>"), encoding="utf-8")
    fragment = "#c-" + OPENED_CYCLE  # the page opens the cycle its address names
    done = subprocess.run(
        [
            *common,
            f"--force-device-scale-factor={scale}",
            "--dump-dom",
            f"--window-size={width},1200",
            measure.as_uri() + fragment,
        ],
        capture_output=True,
        text=True,
        encoding="utf-8",
        timeout=180,
    )
    found = re.search(r'<pre id="mn-boxes">(.*?)</pre>', done.stdout, re.S)
    if not found:
        demo.problems.append(f"the status page could not be measured: {done.stderr[-500:]}")
        return None
    import html as markup

    boxes = json.loads(markup.unescape(found.group(1)))
    height = int(boxes["page"][3]) + 2
    full = shots / "full.png"
    subprocess.run(
        [
            *common,
            f"--force-device-scale-factor={scale}",
            f"--window-size={width},{height}",
            f"--screenshot={full}",
            copy.as_uri() + fragment,
        ],
        capture_output=True,
        text=True,
        timeout=180,
    )
    if not full.is_file():
        demo.problems.append("the browser wrote no screenshot of the status page")
        return None
    image = Image.open(full).convert("RGB")

    def cut(name, key, pad=14, top=None, left=None, right=None):
        if key not in boxes:
            demo.problems.append(f"screenshot {name}: no {key} on the page")
            return None
        x0, y0, x1, y1 = boxes[key]
        x0 = left if left is not None else x0 - pad
        x1 = right if right is not None else x1 + pad
        y0 = top if top is not None else y0 - pad
        region = tuple(round(v * scale) for v in (max(0, x0), max(0, y0), min(width, x1), y1 + pad))
        target = demo.image_dir / name
        image.crop(region).save(target, optimize=True)
        demo.written.append(target)
        return region

    main = boxes["top"]
    margin_left, margin_right = main[0] - 18, main[2] + 18
    cut("status-page.png", "top", top=0, left=margin_left, right=margin_right)
    cut("status-grid.png", "bifunctional", left=margin_left, right=margin_right)
    cut("status-not-accepted.png", "not_accepted", left=margin_left, right=margin_right)
    cut("status-cycle.png", "cycle", pad=6, left=margin_left, right=margin_right)  # cards lie 8 px apart
    # the card: the start of the bifunctional grid, 4:3
    x0, y0, x1, y1 = boxes["bifunctional"]
    w = min(x1 - x0 + 28, (y1 - y0 + 28) * 4 / 3)
    region = (x0 - 14, y0 - 14, x0 - 14 + w, y0 - 14 + w * 3 / 4)
    demo.card(full, "gallery-status.png", crop=[v * scale for v in region], note=False)
    return boxes


# ---------------------------------------------------------------------------


def check_private(demo):
    """Nothing in the written text names this machine, its user or the temporary folder."""
    import getpass
    import socket

    words = {w for w in (getpass.getuser(), socket.gethostname(), str(Path.home()), str(demo.work)) if w and len(w) > 2}
    for path in demo.written:
        if path.suffix in (".txt", ".md", ".html", ".svg"):
            text = path.read_text(encoding="utf-8")
            hits = sorted(w for w in words if w.lower() in text.lower())
            if hits:
                demo.problems.append(f"{path.name} contains {hits}")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--repo", default=None, help="the MechaNet checkout (default: the one this file is in)")
    parser.add_argument("--out", default=None, help="output folder (default: the docs folder of the checkout)")
    parser.add_argument("--keep", default=None, help="build in this folder and keep it (default: a temporary one)")
    parser.add_argument("--only", default="analysis,status,surface", help="parts to build (comma-separated)")
    args = parser.parse_args()

    repo = Path(args.repo).resolve() if args.repo else HERE.parents[1]
    if not (repo / "src" / "mechanet").is_dir() or not (repo / "tests" / "support.py").is_file():
        raise SystemExit(f"{repo} is not a MechaNet checkout (give --repo)")
    out = Path(args.out).resolve() if args.out else repo / "docs"
    sys.dont_write_bytecode = True  # nothing is written into the checkout
    os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
    sys.path[:0] = [str(repo / "src"), str(repo / "tests")]
    parts = set(args.only.split(","))

    started = time.time()
    with contextlib.ExitStack() as stack:
        if args.keep:
            work = Path(args.keep).resolve()
            if work.exists():
                shutil.rmtree(work)
            work.mkdir(parents=True)
        else:
            work = Path(stack.enter_context(tempfile.TemporaryDirectory(prefix="mechanet-demo-"))).resolve()
        demo = Demo(repo, work, out)
        demo.setup()
        timing = {}
        if "analysis" in parts:
            analysis(demo)
            timing["analysis"] = time.time() - started
        if "status" in parts:
            page, groups = status(demo)
            print("status campaign:", ", ".join(f"{g} {n}" for g, n in sorted(groups.items())))
            screenshots(demo, page)
            timing["status"] = time.time() - started
        if "surface" in parts:
            levels, first = surface(demo)
            print(f"coverage campaign: {len(levels)} starts; mechanism built on {first}")
            timing["surface"] = time.time() - started
        check_private(demo)
    from mechanet import __version__

    print(
        f"mechanet {__version__}; done in {time.time() - started:.0f} s ("
        + ", ".join(f"{k} until {v:.0f} s" for k, v in timing.items())
        + f"); wrote {len(demo.written)} files into {out}:"
    )
    for path in demo.written:
        print("  " + str(path.relative_to(out)))
    for problem in demo.problems:
        print("NOTE:", problem)
    for retry in demo.retried:
        print("job started again (Windows file race):", retry)


if __name__ == "__main__":
    main()
