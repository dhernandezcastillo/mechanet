"""Project files: one slab, its sites, the mechanism scope, the DFT protocol and a cluster profile.

``project.yaml`` records every decision of a study. ``mechanet init`` writes it from a slab
file (inspecting the slab and asking only what the structure cannot answer), and
``mechanet generate`` turns it into a campaign directory. Sections that configure the
calculations (``vasp``, ``frequency``, ``thermodynamics``, ...) are copied into the
campaign's ``config.json`` as written, completed with the defaults below; ``cluster`` is
resolved into the ``scheduler`` section and ``vasp.command``.

Layout written by ``mechanet init``::

    <project>/project.yaml
    <project>/slab/<slab file>, inspection.json, site_map.html, site_map.svg
    <project>/inputs/INCAR_loose, INCAR_final, KPOINTS, references.yaml
    <project>/campaign/            (written by `mechanet generate`)
"""

from __future__ import annotations

import copy
import json
import math
import platform
import re
import shutil
import sys
from importlib import resources
from pathlib import Path

import numpy as np

from . import __version__, elements
from .fileio import read_yaml, write_json

PROJECT_FILE = "project.yaml"
SCHEMA = 1
TOP_LEVEL = (
    "mechanet",
    "name",
    "reaction",
    "slab",
    "sites",
    "scope",
    "inputs",
    "vasp",
    "frequency",
    "refine",
    "thermo_selection",
    "thermodynamics",
    "analysis",
    "topology",
    "geometry",
    "cluster",
    "plugins",
    "origins",
    "notes",
    "surfaces",
)
SLAB_KEYS = (
    "file",
    "vacuum_axis",
    "surface_sign",
    "fixed",
    "frequency_atoms",
    "frequency_mask",
    "roles",
    "species_order",
    "spectator_molecules",
    "carried",
)
INPUT_KEYS = ("incar_loose", "incar_final", "kpoints")
# Keys each section accepts (a typo is an error, not a silently ignored setting).
SECTION_KEYS = {
    "scope": {"families", "pair_max_distance_A"},
    "inputs": set(INPUT_KEYS),
    "vasp": {
        "command",
        "common_overrides",
        "dft_u",
        "carried_moment_factor",
        "first_loop_nelm",
        "magmom_by_element",
        "magmom_by_id",
        "magmom_default",
        "max_attempts",
        "max_continuations",
        "potcar_dir",
        "potcar_variants",
        "potcars",
        "restart",
        "stage_overrides",
        "template_species_order",
    },
    "frequency": {
        "central",
        "method",
        "ediff",
        "potim",
        "nfree",
        "nelm",
        "max_force_eVA",
        "warn_force_eVA",
        "max_static_e0_shift_eV",
        "max_moment_change_muB",
        "delete_wavecar_after_use",
        "max_unit_failures_per_job",
        "prune_unit_outputs",
        "unit_prune_files",
    },
    "refine": {"ediff", "ediffg", "ibrion", "nsw"},
    "thermo_selection": {"energy_window_eV", "max_variants_per_node", "duplicate_energy_eV", "duplicate_max_shift_A"},
    "thermodynamics": {
        "references",
        "potentials_V",
        "potential_scale",
        "pH",
        "temperature_K",
        "activities",
        "low_frequency_cutoff_cm1",
        "imaginary_tolerance_cm1",
        "water_equilibrium_pressure_bar",
        "electronic_mode_corrections",
    },
    "analysis": {"require_input_hashes", "max_eentro_eV", "moment_change_muB", "moment_site_radius_A"},
    "topology": {"shared_proton_max_OH_A", "hysteresis_A", "free_molecules", "read_by_position", "follow_slab"},
    "geometry": {
        "symmetry_reduction",
        "symmetry_tolerance_A",
        "symmetry_moment_tolerance_muB",
        "merge_sites_within_A",
        "pair_max_distance_A",
        "anchor_min_M_O_X_angle_deg",
        "clash_floors_A",
        "coupled_pair_lift_A",
        "coupled_pair_bonded",
        "orientation_search",
        "side_on_OO",
    },
}

# Calculation settings written into every campaign config.json unless the project sets them.
DEFAULT_SECTIONS = {
    "vasp": {"max_attempts": 2, "max_continuations": 8, "common_overrides": {}, "stage_overrides": {}},
    "frequency": {
        "central": "final",
        "method": "displacements",
        "ediff": 1e-6,
        "potim": 0.015,
        "nfree": 2,
        "nelm": 120,
        "max_static_e0_shift_eV": 0.01,
        "max_moment_change_muB": 0.5,
        "delete_wavecar_after_use": True,
        "max_unit_failures_per_job": 3,
        "prune_unit_outputs": True,
    },
    "refine": {"ediff": 1e-6, "ediffg": -0.015, "ibrion": 2, "nsw": 60},
    "thermo_selection": {"energy_window_eV": 0.10, "max_variants_per_node": 2},
    "thermodynamics": {
        "temperature_K": 298.15,
        "pH": 0.0,
        "low_frequency_cutoff_cm1": 100.0,
        "imaginary_tolerance_cm1": 80.0,
        "water_equilibrium_pressure_bar": 0.035,
        "electronic_mode_corrections": {"per_H_eV": 0.30, "per_O_eV": 0.05},
    },
    "analysis": {"require_input_hashes": True, "max_eentro_eV": 0.02},
    "topology": {"shared_proton_max_OH_A": 1.6},
    "geometry": {"symmetry_reduction": True, "symmetry_tolerance_A": 0.005},
}

SCOPE_HELP = {
    "aem": "adsorbate evolution (*OH, *O, *OOH) on each terminal site and open metal",
    "aem+bifunctional": "AEM plus proton transfer to a neighbouring acceptor site",
    "core": "every core family of the reaction (the curated literature set)",
    "all": "every registered family of the reaction, including the expensive ones",
}


def _scope_presets(reaction, registry):
    core = registry.core_families(reaction)
    every = [
        f.name for f in sorted(registry.families.values(), key=lambda f: (f.order, f.name)) if f.reaction == reaction
    ]
    presets = {"core": core, "all": every}
    if reaction == "oer":
        presets = {"aem": ["aem"], "aem+bifunctional": ["aem", "bifunctional"], **presets}
    return presets


def available_presets():
    """Names of the packaged INCAR presets (data/presets/<name>/INCAR_loose, INCAR_final)."""
    base = resources.files("mechanet").joinpath("data/presets")
    return sorted(entry.name for entry in base.iterdir() if entry.joinpath("INCAR_loose").is_file())


def materials_project_defaults():
    """PAW dataset and Hubbard-U choices of the Materials Project input set (packaged table)."""
    text = resources.files("mechanet").joinpath("data/materials_project.json").read_text()
    return json.loads(text)


def kpoints_text(cell, vacuum_axis, spacing=0.25):
    """A Gamma-centred mesh with about ``spacing`` (1/A, 2*pi included) between points; 1 along the vacuum."""
    reciprocal = 2 * math.pi * np.linalg.inv(np.asarray(cell, dtype=float)).T
    mesh = [max(1, math.ceil(float(np.linalg.norm(reciprocal[i])) / spacing)) for i in range(3)]
    mesh[int(vacuum_axis)] = 1
    return (
        f"Gamma-centred mesh, {spacing} 1/A spacing (mechanet init; review for your system)\n0\nGamma\n"
        f"{mesh[0]} {mesh[1]} {mesh[2]}\n0 0 0\n"
    ), mesh


# The entries of the references file of the molecules MechaNet knows (references_template), in
# this order: water brings the water-formation route to mu(O2), Cl2 the Cl2/Cl- couple.
REFERENCE_ENTRIES = {
    "H2": (
        "H2:\n"
        "  energy_e0_eV: null         # E0 (energy sigma -> 0) of the relaxed molecule\n"
        "  free_energy_correction_eV: null   # ZPE + int Cp dT - TS at temperature_K and 1 bar\n"
        "  phase: gas\n\n"
    ),
    "H2O": (
        "H2O:\n"
        "  energy_e0_eV: null\n"
        "  free_energy_correction_eV: null\n"
        "  phase: liquid\n"
        "  # Pressure (bar) at which free_energy_correction_eV was evaluated for the vapour. The analysis\n"
        "  # moves it to thermodynamics.water_equilibrium_pressure_bar (0.035 bar, the CHE liquid-water\n"
        "  # convention); leave null only if the value already represents liquid water.\n"
        "  Gcorr_pressure_bar: null\n\n"
        "oxygen_reference:            # O2 through the water-formation free energy (CHE convention)\n"
        "  method: water_formation\n"
        "  delta_G_2H2O_to_O2_2H2_eV: 4.92\n"
        "  temperature_K: 298.15\n\n"
    ),
    "Cl2": (
        "Cl2:                         # CER: mu(Cl-) = 1/2 mu(Cl2) - e U0(Cl2/Cl-) + kT ln a(Cl-)\n"
        "  energy_e0_eV: null\n  free_energy_correction_eV: null\n  phase: gas\n\n"
        "chlorine_reference:          # U0(Cl2/Cl-) vs SHE; 1.358 V is the 298.15 K value (-1.25 mV/K)\n"
        "  U0_V: 1.358\n  temperature_K: 298.15\n\n"
    ),
}


def reference_molecules(reaction):
    """The molecules of the references file a Reaction needs: those it declares
    (``required_references``), then those its reservoir species name (``Species.references``)."""
    from .thermo import required_molecules

    named = sorted(required_molecules([dict.fromkeys(reaction.species, 1)]))
    return list(dict.fromkeys([*reaction.required_references, *named]))


def references_template(reaction, registry=None):
    """The references file of REACTION, a name the registry knows: one entry for each molecule it
    needs (:func:`reference_molecules`). A molecule of a plugin gets an empty entry to fill in."""
    from .plugins import default_registry
    from .reactions import SPECIES

    molecules = reference_molecules((registry if registry is not None else default_registry()).reaction(reaction))
    entries = [REFERENCE_ENTRIES[name] for name in REFERENCE_ENTRIES if name in molecules]
    for name in molecules:
        if name not in REFERENCE_ENTRIES:
            phase = SPECIES[name].phase if name in SPECIES else "gas"
            entries.append(
                "# E0 + G_corr of the molecule, with the settings of the slab (`mechanet references --molecules`\n"
                "# has no built-in geometry for it)\n"
                f"{name}:\n  energy_e0_eV: null\n  free_energy_correction_eV: null\n  phase: {phase}\n\n"
            )
    text = resources.files("mechanet").joinpath("data/references_template.yaml").read_text()
    return text.replace("{molecules}", "".join(entries))


# ---------------------------------------------------------------------------
# Loading and validation
# ---------------------------------------------------------------------------


def find_project(start=".", name=PROJECT_FILE):
    """project.yaml in ``start`` or its parents (None when there is none)."""
    here = Path(start).resolve()
    if here.is_file():
        return here
    for folder in (here, *here.parents):
        if (folder / name).is_file():
            return folder / name
    return None


def load_project(path=PROJECT_FILE):
    path = Path(path)
    if path.is_dir():
        path = path / PROJECT_FILE
    if not path.is_file():
        raise FileNotFoundError(f"No project file {path}; create one with `mechanet init SLAB_FILE`")
    data = read_yaml(path)
    registry, problem = _project_registry(data, path.resolve().parent)
    if problem:
        # The plugin's own scope blocks cannot be checked without it: report the load error.
        errors = [problem] + [e for e in validate_project(data) if not e.startswith("unknown scope keys")]
    else:
        errors = validate_project(data, registry)
    if errors:
        raise ValueError(f"{path} is not a valid mechanet project:\n  - " + "\n  - ".join(errors))
    data = copy.deepcopy(data)
    data["_path"] = str(path.resolve())
    data["_dir"] = str(path.resolve().parent)
    return data


def _project_registry(data, folder):
    """(registry, problem): built-ins plus the project's plugin files, or the load error.

    The registry is None when the project lists no plugins (the built-ins apply) or when a
    plugin file is missing or fails to load (``problem`` then says why).
    """
    from .plugins import default_registry

    plugins = data.get("plugins") if isinstance(data, dict) else None
    if not isinstance(plugins, list) or not plugins or not all(isinstance(p, str) for p in plugins):
        return None, None
    paths = []
    for plugin in plugins:
        path = Path(plugin).expanduser()
        paths.append(str((path if path.is_absolute() else Path(folder) / path).resolve()))
    try:
        return default_registry(paths), None
    except (ValueError, FileNotFoundError, ImportError) as exc:
        return None, f"plugins: {exc}"


def validate_project(data, registry=None):
    """Problems of a project mapping (empty list when valid); file existence is checked too.

    ``registry`` supplies the scope blocks that mechanism families declare (``scope.coverage``,
    ``scope.enumerate``, blocks of plugin families); without it the built-in families are used.
    """
    if not isinstance(data, dict):
        return ["the file must contain a mapping"]
    errors = []
    if data.get("mechanet") != SCHEMA:
        errors.append(f"`mechanet: {SCHEMA}` (the schema version) must be the first line")
    unknown = sorted(set(data) - set(TOP_LEVEL), key=str)
    if unknown:
        errors.append(_unknown("top-level keys", unknown, TOP_LEVEL))
    if not isinstance(data.get("name"), str) or not data.get("name"):
        errors.append("`name` must be a non-empty string")
    if not isinstance(data.get("reaction"), str):
        errors.append("`reaction` must name a reaction (e.g. oer, cer)")
    slab = data.get("slab")
    if not isinstance(slab, dict) or not slab.get("file"):
        errors.append("`slab.file` (the slab structure) is required")
    else:
        bad = sorted(set(slab) - set(SLAB_KEYS), key=str)
        if bad:
            errors.append(_unknown("slab keys", bad, SLAB_KEYS))
        if slab.get("vacuum_axis") not in (0, 1, 2):
            errors.append("slab.vacuum_axis must be 0, 1 or 2")
        if slab.get("surface_sign") not in (1, -1):
            errors.append("slab.surface_sign must be 1 or -1")
        fixed = slab.get("fixed")
        if fixed is not None and not (
            isinstance(fixed, dict) and (fixed.get("source") == "file" or isinstance(fixed.get("fixed_ids"), list))
        ):
            errors.append("slab.fixed must be {source: file} or {fixed_ids: [...]}")
    sites = data.get("sites")
    if not isinstance(sites, list):
        errors.append("`sites` must be a list of {id, kind, native} entries")
    else:
        for k, site in enumerate(sites):
            if not isinstance(site, dict) or not {"id", "kind", "native"} <= set(site):
                errors.append(f"sites[{k}] needs id, kind and native")
    scope = data.get("scope")
    if not isinstance(scope, dict) or not isinstance(scope.get("families"), list) or not scope.get("families"):
        errors.append("`scope.families` must list at least one mechanism family")
    inputs = data.get("inputs")
    if not isinstance(inputs, dict) or any(not inputs.get(k) for k in INPUT_KEYS):
        errors.append(f"`inputs` must give {', '.join(INPUT_KEYS)}")
    for key in (
        "vasp",
        "frequency",
        "refine",
        "thermo_selection",
        "thermodynamics",
        "analysis",
        "topology",
        "geometry",
        "origins",
    ):
        if data.get(key) is not None and not isinstance(data[key], dict):
            errors.append(f"`{key}` must be a mapping")
    for section, known in SECTION_KEYS.items():
        if section == "scope":
            continue
        if isinstance(data.get(section), dict):
            bad = sorted(set(data[section]) - known, key=str)
            if bad:
                errors.append(_unknown(f"{section} keys", bad, known))
    if isinstance(scope, dict):
        errors += _scope_problems(scope, registry)
    errors += _value_problems(data)
    errors += _free_molecule_problems(data, registry)
    errors += _surface_problems(data)
    if data.get("plugins") is not None and not isinstance(data["plugins"], list):
        errors.append("`plugins` must be a list of plugin files")
    if data.get("cluster") is not None and not isinstance(data["cluster"], str):
        errors.append("`cluster` must be a profile name (`mechanet cluster list`) or a profile file")
    return errors


def _free_molecule_problems(data, registry=None):
    """Problems of ``topology.free_molecules``: the limits by which a molecule that has formed is told
    from a ligand, for the reservoir species of the project's reaction (``Reaction.free_molecules``)."""
    topology = data.get("topology") if isinstance(data.get("topology"), dict) else {}
    if topology.get("free_molecules") is None or not isinstance(data.get("reaction"), str):
        return []
    from .plugins import default_registry
    from .reactions import free_molecule_tests

    try:
        reaction = (registry or default_registry()).reaction(data["reaction"])
    except ValueError:
        return []  # an unknown reaction is reported when the campaign is built
    try:
        free_molecule_tests(reaction, topology["free_molecules"])
    except ValueError as exc:
        return [str(exc)]
    return []


SURFACE_NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]*$")


def _surface_problems(data):
    """Problems of the ``surfaces`` block: named patterns of the sites a campaign can be built on."""
    surfaces = data.get("surfaces")
    if surfaces is None:
        return []
    if not isinstance(surfaces, dict):
        return ["`surfaces` must map a name to the sites that differ from the slab, e.g. {oxidised: {m0038: O}}"]
    sites = {str(s.get("id")) for s in data.get("sites") or [] if isinstance(s, dict)}
    errors = []
    for name, pattern in surfaces.items():
        if not isinstance(name, str) or not SURFACE_NAME.match(name):
            errors.append(f"surfaces: the name {name!r} must be letters, digits, '.', '_' or '-' (it names a folder)")
            continue
        if not isinstance(pattern, dict) or not pattern:
            errors.append(f"surfaces.{name} must map site IDs to states, e.g. {{m0038: O, m0046: O}}")
            continue
        for key, value in pattern.items():
            if key == "coupling":
                if not (isinstance(value, list) and len(value) == 2 and all(str(x) in sites for x in value)):
                    errors.append(f"surfaces.{name}.coupling must list two sites of the project")
            elif str(key) not in sites:
                errors.append(_unknown(f"sites of surfaces.{name}", [key], sorted(sites)))
            elif not isinstance(value, str):
                errors.append(f"surfaces.{name}.{key} must be a state such as O, OH or empty")
    return errors


def _scope_problems(scope, registry=None):
    """Unknown keys of the scope section and of the family blocks it holds."""
    from .plugins import default_registry

    blocks = (registry or default_registry()).scope_blocks()
    known = set(SECTION_KEYS["scope"]) | set(blocks)
    errors = []
    bad = sorted(set(scope) - known, key=str)
    if bad:
        errors.append(_unknown("scope keys", bad, known))
    for key, family in sorted(blocks.items()):
        if key not in scope or scope[key] is None:
            continue
        block = scope[key]
        if not isinstance(block, dict):
            errors.append(f"scope.{key} configures the {family.name} family and must be a mapping")
            continue
        fields = set(family.scope_fields or ())
        if fields:
            wrong = sorted(set(block) - fields, key=str)
            if wrong:
                errors.append(_unknown(f"scope.{key} keys", wrong, fields))
    return errors


def _value_problems(data):
    """Values that would only fail later (at plan or submit) or be ignored silently."""
    from .clusters import _command_list, command_problems
    from .vasp import CENTRAL_MODES, FREQUENCY_METHODS, RESTART_MODES, STAGES, first_loop_steps, moment_factor

    errors = []
    vasp = data.get("vasp") if isinstance(data.get("vasp"), dict) else {}
    if vasp.get("restart") is not None and vasp["restart"] not in RESTART_MODES:
        errors.append(_unknown("vasp.restart values", [vasp["restart"]], RESTART_MODES))
    try:
        first_loop_steps(vasp.get("first_loop_nelm"))
    except ValueError as exc:
        errors.append(str(exc))
    try:
        factor = moment_factor(vasp.get("carried_moment_factor"))
    except ValueError as exc:
        errors.append(str(exc))
    else:
        if factor is not None and vasp.get("restart") != "carry":
            errors.append(
                "vasp.carried_moment_factor acts only with vasp.restart: carry (moments go from run to run only "
                "then): set `restart: carry`, or remove the factor"
            )
    geometry = data.get("geometry") if isinstance(data.get("geometry"), dict) else {}
    tolerance = geometry.get("symmetry_moment_tolerance_muB")
    if tolerance is not None and (
        isinstance(tolerance, bool) or not isinstance(tolerance, (int, float)) or tolerance < 0
    ):
        errors.append("geometry.symmetry_moment_tolerance_muB must be a difference in muB, 0 or more (or null)")
    within = geometry.get("merge_sites_within_A")
    if within is not None and (isinstance(within, bool) or not isinstance(within, (int, float)) or within < 0):
        errors.append("geometry.merge_sites_within_A must be a distance in A, 0 or more (or null)")
    if geometry.get("coupled_pair_bonded") is not None and not isinstance(geometry["coupled_pair_bonded"], bool):
        errors.append("geometry.coupled_pair_bonded must be true or false (or null)")
    topology = data.get("topology") if isinstance(data.get("topology"), dict) else {}
    for key in ("read_by_position", "follow_slab"):
        if topology.get(key) is not None and not isinstance(topology[key], bool):
            errors.append(f"topology.{key} must be true or false (or null)")
    overrides = vasp.get("stage_overrides")
    if overrides is not None:
        if not isinstance(overrides, dict):
            errors.append("vasp.stage_overrides must map stage names to INCAR tags, e.g. {01_loose: {NSW: 80}}")
        else:
            bad = sorted(set(map(str, overrides)) - set(STAGES))
            if bad:
                errors.append(_unknown("vasp.stage_overrides stages", bad, STAGES))
    for key in ("common_overrides", "potcar_variants", "magmom_by_element", "dft_u"):
        if vasp.get(key) is not None and not isinstance(vasp[key], dict):
            errors.append(f"vasp.{key} must be a mapping (or null)")
    command = vasp.get("command")
    if command is not None:
        if not isinstance(command, (str, list)) or (
            isinstance(command, list) and not all(isinstance(w, (str, int, float)) for w in command)
        ):
            problems = ["give a list of words, e.g. [srun, vasp_std], or a command line"]
        else:
            try:
                words = _command_list(command)
                problems = command_problems(words) if words else ["it is empty"]
            except ValueError as exc:
                problems = [str(exc)]
        errors += [f"vasp.command: {problem}" for problem in problems]
    frequency = data.get("frequency") if isinstance(data.get("frequency"), dict) else {}
    for key, allowed in (("central", CENTRAL_MODES), ("method", FREQUENCY_METHODS)):
        if key in frequency and frequency[key] not in allowed:
            errors.append(_unknown(f"frequency.{key} values", [frequency[key]], allowed))
    selection = data.get("thermo_selection") if isinstance(data.get("thermo_selection"), dict) else {}
    for key in ("energy_window_eV", "duplicate_energy_eV", "duplicate_max_shift_A"):
        value = selection.get(key)
        if value is not None and (isinstance(value, bool) or not isinstance(value, (int, float)) or value < 0):
            errors.append(f"thermo_selection.{key} must be a number >= 0, not {value!r}")
    analysis = data.get("analysis") if isinstance(data.get("analysis"), dict) else {}
    for key in ("moment_change_muB", "moment_site_radius_A"):
        value = analysis.get(key)
        if value is not None and (isinstance(value, bool) or not isinstance(value, (int, float)) or value <= 0):
            errors.append(f"analysis.{key} must be a positive number, not {value!r}")
    thermo = data.get("thermodynamics") if isinstance(data.get("thermodynamics"), dict) else {}
    scale = thermo.get("potential_scale")
    if scale is not None and str(scale).upper() not in ("RHE", "SHE"):
        errors.append(f"thermodynamics.potential_scale must be RHE or SHE, not {scale!r}")
    return errors


def _unknown(what, bad, known):
    """'unknown <what> [...]' with the closest known key for each typo."""
    import difflib

    hints = []
    for key in bad:
        close = difflib.get_close_matches(str(key), [str(k) for k in known], n=1, cutoff=0.6)
        if not close:
            close = [k for k in known if str(k).lower() == str(key).lower()]
        hints.append(f"{key!r} (did you mean {close[0]!r}?)" if close else repr(key))
    return f"unknown {what}: {', '.join(hints)}; known: {', '.join(sorted(map(str, known)))}"


def _path(project, value):
    path = Path(str(value)).expanduser()
    return path if path.is_absolute() else Path(project["_dir"]) / path


def _read_carried(project, registry):
    """What ``slab.carried`` names (the adsorbates the slab file carried), checked against the project.

    Their atoms are no longer in the slab file of the project, so a carried adsorbate whose
    site is gone cannot be dropped without a word: the campaign would be built on another surface.
    """
    from .fileio import read_json

    entry = project["slab"]["carried"]
    path = _path(project, entry)
    if not path.is_file():
        raise FileNotFoundError(
            f"slab.carried names {entry}, which does not exist. `mechanet init` writes it for a slab file that "
            "carries adsorbates; without it the campaign cannot put them back. Restore the file, or remove the "
            "entry to build on the slab without them."
        )
    try:
        carried = read_json(path)
    except ValueError as error:
        raise ValueError(f"{entry} (slab.carried) cannot be read as JSON: {error}") from None
    ok = isinstance(carried, dict) and isinstance(carried.get("name"), str)
    if not ok or not isinstance(carried.get("occupancy"), dict) or not isinstance(carried.get("positions"), dict):
        raise ValueError(
            f"{entry} (slab.carried) must hold `name`, `occupancy` {{site: state}} and `positions` "
            "{atom: [x, y, z]}, as `mechanet init` writes them"
        )
    sites = {str(site["id"]) for site in project["sites"]}
    gone = sorted(set(carried["occupancy"]) - sites)
    if gone:
        held = ", ".join(f"{carried['occupancy'][site]} on {site}" for site in gone)
        raise ValueError(
            f"{entry} (slab.carried) has {held}, and `sites` of project.yaml has no such site. The slab file of the "
            "project no longer holds the atoms of that adsorbate, so its site is needed to put them back. Restore "
            "the site; or delete it from `occupancy` in that file to study the slab without the adsorbate; or run "
            "`mechanet init` again and answer n to keep the adsorbate as a fixed part of the slab."
        )
    for state in carried["occupancy"].values():
        registry.adsorbate(str(state))
    return carried


def _merge(defaults, given):
    out = copy.deepcopy(defaults)
    for key, value in (given or {}).items():
        if isinstance(value, dict) and isinstance(out.get(key), dict):
            out[key] = _merge(out[key], value)
        else:
            out[key] = copy.deepcopy(value)
    return out


def resolve_config(project, registry=None, cluster=True):
    """The campaign configuration of a loaded project (absolute paths, defaults filled in)."""
    from .plugins import default_registry

    plugins = [str(_path(project, p).resolve()) for p in project.get("plugins") or []]
    registry = registry or default_registry(plugins)
    reaction = registry.reaction(project["reaction"])
    slab = project["slab"]
    files = {"seed": _path(project, slab["file"])}
    if slab.get("frequency_mask"):
        files["frequency_mask"] = _path(project, slab["frequency_mask"])
    files.update({k: _path(project, project["inputs"][k]) for k in INPUT_KEYS})
    missing = [f"{k}: {p}" for k, p in files.items() if not p.is_file()]
    if missing:
        raise FileNotFoundError("Project inputs not found: " + "; ".join(missing))
    unknown = sorted(set(project["scope"]["families"]) - set(registry.families))
    if unknown:
        raise ValueError(f"Unknown mechanism families {unknown}; `mechanet plugins` lists them")
    config = {
        "schema_version": 1,
        "project": project["name"],
        "reaction": reaction.name,
        "mechanet_version": __version__,
        "project_file": project.get("_path"),
        "inputs": {k: str(p.resolve()) for k, p in files.items()},
        "slab": {k: copy.deepcopy(v) for k, v in slab.items() if k not in ("file", "frequency_mask")},
        "sites": copy.deepcopy(project["sites"]),
        "scope": copy.deepcopy(project["scope"]),
        "plugins": plugins,
    }
    if slab.get("carried"):
        # The adsorbates the slab file carried (mechanet init took them out of the slab): the
        # campaign keeps what they were and where, so it does not depend on the project folder.
        config["slab"]["carried"] = _read_carried(project, registry)
    for section, defaults in DEFAULT_SECTIONS.items():
        config[section] = _merge(defaults, project.get(section))
    if config["vasp"].get("command") is not None:
        from .clusters import _command_list

        config["vasp"]["command"] = _command_list(config["vasp"]["command"])  # words as text: [srun, -n, "4"]
    thermo = config["thermodynamics"]
    thermo.setdefault("potential_scale", reaction.potential_scale)
    thermo.setdefault("potentials_V", list(reaction.default_potentials))
    if thermo.get("references"):
        thermo["references"] = str(_path(project, thermo["references"]).resolve())
    library = config["vasp"].get("potcar_dir")
    if library and not str(library).startswith("~") and not Path(str(library)).is_absolute():
        config["vasp"]["potcar_dir"] = str(_path(project, library).resolve())  # relative to project.yaml
    if cluster and project.get("cluster"):
        from .clusters import apply_profile, load_profile

        apply_profile(config, load_profile(cluster_reference(project)), keep_command=_project_command(project))
    return config


def cluster_reference(project):
    """The project's `cluster:` value: a profile name, or a profile file relative to the project."""
    value = str(project["cluster"])
    if "/" in value or value.endswith((".yaml", ".yml")):
        return str(_path(project, value))
    return value


def _project_command(project):
    return bool((project.get("vasp") or {}).get("command"))


COVERAGE_FOLDER = "coverage"
# Above this many distinct surfaces a coverage campaign is a warning: each is a relaxation or more.
MANY_SURFACES = 400


def _open_project(project_path):
    """(project, campaign config, registry) of a project file (found from here upwards when None)."""
    from .plugins import default_registry

    if project_path is None:
        project_path = find_project(".")
        if project_path is None:
            raise FileNotFoundError(
                f"No {PROJECT_FILE} in {Path.cwd()} or its parents; create one with `mechanet init SLAB_FILE`"
            )
    project = load_project(project_path)
    config = resolve_config(project, cluster=bool(project.get("cluster")))
    return project, config, default_registry(config["plugins"])


def known_surfaces(project_path=None):
    """What the campaigns of a project have started or computed, for a coverage build to leave
    out: ({node key: what is known}, sources), see :func:`mechanet.record.known_patterns`."""
    from .record import known_patterns

    project, config, registry = _open_project(project_path)
    return known_patterns(project["_dir"], config, base_dir=project["_dir"], registry=registry)


def coverage_count(project_path=None, on=None, source=None, known=None):
    """The surfaces the coverage scope of a project gives, counted without building them.

    ``surfaces`` is every combination of the states of ``scope.coverage`` (and the slab as
    given, or the surface ``on`` the campaign is built on), ``distinct`` those left once copies
    shifted by a lattice translation are merged; ``text`` says it in one line. See
    :func:`mechanet.families.coverage.count`. With ``known`` (:func:`known_surfaces`) also how
    many of the distinct ones other campaigns of the project have started or computed
    (``known``) and how many are new (``new``).
    """
    import tempfile

    from .builder import Builder
    from .families.coverage import count, patterns

    project, config, registry = _open_project(project_path)
    if on is not None:
        from .surfaces import pick

        surface = pick(project, config, registry, on, source, structure=False)
        # Counting needs the pattern only: no calculation is copied and no start is made.
        config["scope"]["surface"] = {k: surface[k] for k in ("name", "occupancy", "coupling")}
    elif config["slab"].get("carried"):
        # As `generate` does: a slab that carried adsorbates is probed around the slab as given.
        from .surfaces import given_surface

        surface = given_surface(config["slab"]["carried"])
        config["scope"]["surface"] = {k: surface[k] for k in ("name", "occupancy", "coupling")}
    with tempfile.TemporaryDirectory() as scratch:
        builder = Builder(config, Path(scratch) / "count", base_dir=project["_dir"], registry=registry)
        found = count(builder)
        kinds = {aid: site["kind"] for aid, site in builder.sites.items()}
        if known is not None:
            keys = {builder.canonical_key(builder.on_surface(occupancy)) for occupancy, _ in patterns(builder)}
            keys.add(builder.canonical_key(builder.on_surface({}), builder.base_coupling))
            found["known"] = sum(1 for key in keys if key in known)
            found["new"] = len(keys) - found["known"]
    found["text"] = _coverage_text(found, kinds)
    if config["scope"].get("surface"):
        found["text"] = found["text"].replace("coverage:", f"coverage around {config['scope']['surface']['name']}:", 1)
    if found.get("known"):
        found["text"] += (
            f"; {found['known']} already started or computed in other campaigns of the project, {found['new']} new"
        )
    return found


def _coverage_text(found, kinds):
    """'coverage: 256 surfaces on 8 sites, 136 distinct after symmetry (terminal: O, OH; ...)'."""
    by_kind = {}
    for aid, states in found["states"].items():
        by_kind.setdefault(kinds[aid], {})[aid] = sorted(states)
    listed = []
    for kind, sites in by_kind.items():
        if len({tuple(states) for states in sites.values()}) == 1:
            listed.append(f"{kind}: {', '.join(next(iter(sites.values())))}")
        else:
            listed += [f"{aid}: {', '.join(states)}" for aid, states in sites.items()]
    limit = found["max_changed_sites"]
    changed = "every combination" if limit >= found["sites"] else f"up to {limit} sites changed at once"
    return (
        f"coverage: {found['surfaces']} surfaces on {found['sites']} sites, {found['distinct']} distinct after "
        f"symmetry ({'; '.join(listed)}; {changed})"
    )


def generate(
    project_path=None,
    out=None,
    families=None,
    coverage=False,
    on=None,
    source=None,
    build_known=False,
    known=None,
    known_sources=None,
    spin=None,
    moments=None,
    metals=None,
    lower=False,
    count=False,
):
    """Build the campaign of a project (default ``<project>/campaign``); returns the build report.

    Without ``project_path`` the project.yaml of the current directory or a parent is used.
    ``coverage`` builds the coverage campaign instead: the surfaces of ``scope.coverage`` and
    nothing else, in ``<project>/coverage``, for the surface Pourbaix diagram that comes
    before the mechanism.

    ``on`` builds the campaign on a surface: a name of the ``surfaces`` block of project.yaml,
    or the ID of an intermediate of the campaign ``source`` (default: the coverage campaign).
    Every intermediate then keeps the surface where its family does not say otherwise, the
    calculations ``source`` has finished for these intermediates are copied, and new ones
    start from the relaxed surface. The campaign goes to ``<project>/on_NAME``
    (``coverage_on_NAME`` with ``coverage``): one campaign per surface.

    A coverage campaign asks the project first: a surface that a comparable campaign of the
    project has started or computed is not built again (:func:`mechanet.record.known_patterns`;
    ``known`` and ``known_sources`` when the caller has them already, from :func:`known_surfaces`).
    Any other campaign takes over what the comparable campaigns computed: an intermediate is
    started from a lower structure another start relaxed into, or its calculations are copied
    (:func:`mechanet.record.structures_by_key`). ``build_known`` does neither, as before.
    ``source="none"`` takes nothing over in a campaign for a mechanism; a coverage campaign still
    leaves the known surfaces out.

    ``spin`` builds a spin campaign instead (:mod:`mechanet.spin`, default ``<project>/spin``): the
    finished structures it names (``CAMPAIGN/STATE_ID``, or ``candidates``) are started again at
    their relaxed positions from other starting moments, one start per metal (``metals``, default
    the metals of the open-metal sites) and per moment of ``moments`` (``["Ru=3,1,0", ...]``);
    ``lower`` keeps the moments below the one the metal has. ``count`` returns what it would build.
    """
    from .builder import build

    project, config, registry = _open_project(project_path)
    if spin:
        return _generate_spin(project, config, registry, out, spin, moments, metals, lower, count)
    if moments or metals or lower:
        raise ValueError("--moments, --metals and --lower go with --spin")
    if coverage:
        if families is not None:
            raise ValueError("a coverage campaign builds the coverage family only: leave --families out")
        families = ["coverage"]
    default_folder = COVERAGE_FOLDER if coverage else "campaign"
    surface = None
    if on is not None:
        from .surfaces import pick

        surface = pick(project, config, registry, on, source)
        surface_notes = surface.pop("notes")
        config["scope"]["surface"] = surface
        default_folder = f"{COVERAGE_FOLDER}_on_{surface['name']}" if coverage else f"on_{surface['name']}"
    elif source is not None:
        raise ValueError("--from names the campaign a surface is taken from: give the surface with --on")
    elif config["slab"].get("carried"):
        # The slab file carried adsorbates: the campaign is built on the slab as it was given.
        from .surfaces import given_surface

        surface, surface_notes = given_surface(config["slab"]["carried"]), []
        config["scope"]["surface"] = surface
    out = Path(out) if out else Path(project["_dir"]) / default_folder
    sources, structures = known_sources, None
    if coverage and not build_known:
        if known is None:
            from .record import known_patterns

            known, sources = known_patterns(project["_dir"], config, base_dir=project["_dir"], registry=registry)
    else:
        known = None
    from .surfaces import NO_SOURCE

    if not coverage and not build_known and (source is None or str(source).lower() != NO_SOURCE):
        from .record import structures_by_key

        structures, sources = structures_by_key(project["_dir"], config, base_dir=project["_dir"], registry=registry)
    report = build(
        config, out, base_dir=project["_dir"], families=families, registry=registry, known=known, structures=structures
    )
    if sources is not None:
        section = "known_elsewhere" if coverage else "taken_over"
        report.setdefault(section, {"intermediates": 0} if coverage else {})["sources"] = sources
    shutil.copy2(project["_path"], out / "project.snapshot.yaml")
    report["warnings"] = []
    notes = _rules_that_are_off(project)
    if notes:
        report["notes"] = notes
    if surface is not None:
        report["warnings"] += surface_notes
    if coverage:
        report["coverage"] = coverage_count(project["_path"], on=on, source=source, known=known)
        if report["coverage"]["distinct"] > MANY_SURFACES:
            report["warnings"].append(
                f"{report['coverage']['distinct']} distinct surfaces, each one relaxation or more: fewer states, "
                "scope.coverage.max_changed_sites, or two passes (O and OH everywhere first, the other adsorbates "
                "around the surfaces that come out) keep the campaign affordable."
            )
    if not project.get("cluster"):
        report["warnings"].append(
            "No cluster profile in project.yaml: set `cluster:` and run "
            f"`mechanet cluster use NAME {_quote(out)}` before submitting."
        )
    elif _project_command(project):
        report["warnings"].append("vasp.command of project.yaml is used instead of the cluster profile's vasp_command.")
    stray = _stray_potentials(project, registry.reaction(project["reaction"]))
    if stray:
        report["warnings"].append(stray)
    symmetry = report.get("start_symmetry") or {}
    if symmetry.get("source") is None and config.get("geometry", {}).get("symmetry_reduction", True):
        report["warnings"].append(
            "spglib is not installed: starts that are rotations or mirror images of each other were not merged, "
            'so DFT may compute some twice (pip install "spglib>=2.5", then generate again).'
        )
    handover = _moments_only_handover(out, config)
    if handover:
        report["warnings"].append(handover)
    short = _short_first_loop(out, config)
    if short:
        report["warnings"].append(short)
    listed_moments = _listed_moments(out, config)
    if listed_moments:
        report["warnings"].append(listed_moments)
    listed = set(config["scope"].get("families") if families is None else families)
    # scope.coverage serves `generate --coverage`: no warning in the campaigns that follow it, on a
    # surface (--on) or next to the coverage campaign the block built.
    coverage_used = on is not None or (Path(project["_dir"]) / COVERAGE_FOLDER).is_dir()
    for key, family in sorted(registry.scope_blocks().items()):
        if key == "coverage" and coverage_used:
            continue
        if key in project["scope"] and family.name not in listed:
            report["warnings"].append(
                f"scope.{key} configures the {family.name} family, which this campaign does not build "
                f"(scope.families: {sorted(listed)}): the block has no effect"
                + (" here (`mechanet generate --coverage` builds its surfaces)" if key == "coverage" else "")
            )
    machine = platform.machine().lower()
    if machine and machine not in X86_MACHINES:
        # PENDING(tie-break): said on every build until the order of equal scores is settled.
        report["warnings"].append(
            f"This processor ({machine}) can keep another of two equally scored orientations than Intel and AMD "
            "processors do: a few starts may differ from a build of the same project on another machine "
            "(docs/pending.md, tie-break)."
        )
    report["campaign"] = str(out)
    return report


def _generate_spin(project, config, registry, out, refs, moments, metals, lower, count):
    """``generate --spin`` (:mod:`mechanet.spin`): the build report, or with ``count`` what it would build."""
    from .builder import Builder, build
    from .spin import SPIN_FOLDER, parse_metals, parse_moments, site_metals, structure_atoms, targets
    from .spin import count as count_starts

    sizes = parse_moments(moments)
    if not sizes:
        raise ValueError(
            "--spin needs the starting moments to try: --moments ELEMENT=MOMENT,... (for example Ru=3,1,0)"
        )
    chosen = parse_metals(metals) or site_metals(config)
    if not chosen:
        raise ValueError("the project has no open-metal site: name the atoms whose moment to vary with --metals")
    found, notes, sources = targets(project["_dir"], config, refs, base_dir=project["_dir"], registry=registry)
    elements = set()
    for target in found:
        names, symbols = structure_atoms(target)
        symbol = dict(zip(names, symbols))
        elements |= {symbol[m] for m in chosen if m in symbol}
    stray = sorted(set(sizes) - elements)
    if stray:
        raise ValueError(
            f"--moments names {', '.join(stray)}, which none of the metals varied is "
            f"({', '.join(chosen)}: {', '.join(sorted(elements)) or 'none of them is in these structures'})"
        )
    factor = (config.get("vasp") or {}).get("carried_moment_factor")
    spec = {
        "targets": found,
        "moments": sizes,
        "metals": chosen,
        "lower": bool(lower),
        # a start this close to the moment an atom has is the state it is in (the spin check's limit)
        "same_within_muB": float((config.get("analysis") or {}).get("moment_change_muB", 0.5)),
        "carried_moment_factor": 1.0 if factor is None else factor,
    }
    if count:
        return {"spin": count_starts(spec, registry), "built": False, "warnings": notes}
    out = Path(out) if out else Path(project["_dir"]) / SPIN_FOLDER
    config = copy.deepcopy(config)
    config["spin"] = spec
    # the slab as given is computed where the structures come from: it gets no start here, as in a round
    reference = {
        Builder._node_key({}, None): {
            "how": "observed",
            "note": "a spin campaign starts no reference: the slab as given is computed in the other campaigns",
        }
    }
    report = build(config, out, base_dir=project["_dir"], families=[], registry=registry, known=reference)
    report.setdefault("spin", {})["sources"] = sources
    shutil.copy2(project["_path"], out / "project.snapshot.yaml")
    report["warnings"] = list(notes)
    if not project.get("cluster"):
        report["warnings"].append(
            "No cluster profile in project.yaml: set `cluster:` and run "
            f"`mechanet cluster use NAME {_quote(out)}` before submitting."
        )
    elif _project_command(project):
        report["warnings"].append("vasp.command of project.yaml is used instead of the cluster profile's vasp_command.")
    for check in (_moments_only_handover, _short_first_loop):
        said = check(out, config)
        if said:
            report["warnings"].append(said)
    report["campaign"] = str(out)
    return report


def _rules_that_are_off(project):
    """What `generate` says about the rules that are off because project.yaml does not set them:
    a project file written before a rule existed, or by hand, builds what it always built, and
    until now nothing said so. One sentence per rule; empty when every such setting is there."""
    from .builder import SEARCH_KEYS_OFF_NOTES, SEARCH_KEYS_OFF_WHEN_ABSENT

    search = (project.get("geometry") or {}).get("orientation_search") or {}
    absent = [key for key in SEARCH_KEYS_OFF_WHEN_ABSENT if key not in search and key in SEARCH_KEYS_OFF_NOTES]
    if search.get("hbond_free_min_A") is None:
        # the further starts towards other neighbours are chosen among starts told apart by kind:
        # with that rule absent or switched off there is nothing to add them to
        absent = [key for key in absent if key != "hbond_acceptor_variants"]
    notes = [f"geometry.orientation_search.{key} is not set: {SEARCH_KEYS_OFF_NOTES[key]}" for key in absent]
    vasp = project.get("vasp") or {}
    if "restart" not in vasp:
        notes.append(
            "vasp.restart is not set: every run of 01_loose and 02_final starts its electrons from scratch, also "
            "02_final after 01_loose and the continuation of a stopped job (with `restart: carry` a run starts "
            "from the state of the run before it)"
        )
    elif vasp.get("restart") == "carry" and "carried_moment_factor" not in vasp:
        notes.append(
            "vasp.carried_moment_factor is not set: moments that are carried without a charge density start the "
            "next run as they were printed, which adds up to less than the moment of the cell (with it: multiplied "
            "by that factor)"
        )
    if "first_loop_nelm" not in vasp:
        notes.append(
            "vasp.first_loop_nelm is not set: a relaxation moves its atoms also when its first electronic loop "
            "stopped at NELM without converging, as VASP does (with it: a run that starts without a charge density "
            "runs that loop alone first, with up to that many steps, and no atom is moved unless it converged)"
        )
    if vasp.get("magmom_by_id") and "symmetry_moment_tolerance_muB" not in (project.get("geometry") or {}):
        notes.append(
            "geometry.symmetry_moment_tolerance_muB is not set: starting moments given atom by atom count as the "
            "same only when they are identical, and an atom that vasp.magmom_by_id names never counts as the image "
            "of one it does not name (with it: moments no further apart than that are the same)"
        )
    if notes:
        notes.append("`mechanet init` writes these settings into new projects (docs: the project file)")
    return notes


def _moments_only_handover(campaign, config):
    """The warning that, with vasp.restart = carry, 02_final will get the magnetic moments of
    01_loose and not its charge density (None when it gets the density, or with fresh restarts).

    Said when the campaign is built, before any job runs: the runner decides the same way from the
    same tags and only records the reason afterwards (``no_density_because`` in input_hashes.json)."""
    # A project as `mechanet init` writes it carries the override that hands the density on
    # (:func:`_density_override`); the warning is for a project file without it.
    from .vasp import (
        STAGE_FINAL,
        STAGE_LOOSE,
        carried_moment_factor,
        configured_incar,
        density_handover,
        factor_text,
        restart_mode,
    )

    if restart_mode(config) != "carry":
        return None
    try:
        final = configured_incar(campaign, STAGE_FINAL, config)
        found = density_handover(configured_incar(campaign, STAGE_LOOSE, config), final)
        spin = int(float(final.get("ISPIN", 1))) == 2  # as the runner reads it: only then are moments carried
    except (OSError, ValueError):
        return None  # no templates to read, or a tag `prepare` will refuse: it reports that
    if found is None:
        return None
    override = found["stage_override"]
    if override:
        remedy = (
            "In project.yaml, vasp.stage_overrides: {01_loose: {"
            + ", ".join(f"{tag}: {value}" for tag, value in override.items())
            + "}} hands the density on"
        )
    else:
        # a tag only the loose template sets: no override of 01_loose removes it
        remedy = "The same grid tags in both INCAR templates" + (
            " hand the density on"
            if found["writes_density"]
            else ", and LCHARG = .TRUE. in that of 01_loose (it is .FALSE. there), hand the density on"
        )
    if not spin:
        return (
            "vasp.restart = carry will not hand the charge density of 01_loose on to 02_final: "
            f"{found['reason']}. Without spin (ISPIN = 2 is not set for 02_final) there are no magnetic moments to "
            f"carry either, so 02_final starts its electrons from scratch. {remedy}; the loose stage then costs more "
            "per step."
        )
    factor = carried_moment_factor(config)
    times = "" if factor is None else f", multiplied by {factor_text(factor)} (vasp.carried_moment_factor),"
    return (
        "vasp.restart = carry will hand the magnetic moments of 01_loose on to 02_final, but not its charge "
        f"density: {found['reason']}. 02_final then starts its electrons anew with those moments{times} as the "
        "first guess, and can end in another magnetic state than 01_loose reached (`mechanet collect` counts the "
        f"restarts where it did). {remedy}; the loose stage then costs more per step."
    )


def _listed_moments(campaign, config):
    """The warning that the INCAR templates give MAGMOM as a list while project.yaml sets no
    moments (a project an older `init` wrote from own templates): the list fits only the
    structures with as many atoms, the bare slab, and `prepare` refuses every other one. None
    when vasp.magmom_by_element or vasp.magmom_by_id is set, or no template sets MAGMOM."""
    from .vasp import expand_values, read_incar

    vasp = config.get("vasp") or {}
    if vasp.get("magmom_by_element") is not None or vasp.get("magmom_by_id"):
        return None
    for name in ("INCAR_loose", "INCAR_final"):
        try:
            values = expand_values(read_incar(Path(campaign) / "inputs" / name).get("MAGMOM") or "")
        except (OSError, ValueError):
            continue
        if values:
            return (
                f"{name} gives MAGMOM as a list of {len(values)} values, which fits only the structures with "
                f"{len(values)} atoms: `prepare` refuses every other one. Set vasp.magmom_by_element in project.yaml "
                "(`mechanet init` reads it from such a list) and generate the campaign again."
            )
    return None


def _short_first_loop(campaign, config):
    """The warning that vasp.first_loop_nelm gives the first electronic loop, when it runs alone,
    fewer steps than NELM gives every loop of the relaxation it precedes (None when it does not, or
    when the rule is off). The loop that starts from scratch is the one that needs most steps: a
    limit below the NELM of the stage stops loops that the relaxation would have let finish."""
    from .vasp import CARRY_STAGES, configured_incar, first_loop_nelm

    try:
        limit = first_loop_nelm(config)
        if limit is None:
            return None
        larger = {}
        for stage in CARRY_STAGES:
            nelm = int(float(configured_incar(campaign, stage, config).get("NELM", 60)))  # 60: VASP's default
            if nelm > limit:
                larger[stage] = nelm
    except (OSError, ValueError):
        return None  # no templates to read, or a value `prepare` will refuse: it reports that
    if not larger:
        return None
    shown = ", ".join(f"{nelm} in {stage}" for stage, nelm in larger.items())
    return (
        f"vasp.first_loop_nelm = {limit} gives the first electronic loop, which runs alone, fewer steps than NELM "
        f"gives every loop of the relaxation after it ({shown}). The loop that starts from scratch is the one "
        "that needs most steps: set vasp.first_loop_nelm to that NELM or more."
    )


# Processors whose floating-point rounding the frozen builds were made with (see docs/pending.md).
X86_MACHINES = ("x86_64", "amd64", "x86-64", "x64", "i386", "i686")


def _stray_potentials(project, reaction):
    """A warning when every analysis potential is far on the wrong side of the reaction (None otherwise).

    Potentials left over from another reaction (OER values after switching a project to HER,
    say) analyse a window where nothing of interest happens.
    """
    from .thermo import Conditions

    thermo = {**DEFAULT_SECTIONS.get("thermodynamics", {}), **(project.get("thermodynamics") or {})}
    potentials = thermo.get("potentials_V")
    defaults = [float(u) for u in reaction.default_potentials or ()]
    if not potentials or not defaults:
        return None
    try:
        values = [float(u) for u in potentials]
        scale = str(thermo.get("potential_scale") or reaction.potential_scale).upper()
        conditions = Conditions(float(thermo.get("temperature_K") or 298.15), float(thermo.get("pH") or 0.0))
        # the project's potentials on the scale of the reaction's defaults (RHE and SHE differ by 0.059 pH)
        on_reaction_scale = [conditions.from_she(conditions.to_she(u, scale), reaction.potential_scale) for u in values]
    except (TypeError, ValueError):
        return None
    # Beyond 1 V on the side where the reaction does not run: below the defaults of an anodic
    # reaction, above those of a cathodic one.
    if reaction.electrons > 0:
        stray = all(u < min(defaults) - 1.0 for u in on_reaction_scale)
    else:
        stray = all(u > max(defaults) + 1.0 for u in on_reaction_scale)
    if stray:
        rounded = [round(u, 3) for u in on_reaction_scale]
        converted = (
            ""
            if scale == reaction.potential_scale.upper()
            else f" ({rounded} V vs {reaction.potential_scale} at pH {conditions.pH:g})"
        )
        return (
            f"thermodynamics.potentials_V {values} V vs {scale}{converted} are all more than 1 V on the side where "
            f"{reaction.name} does not run (its defaults: {defaults} V vs {reaction.potential_scale}); left over "
            f"from another reaction? Set them for {reaction.name}, unless this window is deliberate."
        )
    return None


# ---------------------------------------------------------------------------
# mechanet init
# ---------------------------------------------------------------------------


class Asker:
    """Questions on a terminal; defaults when not interactive (records what was decided how)."""

    def __init__(self, interactive, input_func=input, output=print):
        self.interactive = interactive
        self.input = input_func
        self.output = output
        self.origins = {}

    def yes_no(self, key, question, default=True):
        if not self.interactive:
            self.origins[key] = "auto"
            return default
        suffix = "[Y/n]" if default else "[y/N]"
        while True:
            answer = self.input(f"  [ask] {question} {suffix} ").strip().lower()
            if not answer:
                self.origins[key] = "confirmed"
                return default
            if answer in ("y", "yes", "n", "no"):
                value = answer.startswith("y")
                self.origins[key] = "confirmed" if value == default else "overridden"
                return value
            self.output("        please answer y or n")

    def choose(self, key, question, options, default):
        """One of ``options`` (list of (value, label)); returns the value."""
        if not self.interactive:
            self.origins[key] = "auto"
            return default
        self.output(f"  [ask] {question}")
        for k, (value, label) in enumerate(options, start=1):
            mark = "*" if value == default else " "
            self.output(f"     {mark}{k}) {value}: {label}" if label else f"     {mark}{k}) {value}")
        while True:
            answer = self.input(f"        choice [{[v for v, _ in options].index(default) + 1}]: ").strip()
            if not answer:
                self.origins[key] = "confirmed"
                return default
            if answer.isdigit() and 1 <= int(answer) <= len(options):
                value = options[int(answer) - 1][0]
                self.origins[key] = "confirmed" if value == default else "overridden"
                return value
            if answer in [v for v, _ in options]:
                self.origins[key] = "confirmed" if answer == default else "overridden"
                return answer
            self.output("        please enter a number from the list")

    def text(self, key, question, default=""):
        if not self.interactive:
            self.origins[key] = "auto"
            return default
        answer = self.input(f"  [ask] {question} [{default}] ").strip()
        self.origins[key] = "confirmed" if not answer or answer == default else "overridden"
        return answer or default


def _assignments(text, option):
    """'Fe=5.3, Ni=6.2' -> [('Fe', '5.3'), ('Ni', '6.2')]."""
    pairs = []
    for part in str(text).replace(";", ",").split(","):
        part = part.strip()
        if not part:
            continue
        if "=" not in part:
            raise ValueError(f"{option}: {part!r} is not ELEMENT=VALUE (e.g. {option} Fe=5.3,Ni=6.2)")
        element, value = (x.strip() for x in part.split("=", 1))
        if not re.fullmatch(r"[A-Z][a-z]?", element) or not value:
            raise ValueError(f"{option}: {part!r} is not ELEMENT=VALUE (e.g. {option} Fe=5.3,Ni=6.2)")
        pairs.append((element, value))
    if not pairs:
        raise ValueError(f"{option}: no ELEMENT=VALUE given")
    elements_given = [e for e, _ in pairs]
    if len(set(elements_given)) != len(elements_given):
        raise ValueError(f"{option}: an element is given twice")
    return pairs


def parse_dft_u(text, present=None):
    """Hubbard U from the command line: 'Fe=5.3,Ni=6.2' (U in eV on d, or f for lanthanides and
    actinides), 'Fe=5.3:2' (U and L) or 'Fe=5.3:2:0.5' (U, L and J); 'none' for no +U.
    Returns the vasp.dft_u mapping ({} for none)."""
    from .vasp import F_ELEMENTS

    if str(text).strip().lower() in ("none", "no", "off", "0", ""):
        return {}
    table = {}
    for element, value in _assignments(text, "--dft-u"):
        if present is not None and element not in present:
            raise ValueError(f"--dft-u: {element} is not in the slab ({', '.join(present)})")
        fields = value.split(":")
        try:
            u = float(fields[0])
            ell = int(fields[1]) if len(fields) > 1 else (3 if element in F_ELEMENTS else 2)
            j = float(fields[2]) if len(fields) > 2 else 0.0
        except ValueError as exc:
            raise ValueError(f"--dft-u: {element}={value} is not U, U:L or U:L:J") from exc
        if len(fields) > 3 or ell not in (0, 1, 2, 3) or u < 0:
            raise ValueError(f"--dft-u: {element}={value} is not U >= 0, L in 0-3 (U, U:L or U:L:J)")
        table[element] = {"L": ell, "U": u, "J": j}
    return table


def parse_potcar_variants(text, allowed=None):
    """PAW datasets from the command line: 'Fe=Fe_pv,Ni=Ni_pv' -> {'Fe': 'Fe_pv', 'Ni': 'Ni_pv'}."""
    table = {}
    for element, value in _assignments(text, "--potcar-variants"):
        if allowed is not None and element not in allowed:
            raise ValueError(f"--potcar-variants: {element} is not used here ({', '.join(allowed)})")
        if not re.fullmatch(r"[A-Z][a-z]?(_[A-Za-z0-9.]+)*", value) or not value.startswith(element):
            raise ValueError(
                f"--potcar-variants: {element}={value} is not a PAW dataset name of {element} (e.g. {element}_pv)"
            )
        table[element] = value
    return table


def init_project(
    slab,
    directory=None,
    *,
    name=None,
    reaction=None,
    scope=None,
    cluster=None,
    job_script=None,
    incar_loose=None,
    incar_final=None,
    kpoints=None,
    preset="pbe-d3",
    frequency_mask=None,
    plugins=None,
    interactive=None,
    force=False,
    input_func=input,
    output=print,
    dft_u=None,
    potcar_dir=None,
    potcar_variants=None,
):
    """Inspect a slab and write a project directory; returns a summary of what was written and decided.

    ``plugins`` are local plugin files: they are loaded before the reaction and scope are
    chosen (so ``reaction`` may name a plugin reaction) and copied into ``<project>/plugins``.
    ``dft_u`` ('Fe=5.3,Ni=6.2' or 'none'), ``potcar_dir`` (the licensed PAW library) and
    ``potcar_variants`` ('Fe=Fe_pv,...') are written into project.yaml as given, instead of
    the Materials Project proposals.
    """
    from .clusters import clusters_dir, import_job_script, list_profiles, load_profile
    from .inspector import inspect_slab, summary
    from .plugins import default_registry
    from .sitemap import write_site_map
    from .structure import grouped_copy, read_structure, species_grouped, write_poscar

    slab = Path(slab)
    if not slab.is_file():
        raise FileNotFoundError(f"Slab file not found: {slab}")
    # Everything that can be checked before the questions is checked here, so that a typo
    # does not cost the whole interview (and nothing is written before it passes).
    if bool(incar_loose) != bool(incar_final):
        raise ValueError(
            "Give both --incar-loose and --incar-final (the same file twice is fine), or neither to use a preset"
        )
    for option, path in (
        ("--incar-loose", incar_loose),
        ("--incar-final", incar_final),
        ("--kpoints", kpoints),
        ("--frequency-mask", frequency_mask),
        ("--job-script", job_script),
        *(("--plugin", plugin) for plugin in plugins or ()),
    ):
        if path and not Path(path).is_file():
            raise FileNotFoundError(f"{option}: {path} not found")
    plugins = [Path(p) for p in plugins or ()]
    names = [p.name for p in plugins]
    if len({n.lower() for n in names}) != len(names):  # case-insensitive, as on macOS and Windows
        raise ValueError(f"--plugin: two plugin files share a name ({', '.join(names)}); rename one")
    if not incar_loose and preset not in available_presets():
        raise ValueError(f"Unknown DFT preset {preset!r}; available: {', '.join(available_presets())}")
    registry = default_registry([str(p.resolve()) for p in plugins]) if plugins else default_registry()
    if reaction is not None and reaction not in registry.reactions:
        hint = "" if plugins else " (a reaction from a plugin file needs --plugin FILE)"
        raise ValueError(f"Unknown reaction {reaction!r}; available: {sorted(registry.reactions)}{hint}")
    if cluster and not job_script:
        load_profile(cluster)  # an unknown or invalid profile fails now, with the known names
    if dft_u is not None and not isinstance(dft_u, dict):
        parse_dft_u(dft_u)  # the syntax now; the elements once the slab is read
    if potcar_variants is not None and not isinstance(potcar_variants, dict):
        parse_potcar_variants(potcar_variants)
    name = name or slab.stem.replace(" ", "_")
    if directory:
        root = Path(directory)
    else:
        root = Path(name)
        if root.exists() and not root.is_dir():  # `mechanet init POSCAR`: the slab file has the default name
            root = Path(f"{name}_project")
    if root.exists() and not root.is_dir():
        raise FileExistsError(f"{root} is a file; give the project directory: `mechanet init {slab} DIRECTORY`")
    if (root / PROJECT_FILE).exists() and not force:
        raise FileExistsError(f"{root / PROJECT_FILE} exists; edit it, or pass --force to start over")
    if interactive is None:
        interactive = sys.stdin.isatty()
        if not interactive:
            output(
                "  [note] standard input is not a terminal, so every proposal is accepted (as with --yes); "
                "run `mechanet init` in a terminal to answer the questions"
            )
    ask = Asker(interactive, input_func, output)
    profile_name = None
    if job_script:
        from .clusters import profile_from_job_script

        profile_from_job_script(job_script)  # a script that cannot become a profile fails before the questions
        profile_name = _profile_name_for(job_script, cluster, ask, output, check_only=True)
    structure = read_structure(slab)
    # A POSCAR holds each element in one block; a file that lists an element twice (as some
    # builders write) is regrouped here, so that atom IDs, sites and every structure written
    # later follow one order: the project's copy of the slab.
    regrouped = not species_grouped(structure.symbols)
    slab_source, mask_source = slab, frequency_mask
    if regrouped:
        original_symbols = list(structure.symbols)
        structure, _ = grouped_copy(structure)
        slab_source = structure
        if frequency_mask:
            mask = read_structure(frequency_mask)
            if mask.symbols != original_symbols:
                raise ValueError("The --frequency-mask file must have the same atoms in the same order as the slab")
            mask_source = grouped_copy(mask)[0]
        output(
            f"  [note] {slab.name} lists an element in more than one block; the project's copy groups the "
            "atoms by element (a POSCAR needs one block per element), and atom IDs follow the new order"
        )
    report = inspect_slab(slab_source, mask_path=mask_source, registry=registry)
    if regrouped:
        report["file"] = str(slab)
    output(summary(report))
    proposal = report["proposal"]
    origins = {"slab.vacuum_axis": "auto", "slab.surface_sign": "auto"}
    if report["active_side"]["confidence"].startswith("low"):
        axis = report["vacuum"]["axis"]
        keep = ask.yes_no("slab.surface_sign", f"No constraints in the file. Is the active side +{axis}?", True)
        proposal["surface_sign"] = 1 if keep else -1
        if not keep:  # re-inspect from the other side so sites and the fixed region follow
            report = inspect_slab(slab_source, mask_path=mask_source, surface_sign=-1, registry=registry)
            if regrouped:
                report["file"] = str(slab)
            proposal = report["proposal"]
    # Adsorbates the slab already carries become states of sites: their atoms leave the slab
    # the campaign is referenced to, and the slab as given becomes the surface it is built on.
    given = None
    if report["carried_adsorbates"]:
        from . import carried as carried_groups

        listed = ", ".join(f"{g['state']} on {' and '.join(g['metals'])}" for g in report["carried_adsorbates"])
        if ask.yes_no(
            "slab.carried",
            f"The slab carries {listed}. Read them as states of sites, so that the campaign is built on the slab "
            "as given and they can react?",
            True,
        ):
            groups = carried_groups.from_report(structure, report["carried_adsorbates"])
            bare, index_map = carried_groups.strip(structure, groups)
            if frequency_mask:
                mask = mask_source if not isinstance(mask_source, (str, Path)) else read_structure(mask_source)
                mask_source = carried_groups.strip(mask, groups)[0]
            given = carried_groups.as_given(structure, groups, index_map, bare)
            structure = slab_source = bare
            report = inspect_slab(
                bare,
                mask_path=mask_source,
                vacuum_axis=proposal["vacuum_axis"],
                surface_sign=proposal["surface_sign"],
                registry=registry,
            )
            report["file"] = str(slab)
            proposal = report["proposal"]
            proposed = {s["id"]: s for s in proposal["sites"]}
            for entry in given["sites"]:
                if entry["id"] in proposed:
                    if "direction" in entry:  # where the file has the adsorbate, not a guess
                        proposed[entry["id"]]["direction"] = entry["direction"]
                    continue
                proposal["sites"].append(entry)
                if entry["kind"] != "open_metal":
                    proposal["frequency_atoms"] = sorted({*proposal["frequency_atoms"], entry["id"]})
            output(
                f"  the slab without them ({len(bare)} atoms) is the reference of the campaign; on it the slab as "
                "given is the surface "
                + ", ".join(f"{site}: {state}" for site, state in sorted(given["occupancy"].items()))
            )
            for s in proposal["sites"]:
                extra = f" on {s['metal']}" if s.get("metal") else ""
                output(f"    {s['id']:>8s}  {s['kind']:<10s} native {s['native']}{extra}")
        else:
            output("        kept as part of the framework: these atoms stay where they are and do not react")
    if report["fixed_region"]["source"] == "proposal":
        fr = report["fixed_region"]
        if ask.yes_no(
            "slab.fixed",
            f"Fix the bottom {fr['fix_bottom_layers']} of {fr['n_layers']} layers "
            f"({len(fr['fixed_ids'])} atoms) during relaxations?",
            True,
        ):
            fixed = {"fixed_ids": fr["fixed_ids"]}
        else:
            fixed = {"fixed_ids": []}
            output("        nothing fixed; edit slab.fixed.fixed_ids in project.yaml to choose atoms")
    else:
        fixed = {"source": "file"}
        origins["slab.fixed"] = "file"
    spectators = []
    if report["unbound_molecules"]:
        molecules = report["unbound_molecules"]
        if ask.yes_no(
            "slab.spectator_molecules",
            f"Treat the {len(molecules)} unbound molecule(s) "
            f"({', '.join(m['formula'] for m in molecules)}) as spectators?",
            True,
        ):
            spectators = [m["atoms"] for m in molecules]
        else:
            output(
                "        mechanet has no family for reactive solvent molecules yet; they stay in the slab "
                "unchanged. Remove them from the slab file if they should not be there."
            )
            spectators = [m["atoms"] for m in molecules]
    sites = proposal["sites"]
    if not sites:
        output("  [warn] no reactive site was found; add sites to project.yaml by hand")
    elif not ask.yes_no("sites", f"Use the {len(sites)} proposed reactive site(s)?", True):
        known_ids = [s["id"] for s in sites]
        while True:
            keep = ask.text("sites.keep", "Site IDs to keep (comma-separated)", ",".join(known_ids))
            wanted = {x.strip() for x in keep.split(",") if x.strip()}
            unknown = sorted(wanted - set(known_ids))
            if not unknown:
                break
            output(f"        unknown site IDs {unknown}; the proposed sites are {', '.join(known_ids)}")
        if given:
            # The atoms of a carried adsorbate are no longer in the slab: only its site can put
            # them back, so the site stays (dropping it would silently change the surface).
            for site in sorted(set(given["occupancy"]) - wanted):
                wanted.add(site)
                output(
                    f"  [note] {site} stays a site: it holds the {given['occupancy'][site]} the slab carried, whose "
                    "atoms are no longer in the slab. To keep that group as a fixed part of the slab instead, run "
                    "init again and answer n to the question about the adsorbates the slab carries."
                )
        sites = [s for s in sites if s["id"] in wanted]
        if not sites:
            output("  [warn] no site kept; add sites to project.yaml by hand")
    reactions = sorted(registry.reactions)
    reaction = reaction or ask.choose(
        "reaction", "Reaction", [(r, registry.reaction(r).title) for r in reactions], "oer"
    )
    if given:
        # A reaction can only place a surface whose elements its formation species supply (the
        # OER has water and protons, no chloride): said now, not at the Pourbaix diagram.
        for site, state in sorted(given["occupancy"].items()):
            composition = dict(registry.adsorbate(state).composition)
            if not site.startswith("m"):
                composition["O"] = composition.get("O", 0) - 1  # the oxygen of the site stays in the slab
            try:
                registry.reaction(reaction).formation_vector({k: v for k, v in composition.items() if v})
            except ValueError:
                output(
                    f"  [warn] the reaction {reaction} has no reservoir for the {state} the slab carries on {site}: "
                    "mechanisms next to it can be studied, but `mechanet pourbaix` cannot place surfaces that hold "
                    "it. A reaction with that reservoir (cer for chlorine, or a plugin) can."
                )
    presets = _scope_presets(reaction, registry)
    if scope is None:
        options = [(k, SCOPE_HELP.get(k, "") + f" [{', '.join(v)}]") for k, v in presets.items()]
        scope = ask.choose("scope.families", "Mechanism scope", options, "core")
    if scope in presets:
        families = presets[scope]
    else:
        families = [f.strip() for f in str(scope).split(",") if f.strip()]
        unknown = sorted(set(families) - set(registry.families))
        if unknown:
            raise ValueError(f"Unknown mechanism families {unknown}; `mechanet plugins` lists them")
    # The mechanisms this choice does not build are named: a scope is easy to take for the whole reaction.
    left_out = [family for family in presets.get("all", []) if family not in families]
    if left_out:
        output(
            f"  [note] this scope leaves out {len(left_out)} of the {len(presets['all'])} mechanism families of "
            f"{reaction}:"
        )
        for family in left_out:
            output(f"           {family}: {registry.families[family].description}")
        output(
            "         their intermediates and cycles are not built. scope.families in project.yaml adds a family; "
            "the scope `all` builds every one"
        )
    frequency_atoms = proposal["frequency_atoms"]
    if frequency_mask:
        origins["slab.frequency_mask"] = "given"
    elif frequency_atoms and not ask.yes_no(
        "slab.frequency_atoms",
        f"Partial-Hessian region: the {len(frequency_atoms)} reactive ligand atoms and "
        "their H (every added atom is active too)?",
        True,
    ):
        output("        edit slab.frequency_atoms in project.yaml (atom IDs a0001...)")

    # Spin, +U and PAW proposals.
    present = list(dict.fromkeys(structure.symbols))
    roles = report["roles"]
    mp = materials_project_defaults()
    anion = next((a for a in ("F", "O") if a in present), None)
    u_table = {el: mp["dft_u"][anion][el] for el in present if anion and el in mp["dft_u"][anion]}
    own_templates = bool(incar_loose and incar_final)
    given_u = None
    if dft_u is not None:
        given_u = dict(dft_u) if isinstance(dft_u, dict) else parse_dft_u(dft_u, present)
    dft_u = None
    if own_templates:
        # The user's protocol is kept as written: its LDAU and MAGMOM tags are used unchanged.
        u_table = {}
        origins["vasp.dft_u"] = origins["vasp.magmom_by_element"] = "INCAR templates"
    if given_u is not None:
        dft_u = given_u or None
        origins["vasp.dft_u"] = "given (--dft-u)" if given_u else "given: none (--dft-u none)"
    elif u_table and ask.yes_no(
        "vasp.dft_u",
        "Use the Materials Project Hubbard U values for "
        + ", ".join(f"{el} (U = {v['U']} eV)" for el, v in u_table.items())
        + "?",
        True,
    ):
        dft_u = u_table
    # The elements adsorbates bring are those of the reaction's reservoir species (every step
    # balances against them): O and H, and Cl for CER, C for CO2 reduction, N for nitrogen
    # reduction. Each starts at 0 muB and gets the Materials Project PAW dataset.
    from .reactions import species_elements

    brought = ["O", "H", *sorted(species_elements(registry.reaction(reaction).species) - {"O", "H"})]
    magmom = {el: float(elements.HIGH_SPIN_MAGMOM.get(el, 0.6 if roles.get(el) == "metal" else 0.0)) for el in present}
    for element in brought:
        magmom.setdefault(element, 0.0)
    magmom_by_id = None
    if own_templates:
        # The templates' MAGMOM, if any, is one list for the slab they were written for: read
        # into moments by element (or by atom) that MechaNet writes for every structure.
        original = read_structure(slab)
        numbered = not regrouped and given is None  # atom IDs follow the order of the file
        magmom, magmom_by_id, said = moments_from_templates(
            {"INCAR_loose": incar_loose, "INCAR_final": incar_final},
            original.symbols,
            original.ids if numbered else None,
            brought,
        )
        for line in said:
            output(f"  {line}")
        if magmom is not None:
            origins["vasp.magmom_by_element"] = "read from the MAGMOM of the INCAR templates"
        if magmom_by_id:
            origins["vasp.magmom_by_id"] = "read from the MAGMOM of the INCAR templates"
    given_variants = potcar_variants
    potcar_variants = {el: mp["potcar"].get(el, el) for el in dict.fromkeys(present + brought)}
    if given_variants is not None:
        chosen = (
            dict(given_variants)
            if isinstance(given_variants, dict)
            else parse_potcar_variants(given_variants, list(potcar_variants))
        )
        potcar_variants.update(chosen)
        rest = [el for el in potcar_variants if el not in chosen]
        origins["vasp.potcar_variants"] = f"given for {', '.join(chosen)}" + (
            f"; Materials Project for {', '.join(rest)}" if rest else ""
        )
    if potcar_dir is not None:
        text = str(potcar_dir)
        library = Path(text).expanduser()
        if not text.startswith("~") and not library.is_absolute():
            library = library.resolve()
            text = str(library)
        if not library.is_dir():
            output(
                f"  [note] --potcar-dir {text} is not a folder on this machine; it is checked when POTCARs "
                "are assembled"
            )
        else:
            missing = [v for v in potcar_variants.values() if not (library / v / "POTCAR").is_file()]
            if missing:
                output(f"  [warn] no POTCAR in {text} for {', '.join(missing)}; check --potcar-variants")
        potcar_dir = text
        origins["vasp.potcar_dir"] = "given (--potcar-dir)"

    # Cluster profile.
    cluster_name, cluster_note = None, None
    if job_script:
        cluster_name = _profile_name_for(job_script, cluster or profile_name, ask, output)
        if (clusters_dir() / f"{cluster_name}.yaml").exists():
            cluster_note = f"cluster profile {cluster_name} already matches {job_script}; using it"
            output("  " + cluster_note)
        else:
            written, _, notes = import_job_script(job_script, cluster_name)
            cluster_note = f"imported {job_script} as cluster profile {cluster_name} ({written})"
            output("  " + cluster_note + "".join(f"\n    {n}" for n in notes))
        ask.origins["cluster"] = "imported"
    elif cluster:
        cluster_name = cluster
        ask.origins["cluster"] = "given"
    else:
        valid = [p["name"] for p in list_profiles() if p.get("status") == "ok"]
        if valid and ask.interactive:
            cluster_name = ask.choose(
                "cluster",
                "Cluster profile",
                [(k, "") for k in valid] + [("none", "set later")],
                valid[0] if len(valid) == 1 else "none",
            )
            cluster_name = None if cluster_name == "none" else cluster_name
        elif len(valid) == 1:
            cluster_name = valid[0]
            ask.origins["cluster"] = "auto"
            output(f"  [note] cluster profile {cluster_name} (the only one) is used; check it in project.yaml")
        elif valid:
            output(
                f"  [note] {len(valid)} cluster profiles exist ({', '.join(valid)}); set `cluster:` in "
                "project.yaml, or pass --cluster NAME"
            )
        else:
            output(
                "  [note] no cluster profile yet: run `mechanet cluster import JOB_SCRIPT --name NAME` with a "
                "job script that runs VASP on your HPC system, then set `cluster:` in project.yaml"
            )

    # Write the project directory.
    (root / "slab").mkdir(parents=True, exist_ok=True)
    (root / "inputs").mkdir(parents=True, exist_ok=True)
    slab_copy = root / "slab" / slab.name
    mask_copy = None
    carried_file = None
    if given:
        # The slab without the adsorbates it carried, next to the file as given and to what was read from it.
        slab_copy = root / "slab" / f"{slab.stem}_bare.vasp"
        write_poscar(slab_copy, structure, comment=f"{slab.name} without the adsorbates it carried (mechanet init)")
        origins["slab.file"] = f"{slab.name} without the adsorbates it carried"
        as_given_copy = root / "slab" / slab.name
        if slab.resolve() != as_given_copy.resolve():
            shutil.copy2(slab, as_given_copy)
        if frequency_mask:
            stem = Path(frequency_mask).stem  # a mask named like the slab must not replace the slab's copy
            mask_copy = root / "slab" / (f"{stem}_bare.vasp" if stem != slab.stem else f"{stem}_mask_bare.vasp")
            write_poscar(mask_copy, mask_source, comment=f"{Path(frequency_mask).name} without the carried adsorbates")
        carried_file = root / "slab" / "as_given.json"
        write_json(
            carried_file,
            {
                "schema_version": 1,
                "name": carried_groups.SURFACE_NAME,
                "slab_as_given": f"slab/{slab.name}",
                "occupancy": dict(sorted(given["occupancy"].items())),
                "positions": given["positions"],
                "groups": given["groups"],
                "note": "Adsorbates the slab file carried. mechanet init took their atoms out of the slab the "
                "campaign is referenced to; `mechanet generate` builds the campaign on this surface, with these "
                "atoms where the file had them.",
            },
        )
        origins["slab.carried"] = "auto"
    elif regrouped:
        poscar_like = slab.name.upper().startswith(("POSCAR", "CONTCAR")) or slab.suffix.lower() in (
            ".vasp",
            ".poscar",
        )
        slab_copy = root / "slab" / (slab.name if poscar_like else f"{slab.stem}.vasp")
        if slab_copy.resolve() == slab.resolve():  # never overwrite the file given on the command line
            slab_copy = root / "slab" / f"{slab.stem}_grouped.vasp"
        write_poscar(slab_copy, structure, comment=f"{slab.name}, atoms grouped by element (mechanet init)")
        origins["slab.file"] = f"{slab.name}, atoms grouped by element"
        if frequency_mask:
            mask_copy = root / "slab" / f"{Path(frequency_mask).stem}_grouped.vasp"
            write_poscar(mask_copy, mask_source, comment=f"{Path(frequency_mask).name}, atoms grouped by element")
    else:
        if slab.resolve() != slab_copy.resolve():
            shutil.copy2(slab, slab_copy)
        if frequency_mask:
            mask_copy = root / "slab" / Path(frequency_mask).name
            if Path(frequency_mask).resolve() != mask_copy.resolve():
                shutil.copy2(frequency_mask, mask_copy)
    report["file"] = f"slab/{slab_copy.name}"
    write_json(root / "slab" / "inspection.json", report)
    write_site_map(structure, report, root / "slab" / "site_map.html", sites=sites, fixed=fixed)
    axis = int(proposal["vacuum_axis"])
    # Files given on the command line are copied; generated ones never replace an existing
    # file (it may hold your edits or computed reference energies; delete it to regenerate).
    inputs, kept = root / "inputs", []
    if incar_loose and incar_final:
        shutil.copy2(incar_loose, inputs / "INCAR_loose")
        shutil.copy2(incar_final, inputs / "INCAR_final")
        protocol = "your INCAR templates"
        origins["inputs"] = "given"
    elif (inputs / "INCAR_loose").exists() and (inputs / "INCAR_final").exists():
        kept += ["INCAR_loose", "INCAR_final"]
        protocol = "the existing inputs/INCAR_* (kept)"
        origins["inputs"] = "kept from an earlier init"
    else:
        base = resources.files("mechanet").joinpath(f"data/presets/{preset}")
        for stage in ("INCAR_loose", "INCAR_final"):
            text = base.joinpath(stage).read_text().replace("{name}", name).replace("{idipol}", str(axis + 1))
            (inputs / stage).write_text(text)
        protocol = f"preset {preset} (review inputs/INCAR_*)"
        origins["inputs"] = f"preset {preset}"
    # With vasp.restart = carry (written below) 02_final reads the charge density of 01_loose only
    # when the two stages use the same grids. Where an override of 01_loose gives them (the presets
    # differ in PREC), project.yaml gets it: a new project hands the density on, and the line can
    # be removed for a cheaper loose stage that hands on the moments alone.
    density_override = _density_override(inputs / "INCAR_loose", inputs / "INCAR_final")
    if density_override:
        origins["vasp.stage_overrides"] = "auto: 01_loose on the grids of 02_final, read from the INCAR templates"
    # The first electronic loop of a relaxation runs alone, with a step limit of its own
    # (vasp.first_loop_nelm): never fewer steps than the templates give every loop.
    from .vasp import DEFAULT_FIRST_LOOP_NELM

    first_loop_limit = _first_loop_limit(inputs / "INCAR_loose", inputs / "INCAR_final")
    if first_loop_limit != DEFAULT_FIRST_LOOP_NELM:
        origins["vasp.first_loop_nelm"] = "auto: the largest NELM of the INCAR templates"
    if kpoints:
        shutil.copy2(kpoints, inputs / "KPOINTS")
        origins["inputs.kpoints"] = "given"
    elif (inputs / "KPOINTS").exists():
        kept.append("KPOINTS")
        origins["inputs.kpoints"] = "kept from an earlier init"
    else:
        text, mesh = kpoints_text(structure.cell, axis)
        (inputs / "KPOINTS").write_text(text)
        origins["inputs.kpoints"] = f"auto {mesh[0]}x{mesh[1]}x{mesh[2]}"
    references = inputs / "references.yaml"
    if references.exists():
        kept.append("references.yaml")
    else:
        references.write_text(references_template(reaction, registry))
    if kept:
        output(f"  [note] kept the existing inputs/{', inputs/'.join(kept)} (delete a file to regenerate it)")
    plugin_copies = []
    if plugins:
        (root / "plugins").mkdir(exist_ok=True)
        for plugin in plugins:
            dest = root / "plugins" / plugin.name
            if plugin.resolve() != dest.resolve():
                shutil.copy2(plugin, dest)
            plugin_copies.append(f"plugins/{plugin.name}")
        origins["plugins"] = "given (copied into plugins/)"
        output(f"  [note] plugin file(s) copied into {root / 'plugins'}; the project loads these copies")
    origins.update(ask.origins)
    decisions = {
        "name": name,
        "reaction": reaction,
        "slab_file": f"slab/{slab_copy.name}",
        "carried": f"slab/{carried_file.name}" if carried_file else None,
        "frequency_mask": f"slab/{mask_copy.name}" if mask_copy else None,
        "vacuum_axis": axis,
        "surface_sign": int(proposal["surface_sign"]),
        "fixed": fixed,
        "frequency_atoms": None if mask_copy else frequency_atoms,
        "roles": {},
        "spectators": spectators,
        "sites": sites,
        "families": families,
        "pair_max_distance_A": report["thresholds"]["pair_max_A"],
        "dft_u": dft_u,
        "magmom": magmom,
        "magmom_by_id": magmom_by_id,
        "potcar_variants": potcar_variants,
        "potcar_dir": potcar_dir,
        "density_override": density_override,
        "first_loop_nelm": first_loop_limit,
        "potentials": list(registry.reaction(reaction).default_potentials),
        "scale": registry.reaction(reaction).potential_scale,
        "cluster": cluster_name,
        "plugins": plugin_copies,
        "origins": origins,
    }
    (root / PROJECT_FILE).write_text(render_project(decisions))
    load_project(root / PROJECT_FILE)  # what we wrote must load
    return {
        "project": str(root / PROJECT_FILE),
        "site_map": str(root / "slab" / "site_map.html"),
        "sites": len(sites),
        "families": families,
        "protocol": protocol,
        "cluster": cluster_name,
        "cluster_note": cluster_note,
        "origins": origins,
        "next": [
            f"review {root / PROJECT_FILE} and inputs/INCAR_* (open slab/site_map.html to check the sites)",
            f"mechanet generate {_quote(root)}",
            f"mechanet plan {_quote(root / 'campaign')}",
            f"mechanet submit {_quote(root / 'campaign')} --pilot            # preview; add --execute to submit",
        ],
    }


def _quote(path):
    """A path in a command printed for the user (a `next:` line): quoted for their shell."""
    from .fileio import shell_quote

    return shell_quote(path)


def _profile_name_for(job_script, name, ask, output, check_only=False):
    """The profile name for an imported job script: free, or already holding the same script.

    ``check_only`` (before the interview) only rejects a name given on the command line, or the
    default name when nobody can be asked; the question itself comes at the cluster step.
    """
    from .clusters import load_profile, parse_job_script, profile_path

    default = name or Path(job_script).stem.replace(" ", "_")
    if check_only and ask.interactive and not name:
        return None
    while True:
        chosen = default if (check_only or name) else ask.text("cluster", "Name for the cluster profile", default)
        try:
            path = profile_path(chosen)
            problem = None
            if path.exists():
                existing = load_profile(path)
                parsed = parse_job_script(Path(job_script).read_text())[0]
                same = all(
                    (existing.get(key) or None) == (parsed.get(key) or None)
                    for key in ("sbatch", "shell", "setup", "vasp_command")
                )
                if not same:
                    problem = (
                        f"cluster profile {chosen!r} exists ({path}) and differs from {job_script}; choose another "
                        "name, use it with --cluster NAME, or replace it with `mechanet cluster import "
                        f"{job_script} --name {chosen} --force`"
                    )
        except ValueError as exc:
            problem = str(exc)
        if problem is None:
            return chosen
        if check_only or name or not ask.interactive:
            raise ValueError(problem)
        output(f"        {problem}")
        default = f"{default}_2"


def _flow(value):
    """One-line YAML for short lists and mappings of scalars."""
    import yaml

    text = yaml.safe_dump(value, default_flow_style=True, width=10**6, sort_keys=False).strip()
    if text.endswith("\n..."):  # end-of-document marker after a plain scalar
        text = text[:-4].strip()
    return text


def _wrap_flow(line, width=100):
    """Wrap a long `key: [a, b, ...]` flow sequence over several lines (valid YAML)."""
    key, sep, value = line.partition(": ")
    if len(line) <= width or not sep or not value.startswith("[") or not value.endswith("]"):
        return line
    items, depth, current = [], 0, ""
    for char in value[1:-1]:
        if char == "," and depth == 0:
            items.append(current.strip())
            current = ""
            continue
        depth += char in "[{"
        depth -= char in "]}"
        current += char
    items.append(current.strip())
    pad = " " * (len(key) + 3)
    out, row = [], f"{key}: ["
    for k, item in enumerate(items):
        piece = item + ("]" if k == len(items) - 1 else ",")
        if len(row) + len(piece) + 1 > width and row.strip() not in (f"{key.strip()}: [",):
            out.append(row.rstrip())
            row = pad
        row += piece + " "
    out.append(row.rstrip())
    return "\n".join(out)


def moments_from_templates(templates, symbols, ids, brought):
    """Starting moments read from the MAGMOM of the user's INCAR templates, for every structure.

    ``templates``: name -> path, INCAR_loose first. A MAGMOM list holds one value per atom of the
    slab the templates were written for (``symbols``, in the order of the slab file), so it fits
    no structure with an adsorbate. Read against those atoms, it becomes one moment per element;
    an element that holds several (an up/down pattern) is given atom by atom, by the atom IDs
    (``ids``; None when they do not follow the order of the file, and then it cannot be). The
    elements adsorbates bring (``brought``) and the slab does not hold start at 0.

    Returns (magmom_by_element, magmom_by_id, lines to print): (None, None, []) when no template
    sets MAGMOM (VASP's default start then applies to every structure), and no maps with a
    warning when the list cannot be read against the slab.
    """
    from .vasp import expand_values, read_incar

    lists, without = {}, []
    for name, path in templates.items():
        try:
            value = read_incar(path).get("MAGMOM")
        except (OSError, ValueError):
            continue  # a template that cannot be read: `generate` says what it finds
        if value is None:
            without.append(name)
            continue
        try:
            lists[name] = expand_values(value)
        except ValueError:
            return None, None, [f"[warn] MAGMOM = {value} of {name} cannot be read; {_MOMENTS_BY_HAND}"]
    if not lists:
        return None, None, []
    name, values = next(iter(lists.items()))
    lines = []
    differ = [other for other, moments in lists.items() if moments != values]
    if differ or without:
        said = [f"{' and '.join(differ)} sets other moments"] if differ else []
        said += [f"{' and '.join(without)} sets none"] if without else []
        lines.append(
            f"[note] {', '.join(said)}; MechaNet starts every stage from one set of moments, read from the "
            f"MAGMOM of {name}"
        )
    if len(values) != len(symbols):
        lines.append(
            f"[warn] MAGMOM of {name} has {len(values)} values and the slab {len(symbols)} atoms, so it fits no "
            f"structure of the campaign; {_MOMENTS_BY_HAND}"
        )
        return None, None, lines
    by_symbol = {}
    for symbol, moment in zip(symbols, values):
        by_symbol.setdefault(symbol, []).append(moment)
    several = [symbol for symbol, moments in by_symbol.items() if len(set(moments)) > 1]
    if several and ids is None:
        lines.append(
            f"[warn] MAGMOM of {name} gives {' and '.join(several)} more than one moment, and the atoms of the slab "
            "file are not numbered in its order (regrouped by element, or carried adsorbates read off), so the "
            f"values cannot be given to atom IDs; {_MOMENTS_BY_HAND} (vasp.magmom_by_id for single atoms)"
        )
        return None, None, lines
    by_element = {symbol: moments[0] for symbol, moments in by_symbol.items() if symbol not in several}
    added = [element for element in brought if element not in by_symbol]
    for element in brought:
        by_element.setdefault(element, 0.0)
    by_id = {aid: moment for aid, symbol, moment in zip(ids or (), symbols, values) if symbol in several}
    read = [f"{symbol} {by_symbol[symbol][0]:g}" for symbol in by_symbol if symbol not in several]
    read += [f"{symbol} atom by atom (vasp.magmom_by_id)" for symbol in several]
    lines.append(
        f"[note] starting moments read from the MAGMOM of {name}: {', '.join(read)}"
        + (f"; {', '.join(added)} 0 (atoms that adsorbates add)" if added else "")
        + ". MechaNet writes them for every structure (the list itself fits the bare slab only)"
    )
    return by_element, by_id or None, lines


_MOMENTS_BY_HAND = "set vasp.magmom_by_element in project.yaml before `mechanet generate`"


def _first_loop_limit(incar_loose, incar_final):
    """The step limit `mechanet init` writes for vasp.first_loop_nelm: the default, or the largest
    NELM of the two INCAR templates where that is more. The loop that starts from scratch needs
    more steps than the loops after it, so it never gets fewer than the templates give those."""
    from .vasp import DEFAULT_FIRST_LOOP_NELM, MAX_FIRST_LOOP_NELM, read_incar

    limit = DEFAULT_FIRST_LOOP_NELM
    for path in (incar_loose, incar_final):
        try:
            limit = max(limit, int(float(read_incar(path).get("NELM", 0))))
        except (OSError, ValueError):
            continue  # a template that cannot be read, or an odd NELM: `generate` says what it finds
    return min(limit, MAX_FIRST_LOOP_NELM)


def _density_override(incar_loose, incar_final):
    """The INCAR tags of 01_loose that give it the grids of 02_final, so that with vasp.restart =
    carry the charge density is handed on (:func:`mechanet.vasp.density_handover`), read from the
    two templates. None when they hand it on as they are, when no override of 01_loose can (a tag
    only its template sets), when the stages differ in the spin treatment, or when a template
    cannot be read or holds no tags: `generate` then says what it finds."""
    from .vasp import density_handover, read_incar

    try:
        loose, final = read_incar(incar_loose), read_incar(incar_final)
    except (OSError, ValueError):
        return None
    if not loose or not final:
        return None  # no tags: not an INCAR template this can speak for
    override = (density_handover(loose, final) or {}).get("stage_override") or None
    if override and any(tag in override for tag in ("ISPIN", "LNONCOLLINEAR", "LSORBIT")):
        # the two stages differ in the spin treatment: a choice of method, not of grids, which no
        # line written by init should change (`generate` says what the stages differ in)
        return None
    return override


def render_project(d):
    """project.yaml text with comments (the file a person reads and edits)."""
    from .symmetry import DEFAULT_MOMENT_TOLERANCE_MUB
    from .vasp import DEFAULT_CARRIED_MOMENT_FACTOR, DEFAULT_FIRST_LOOP_NELM

    o = d["origins"]

    def tag(key, default="auto"):
        return f"[{o.get(key, default)}]"

    read = str(o.get("vasp.magmom_by_element", "")).startswith("read from")
    moments_from = "[from the MAGMOM of your INCAR templates]" if read else "[auto]"

    def c(content, comment=""):
        """A line with its comment aligned at column 34; a long value gets its comment on the line above."""
        indent = " " * (len(content) - len(content.lstrip()))
        content = _wrap_flow(content)
        if not comment:
            return content
        if "\n" in content or len(content) + len(comment) > 110:
            return f"{indent}# {comment}\n{content}"
        return f"{content.ljust(32)}  # {comment}" if len(content) < 32 else f"{content}  # {comment}"

    fixed = d["fixed"]
    lines = [
        "# mechanet project. Every value is used as written; [auto] marks values detected by",
        "# `mechanet init` that should be checked once ([confirmed]/[overridden]: answered at init).",
        f"mechanet: {SCHEMA}",
        f"name: {_flow(d['name'])}",
        c(f"reaction: {d['reaction']}", "`mechanet plugins` lists the reactions"),
        "",
        "slab:",
        f"  file: {_flow(d['slab_file'])}",
        c(f"  vacuum_axis: {d['vacuum_axis']}", f"{tag('slab.vacuum_axis')} lattice vector across the vacuum"),
        c(f"  surface_sign: {d['surface_sign']}", f"{tag('slab.surface_sign')} +1: the active side faces +normal"),
    ]
    if d.get("carried"):
        lines.insert(
            len(lines) - 2,
            c(
                f"  carried: {_flow(d['carried'])}",
                "[auto] adsorbates the slab file carried: the surface the campaign is built on",
            ),
        )
    if fixed.get("source") == "file":
        lines.append(c("  fixed: {source: file}", "[file] selective dynamics of the slab file"))
    else:
        lines.append(c("  fixed:", f"{tag('slab.fixed')} atoms frozen in every relaxation"))
        lines.append(f"    fixed_ids: {_flow(fixed['fixed_ids'])}")
    if d["frequency_mask"]:
        lines.append(c(f"  frequency_mask: {_flow(d['frequency_mask'])}", "partial-Hessian region from a mask file"))
    else:
        lines.append(
            c(
                f"  frequency_atoms: {_flow(d['frequency_atoms'])}",
                f"{tag('slab.frequency_atoms')} partial-Hessian region (added atoms join it)",
            )
        )
    lines.append(c("  roles: {}", "element role overrides, e.g. {Mg: spectator, La: metal}"))
    if d["spectators"]:
        lines.append(
            c(
                f"  spectator_molecules: {_flow(d['spectators'])}",
                f"{tag('slab.spectator_molecules')} unbound molecules, kept unchanged",
            )
        )
    lines += ["", c("sites:", f"{tag('sites')} reactive sites; delete an entry to exclude it")]
    lines += [f"  - {_flow(s)}" for s in d["sites"]] or ["  []"]
    given_u = str(o.get("vasp.dft_u", "")).startswith("given")
    dft_u = (
        c(
            f"  dft_u: {_flow(d['dft_u'])}",
            f"{tag('vasp.dft_u')} " + ("Hubbard U (LDAUTYPE 2)" if given_u else "Materials Project U (LDAUTYPE 2)"),
        )
        if d["dft_u"]
        else c(
            "  dft_u: null",
            f"{tag('vasp.dft_u')} no +U"
            if given_u
            else "LDAU tags of the INCAR templates, or e.g. {Ni: {L: 2, U: 6.2, J: 0}}",
        )
    )
    potcar_dir = (
        c(f"  potcar_dir: {_flow(d['potcar_dir'])}", f"{tag('vasp.potcar_dir')} PAW library: <dir>/<dataset>/POTCAR")
        if d.get("potcar_dir")
        else c("  potcar_dir: null", "PAW library: <dir>/<dataset>/POTCAR (null: the cluster profile's)")
    )
    variants_note = (
        tag("vasp.potcar_variants") + " PAW datasets"
        if "vasp.potcar_variants" in o
        else "[auto] Materials Project PAW choices"
    )
    cluster = (
        c(f"cluster: {d['cluster']}", f"{tag('cluster', 'given')} profile name (`mechanet cluster list`)")
        if d["cluster"]
        else c("cluster: null", "set to a profile from `mechanet cluster list`")
    )
    from .builder import DEFAULT_SEARCH

    search = DEFAULT_SEARCH
    lines += [
        "",
        "scope:",
        c(f"  families: {_flow(d['families'])}", tag("scope.families")),
        c(f"  pair_max_distance_A: {d['pair_max_distance_A']}", "two-site families pair sites within this distance"),
        "",
        c("geometry:", "starting structures (docs: Science, Starting structures)"),
        c(
            f"  symmetry_moment_tolerance_muB: {DEFAULT_MOMENT_TOLERANCE_MUB}",
            "starting moments this close are the same for symmetry (null: only identical ones)",
        ),
        c(
            "  coupled_pair_bonded: true",
            "two site atoms bonded to each other start at bonding distance from their metals",
        ),
        c("  orientation_search:", "construction choices, not fitted values"),
        c(f"    azimuth_step_deg: {search['azimuth_step_deg']}", "around the outward direction of a site"),
        c(f"    OH_tilts_deg: {_flow(search['OH_tilts_deg'])}", "O-H from the outward direction"),
        c(f"    OO_tilts_deg: {_flow(search['OO_tilts_deg'])}", "O-O of OO, OOH and O-Cl of OCl"),
        c(f"    OOH_H_torsion_step_deg: {search['OOH_H_torsion_step_deg']}", "rotation of the OOH H about O-O"),
        c(f"    H2O_tilts_deg: {_flow(search['H2O_tilts_deg'])}", "water bisector from the outward direction"),
        c(f"    H2O_roll_step_deg: {search['H2O_roll_step_deg']}", "water rotation about its bisector"),
        c(f"    variants_per_site: {search['variants_per_site']}", "starts kept per intermediate and binding mode"),
        c(f"    hbond_bonus: {search['hbond_bonus']}", "score per H-bond a new H donates"),
        c(
            f"    hbond_free_min_A: {search['hbond_free_min_A']}",
            "one kept start has its H farther than this from every acceptor (null: off)",
        ),
        c(
            f"    hbond_acceptor_variants: {search['hbond_acceptor_variants']}",
            "further starts, each towards a neighbour no kept start donates to (0: none)",
        ),
        c(f"    clearance_cap_A: {search['clearance_cap_A']}", "clearance above the floors counts up to this"),
        c(f"    beam_width: {search['beam_width']}", "partial structures kept per placed site"),
        c(
            f"    diversity_min_displacement_A: {search['diversity_min_displacement_A']}",
            "kept starts differ by this (labels ignored)",
        ),
        "",
        c("inputs:", "DFT templates; MechaNet sets the stage tags, MAGMOM and the LDAU arrays itself"),
        "  incar_loose: inputs/INCAR_loose",
        "  incar_final: inputs/INCAR_final",
        c("  kpoints: inputs/KPOINTS", f"[{o.get('inputs.kpoints', 'given')}]"),
        "",
        "vasp:",
        c(f"  potcar_variants: {_flow(d['potcar_variants'])}", variants_note),
        potcar_dir,
        (
            c(f"  magmom_by_element: {_flow(d['magmom'])}", f"{moments_from} starting moments (muB)")
            if d["magmom"] is not None
            else c("  magmom_by_element: null", "MAGMOM as in your INCAR templates (or VASP's default)")
        ),
        *(
            [c(f"  magmom_by_id: {_flow(d['magmom_by_id'])}", f"{moments_from} the atoms of an element with several")]
            if d.get("magmom_by_id")
            else []
        ),
        dft_u,
        c("  common_overrides: {}", "tags for every stage, e.g. {NCORE: 16, KPAR: 2}"),
        c("  restart: carry", "a run starts from the moments and density of the run before it (or: fresh)"),
        c(
            f"  carried_moment_factor: {DEFAULT_CARRIED_MOMENT_FACTOR}",
            "moments carried without a charge density start this much higher (1: as printed)",
        ),
        c(
            f"  first_loop_nelm: {d.get('first_loop_nelm') or DEFAULT_FIRST_LOOP_NELM}",
            "first loop alone, up to this many steps; atoms move once it converged (null: off)",
        ),
        *(
            [
                c(
                    f"  stage_overrides: {_flow({'01_loose': d['density_override']})}",
                    "01_loose on the grids of 02_final, which then reads its charge density (without: moments only)",
                )
            ]
            if d.get("density_override")
            else []
        ),
        "  max_attempts: 2",
        "  max_continuations: 8",
        "",
        c("frequency:", "partial Hessian by finite differences"),
        c("  central: final", "04_static and 05_freq at the 02_final geometry (or: refine)"),
        "  ediff: 1.0e-06",
        "  potim: 0.015",
        "  nfree: 2",
        "",
        "thermodynamics:",
        "  references: inputs/references.yaml",
        c(f"  potentials_V: {_flow(d['potentials'])}", f"vs {d['scale']}"),
        "  pH: 0",
        "  temperature_K: 298.15",
        "",
        cluster,
        c(f"plugins: {_flow(d.get('plugins') or [])}", "local plugin files, e.g. [./my_families.py]"),
        "",
        c("origins:", "how each value was decided at init"),
    ]
    lines += [f"  {key}: {_flow(value)}" for key, value in sorted(o.items())]
    return "\n".join(lines) + "\n"
