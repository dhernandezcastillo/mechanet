# Reproducibility

:::{admonition} In one paragraph
:class: mn-summary
A result can be checked and repeated only if the inputs, settings and versions behind it are
kept with it. MechaNet records them: each campaign keeps copies of its inputs and settings, each
calculation records the hashes of the files it ran with, and `collect` gives no energy to a
calculation whose files changed afterwards. Building a campaign draws no random numbers, and
every analysis can be redone from the finished calculations without new DFT. At the end of a
study, keep the project folder with its campaigns; only the restart files can go.
:::

## What MechaNet records

| File | What it holds |
|---|---|
| `campaign/project.snapshot.yaml`, `config.json` | `project.yaml` as it was at `generate`, and every setting with its default, as the jobs read it |
| `campaign/inputs/` | Copies of the slab, the INCAR templates, KPOINTS and any plugin files; `original/` keeps the slab file as you gave it |
| `campaign/build_report.json` | The counts of the build, the MechaNet version and the SHA-256 of every input (`input_provenance`) |
| `campaign/network.json` | The intermediates, steps and cycles, the version that built them (`generator`) and the literature keys of each (`source_ids`) |
| `campaign/method_card.json`, `method_card.frozen.json` | The method as the jobs run it, with the MechaNet and Python versions, and the card of the first submission ([the method card](writing-it-up.md#the-method-card)) |
| `states/<state>/state.json`, `plan.json`, `potcar_provenance.json` | The start; the plan of every stage with the hashes it was made from; the PAW datasets with their SHA-256 |
| `<stage>/input_hashes.json`, `attempt.json` | For every attempt: the hashes of INCAR, POSCAR, KPOINTS, POTCAR and the restart file it continued; host, SLURM job and wall time; once accepted, the hashes of OUTCAR, vasprun.xml and CONTCAR |
| `states/<state>/review.json`, `thermo_selection.json` | Your decisions: each `review` with your reason, and what `select` sent on, with its criteria |
| `analysis/thermodynamics.json` | The level of the analysis, its settings, the references with the SHA-256 of their file, and every warning |

The method card gives the versions of MechaNet and Python, not those of numpy, ASE or spglib:
keep the output of `pip freeze` with the study.

## Inputs that cannot change under a result

- **`plan.json` fixes the protocol of a state.** It is written the first time the state is
  prepared (by `prepare` or `submit`, a preview included); a preparation that would give another
  plan is refused (`Prepared protocol changed for <state>; use a new campaign to preserve provenance`),
  with a sentence of its own for `frequency.central`, `vasp.restart`,
  `vasp.carried_moment_factor` and `vasp.first_loop_nelm`.
- **Prepared inputs stay as written.** A stage INCAR whose tags or values changed after
  preparation is refused ("INCAR was modified after preparation"), and so is a changed KPOINTS;
  the same tags in another order are the same input.
- **Every attempt is fingerprinted.** The runner writes `input_hashes.json` before VASP starts and
  does not reuse an output whose inputs changed ("Input changed after this attempt").
- **`collect` checks again, every time.** A run whose INCAR, POSCAR, KPOINTS, POTCAR,
  `state.json`, `plan.json` or accepted OUTCAR, vasprun.xml or CONTCAR no longer matches its
  recorded hash gives no energy, and `states.csv` says why; so does a run without
  `input_hashes.json` while `analysis.require_input_hashes` is on (the default).
- **A campaign is never overwritten.** `generate` refuses a folder that is not empty: another
  method is another campaign (`mechanet generate --out DIR`).

## What is deterministic

Building a campaign draws no random numbers: with the same MechaNet version, the same project
file, slab and inputs give the same network and, on the same machine, the same starting
structures (four different Python hash seeds give byte-identical builds). The exception between
machines is a tie. Orientations that a symmetry of the site maps onto each other score the same
up to rounding in the last digits, and the rounding decides which is kept. Processors round
differently (numerical libraries choose their code by processor model), so two machines can keep
different tied orientations, which changes some starts and can give an intermediate one start
more or fewer; most often between Intel or AMD processors and Apple Silicon, where `generate`
says so. The network and the intermediates do not depend on it
([equal scores](../science/starting-structures.md#equal-scores)). Keep the campaign folder that
was built: it is the record of your starts.

## Redoing the analysis

The analysis reads files and nothing else: `collect` rebuilds its tables from the VASP outputs
and the records each time, not from a cache. Anyone with the campaign folder and its references
file can run every analysis again without new DFT, with other potentials, pH, temperature or
references. Two points:

- `config.json` names the references file by its full path: after moving the project, pass
  `--references FILE` to `thermo`, `pathways --rank` and `pourbaix`.
- `collect` applies the checks of the installed version: to get the numbers of a paper again,
  install the version its method card names.

## What to keep

Keep, unchanged:

- the project folder: `project.yaml`, `inputs/` (with `references.yaml`, which the campaigns read
  where it is), `slab/` and `plugins/`;
- every campaign folder (`campaign/`, `coverage/`, `on_<NAME>/`, ...) whole, with `states/`
  (every stage folder and its `previous_attempts/`), `potcars/` (each stage's POTCAR links to
  it), `analysis/`, `pathways/`, `pourbaix/`, the method cards and `report.md`;
- the molecule calculations of `mechanet references --molecules` behind `references.yaml`.

WAVECAR and CHGCAR files can go: no record that accepts a run includes them.
`mechanet cleanup --execute` deletes those no pending stage needs ([cleaning up](cleaning-up.md));
it keeps one that a stage not yet run would read, such as the `02_final/CHGCAR` of a structure
never selected for frequencies, which you can delete by hand once nothing more will run. Do not
delete or compress single files in a stage folder, such as an OUTCAR, a vasprun.xml or a POTCAR:
`collect` would no longer accept that run; pack whole folders instead. POTCAR files come from
your licensed PAW library: check the licence before you share an archive that holds them.

Related: [the method card](writing-it-up.md#the-method-card) · [cleaning up](cleaning-up.md) · [files and folders](../reference/files.md)
