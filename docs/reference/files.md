# Files and folders

Every file and folder MechaNet writes in a project: where it lives, which command writes it and
when, what it holds, and which ones are yours to edit. Paths are relative to the project folder
(the folder with `project.yaml`). `<state>` stands for one state folder, such as
`n_m0038OH_9b2a79__v1` or `ref`, and `<stage>` for one stage: `01_loose`, `02_final`,
`03_refine` (refine protocol only), `04_static` or `05_freq`. Every campaign folder
(`campaign/`, `coverage/`, `on_<NAME>/`, ...) has the same layout.

## The RuO2(110) example after `init` and `generate`

```text
ruo2/
├── project.yaml
├── inputs/
│   ├── INCAR_final
│   ├── INCAR_loose
│   ├── KPOINTS
│   └── references.yaml
├── slab/
│   ├── RuO2_110.vasp
│   ├── inspection.json
│   ├── site_map.html
│   └── site_map.svg
└── campaign/
    ├── build_report.json
    ├── config.json
    ├── label_duplicates_merged.json
    ├── method_card.json             (written by `mechanet plan`, run after generate)
    ├── network.json
    ├── project.snapshot.yaml
    ├── rejected_placements.json
    ├── sites.csv
    ├── sites.json
    ├── states.csv
    ├── surface_analysis.json
    ├── inputs/
    │   ├── INCAR_final
    │   ├── INCAR_loose
    │   ├── KPOINTS
    │   ├── seed.vasp
    │   └── original/                (RuO2_110.vasp)
    └── states/                      (one folder per starting structure)
        ├── n_0016H2O_882d11__v1/    (each: POSCAR, initial.extxyz, state.json)
        ├── …
        └── ref/                     (the reference surface)
```

The stage folders, the analysis tables and the folders of the optional commands appear as the
calculations and analyses run.

## Every file

```{raw} html
<div class="mn-filter-row"><input id="mn-filter" class="mn-filter" type="search" placeholder="Filter the files…" aria-label="Filter the files of a project"><span id="mn-filter-count"></span></div>
```

```{include} ../_generated/files.md
```
