# Cheat sheet

The commands and files of a study on one page.

## Commands at a glance

| Stage | Commands |
|---|---|
| Start | `examples NAME`, `inspect SLAB`, `init SLAB [DIR]` |
| Build and look | `generate`, `plan`, `cycles`, `show-cycle ID`, `list`, `validate` |
| Set up the HPC system | `cluster import / list / show / use`, `prepare --potcars`, `references --molecules DIR`, `references --collect DIR` |
| Run | `submit --pilot`, `submit --execute`, `submit --retry`, `submit --max-active N --refill`, `submit --selected --through freq`, `status`, `refill`, `resolve-submission`, `cleanup` |
| Analyse | `collect`, `review`, `select`, `thermo`, `plot-profile ID --potential U`, `pathways --rank`, `pourbaix --plot`, `report` |
| Extend | `plugins` |

`run-state` is what each job runs; you never call it yourself. Every command takes `--json` for scripts and `--help` for its options. Only `submit --execute`, `refill --tick` (for a refill that `submit --execute --refill` set up) and `cleanup --execute` submit jobs or delete files.

## Files at a glance

| Path | Contents |
|---|---|
| `project.yaml` | Every decision about the project; `[auto]` marks what `init` detected and you should check |
| `slab/site_map.html` | The sites on a picture of the slab |
| `inputs/` | `INCAR_loose`, `INCAR_final`, `KPOINTS`, `references.yaml` |
| `~/.config/mechanet/clusters/NAME.yaml` | Cluster profiles |
| `campaign/network.json` | Intermediates, steps and cycles |
| `campaign/method_card.json` | The method as the jobs run it (settings of the energies' stage, protocol, what the electrons of a run start from), written by `plan`; `method_card.frozen.json` is the card of the first submission |
| `campaign/states/STATE/` | One calculation: `run.json`, a folder per stage, the job's `slurm-ID.out`, and `review.json` when you decided about its relaxed structure |
| `campaign/thermo_selection.json` | The variants `select` kept |
| `campaign/analysis/` | Tables, profiles and the moments along each cycle (cycle_moments.csv) from `collect` and `thermo`; `review` and `pourbaix` collect first and rewrite the collect tables |
| `campaign/pathways/` | `pathways.json`, `pathways.csv`, `ranking.json` |
| `campaign/pathways/analysis/` | The collect and thermo tables of a `pathways --rank`, kept apart so that the results of `thermo` stay as they are |
| `campaign/pourbaix/` | `pourbaix.json`, `pourbaix.csv`, `pourbaix_1d.csv`, the figure; with `--window`, `candidates.csv` and `compositions.csv`; with `--figures`, `pourbaix_lines`, `_hull`, `_margins`, `_levels` and `_isomers` (png and svg) |
| `campaign/report.md` | The summary from `report` |
| `campaign/status.html` | Every state and cycle with its progress, from `status` |

[Files and folders](files.md) describes every file, and [commands](commands/index.md) every option.
