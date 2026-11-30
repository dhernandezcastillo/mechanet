# Writing it up

:::{admonition} In one paragraph
:class: mn-summary
A paper needs the method as it was run, the papers it builds on, and figures of what was
computed. The method card of a campaign records the settings of the stage the energies come
from, the protocol, the thermodynamic conventions and the versions, and keeps the card of the
first submission so that a later change of settings shows. Cite MechaNet through its
`CITATION.cff` and the papers behind the mechanisms and descriptors you report: `network.json`
records their keys, and the literature page gives them as BibTeX. `plot-profile` and `pourbaix`
draw the figures as PNG and SVG from the last analysis, and every number in them is also in a
table.
:::

## The method card

`mechanet plan` writes `<campaign>/method_card.json`: the
settings of the stage the energies come from, the protocol, the thermodynamic conventions and
the versions. `submit --execute` keeps the card of the first submission as
`method_card.frozen.json`, which is never written again; every later card lists the sections
that differ from it (`changed_since_first_submission`).

The block `electronic_start` (card schema 3) says what the electrons of a calculation start
from:

| Key | Content |
|---|---|
| `stages` | `01_loose` and `02_final`: the stages that `restart`, `starting_moments`, `carried_moment_factor` and `02_final_after_01_loose` describe |
| `restart` | `vasp.restart`: `fresh` (also for a project file without the line) or `carry` |
| `starting_moments` | Where MAGMOM comes from in a run that follows no other, and with `fresh` in every run. `from` names the sources in the order an atom takes its moment from them (`vasp.magmom_by_id`, `vasp.magmom_by_element`, `vasp.magmom_default`), and every one that is set is given in full. With neither map set: `INCAR templates` and, under `MAGMOM`, the tag of each stage with its overrides (null for a stage without the tag, where VASP's default applies), or `VASP default` when no stage has it |
| `carried_moment_factor` | `vasp.carried_moment_factor`, when it acts: with `carry`, and other than 1 |
| `02_final_after_01_loose` | With `carry` only. `density` says whether `02_final` reads the charge density of `01_loose`, decided from the INCAR tags of the two stages as `generate` and the runner decide it
([the electrons at a restart](../science/stages.md#the-electrons-at-a-restart)). Where it does not: `grid_tags_that_differ` gives each such tag with its value in the two stages, and `01_loose_writes_density: false` says that the loose stage writes none |
| `first_loop_nelm` | `vasp.first_loop_nelm`, when it is set: a run of the two stages that starts without a charge density runs its first electronic loop alone first, with this step limit, and no atom is moved unless it converged ([the first electronic loop](../science/stages.md#the-first-electronic-loop)) |
| `later_stages` | The file each stage after `02_final` continues: the CHGCAR or the WAVECAR of the stage before it ([stage settings](../reference/stages.md#the-incar-of-each-stage)) |

With `carry` a run that follows another starts from the last local moments of the run its
geometry comes from, where that run printed them (ISPIN = 2 and LORBIT). The card says what is
decided before any job runs. What a continuation or a retry was given, whether VASP read a
density that was handed on, and which runs ran their first loop alone are facts of each run:
its `input_hashes.json` (`carried_state`, `first_loop`) and `attempt.json` record them, and
`collect` counts them
([what collect says](../science/stages.md#what-collect-says-about-the-electrons)).

The card's `symmetry` block names `moment_tolerance_muB` when the campaign was built with
starting moments given atom by atom compared within `geometry.symmetry_moment_tolerance_muB`.
It is read from `network.json`, the record of that build, so the key in a project file that
gives no moments atom by atom is not named. The block also names `merge_sites_within_A` where
`geometry.merge_sites_within_A` is set.

The card's `thermodynamics` block (card schema 4) also names `water_equilibrium_pressure_bar`,
the pressure of water vapour that stands for liquid water, and `electronic_mode_corrections`, the
tabulated ZPE − TS per added atom of the screening level. Both have the values the analysis uses:
the defaults (0.035 bar; 0.30 eV per H and 0.05 eV per O) where project.yaml sets none. A change
of either after the first submission shows in the list. A card frozen by an older MechaNet
(schema 1 to 3) has neither: its `thermodynamics` block is compared without them, and
`frozen_card_note` says that such a change cannot be detected.

`electronic_start` is one of the sections compared with the frozen card: a change of
`vasp.restart`, of the factor, of the step limit of the first loop or of a map of starting
moments after the first submission shows in the list, and so does, with `carry`, a change of
whether `02_final` gets the density of `01_loose`, or of the tags that keep it from it. Moments are compared as numbers: 2 and 2.0
are no change. A card frozen by an older MechaNet (schema 1 or 2) has no such block. It is compared in
the sections it has, as before, and the new card says in `frozen_card_note` that a change of
`vasp.restart`, `vasp.carried_moment_factor`, `vasp.magmom_by_id` or `vasp.magmom_default`
cannot be detected for that campaign.

## What to cite

**The software.** [`CITATION.cff`](https://github.com/dhernandezcastillo/mechanet/blob/main/CITATION.cff)
gives the title, author, version and date of MechaNet. Cite the version that ran the study: the
method card names it (`mechanet_version`), and `mechanet --version` prints the one installed.

**The mechanisms.** Every intermediate, step and cycle in `network.json` carries `source_ids`, the
keys of the papers its family follows, and `mechanet show-cycle ID` names them for one cycle on
the line under its title (`Sources: ...`). A discovered cycle adopted with `pathways --adopt`
carries the key of the pathway search it rests on, `govindrajan2020`. These papers motivate a
mechanism; they do not vouch for its energies or its occurrence on your surface.

**The analysis.** Each method is cited on the page that explains it: the computational hydrogen
electrode (Nørskov et al. 2004) in [thermodynamics](../science/thermodynamics.md), Gmax(U)
(Exner 2020, 2023; Razzaq and Exner 2023) in [descriptors](../science/descriptors.md), surface
Pourbaix diagrams (Hansen et al. 2008) in [surface Pourbaix diagrams](../science/pourbaix.md),
and the search for the lowest limiting potential (Govind Rajan and Carter 2020) in
[pathway discovery](../science/pathways.md).

The [literature](../science/literature.md) page gives every reference with what MechaNet takes
from it. Its button downloads those of the families and analyses as `mechanet-literature.bib`,
whose entry keys are the keys of `source_ids`; check each entry against its DOI, since author
lists can be shortened. The method references (shared protons, intermediates discovered in relaxed
structures, pre-screening) follow on that page, without BibTeX.

## Figures for a paper

| Command | Files | What it shows |
|---|---|---|
| `mechanet plot-profile ID --potential U` | `analysis/profile_<ID>_<U>V.png` and `.svg` | The free energy along one cycle at U, with Gmax(U) as an arrow, the potential, largest step and eta_TD in the title, and a panel of local moments when the runs wrote them (`--no-moments` leaves it out) |
| `mechanet pourbaix --plot` | `pourbaix/pourbaix.png` and `.svg` | The most stable computed termination over pH and potential, with the O2/H2O and H+/H2 lines |
| `mechanet pourbaix --figures` | `pourbaix_lines`, `pourbaix_hull` and `pourbaix_levels`; with `--window` also `pourbaix_margins`; `pourbaix_isomers` when a composition has several surfaces; each as `.png` and `.svg` | The surfaces at one pH along the potential ([surface first](surface-first.md#2-read-the-diagram-and-list-the-candidates)) |
| `mechanet report` | `report.md` | No figure: text and tables in Markdown |

PNG files are written at 200 dpi; the SVG holds the same figure as vector graphics, for a journal
that asks for them or for relabelling in a drawing program. `plot-profile --out FILE` writes the
figure in the format of the extension of FILE, `profile.pdf` for example, with the SVG beside it.
The figures need matplotlib (`pip install "mechanet[plots]"`).

A figure shows the last analysis. `plot-profile` reads the tables in `campaign/analysis/`, and
neither the profile nor `pourbaix.png` names the level of its energies (the diagram's title says
only CHE); the titles of the `--figures` do. Draw the figures of a paper from a `thermo` or
`pourbaix` run without `--electronic-only` or `--screening`, whose first printed line names
`CHE_with_partial_Hessian_free_energy`. Every number drawn is also in a table: for a profile in
`cycles.csv`, `edges.csv` and `thermodynamics.json` (`cumulative_deltaG_eV` of the cycle), for a
diagram in `pourbaix.json`, `pourbaix.csv` and `pourbaix_1d.csv`.

**Choosing the potential.** A profile can be drawn only at a potential that the last `thermo`
run analysed, on its scale, so add the ones you want to `--potentials` first:

```bash
mechanet thermo --potentials 1.23,1.55          # illustrative values
mechanet plot-profile aem_m0038_AEM --potential 1.55
```

At the equilibrium potential (1.23 V vs RHE for OER, with the 4.92 eV convention) the profile
shows how far each step is from running downhill; at the limiting potential of the cycle
(`limiting_potential_V` in `cycles.csv`) every step runs downhill and the one that sets it is at
zero; at the potential of a measurement, Gmax(U) is the largest climb the cycle still has to make
([descriptors](../science/descriptors.md)). On the RHE scale, the default for OER, an OER profile
does not depend on pH. A Pourbaix diagram covers pH 0 to 14 and −0.5 to 2.5 V vs SHE;
`--pH lo:hi`, `--potential lo:hi` and `--scale RHE` change that.

Related: [literature](../science/literature.md) · [reproducibility](reproducibility.md) · [analysis](analysis.md)
