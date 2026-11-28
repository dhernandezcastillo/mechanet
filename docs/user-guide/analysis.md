# Analysis

:::{admonition} In one paragraph
:class: mn-summary
Once runs have finished, MechaNet turns them into free energies and answers without new DFT:
`collect` checks every run, `thermo` computes the free energies and the descriptors of every
cycle, `show-cycle` and `plot-profile` look at one cycle, `pathways --rank` searches every cycle
the steps allow, `pourbaix` compares the computed terminations, and `report` puts it all on one
page. Potential, pH and temperature are options of the analysis, so trying another costs no
calculation. The [Science](../science/index.md) pages explain what the numbers mean.
:::

## The commands in order

```bash
mechanet collect                     # which runs count
mechanet thermo --electronic-only    # screening, before the frequencies
mechanet thermo                      # free energies, once 05_freq has run
mechanet show-cycle aem_m0038_AEM
mechanet plot-profile aem_m0038_AEM --potential 1.23
mechanet pathways --rank
mechanet pourbaix --plot
mechanet report
```

Run them in the project folder, or give the campaign folder as an argument, and again whenever
more calculations finish. [Tutorial 4](../tutorials/analysis.md) shows their output.

## Collect: which runs count

`collect` decides, run by run, whether an energy may be used: files unchanged since the run,
relaxation converged, relaxed structure still the intermediate it was built for. Its summary
says how many relaxations, electronic energies and free energies are valid, how many structures
relaxed into another intermediate, and how many finished structures gave no energy to their own
intermediate: those go to `mechanet review` ([checking results](checking-results.md)).
`states.csv` gives the reasons for each run (`final_exclusion_reasons`,
`electronic_exclusion_reasons`, `frequency_exclusion_reasons`) and its `warnings`. `thermo` and
`pourbaix` collect by themselves first.

## Free energies: thermo

`mechanet thermo --electronic-only` is the screening level: electronic energies plus tabulated
zero-point and entropy terms for the atoms an intermediate adds (0.30 eV per H and 0.05 eV per
O, `thermodynamics.electronic_mode_corrections`). It shows which cycles matter and which
structures deserve frequencies; it is not a result to publish
([screening without frequencies](../science/descriptors.md#screening-without-frequencies)).
Once `05_freq` has run, `mechanet thermo` uses your partial Hessians. The first line of the
output names the level: `CHE_screening_...` or `CHE_with_partial_Hessian_free_energy`.

The options change the conditions, not the calculations:

| Option | What it sets (default) |
|---|---|
| `--potentials 1.23,1.50` | Potentials (`thermodynamics.potentials_V`; for OER 1.23, 1.43, 1.53 and 1.63 V) |
| `--scale`, `--pH` | `RHE` or `SHE` (`thermodynamics.potential_scale`: RHE for OER, SHE for CER), and pH (0) |
| `--activity Cl-=0.5` | Activity of a dissolved species; repeat for several |
| `--temperature` | Temperature (298.15 K) |
| `--water-pressure BAR` | The vapour pressure that stands for liquid water (`thermodynamics.water_equilibrium_pressure_bar`, 0.035 bar at 298.15 K); give it with `--temperature` |
| `--cutoff`, `--imaginary-tolerance` | Floor for soft modes (100 cm⁻¹); imaginary modes up to the tolerance (80 cm⁻¹) are raised to the floor and flagged, larger ones exclude the structure |
| `--energy-source final` | Refine protocol, with `--electronic-only`: screen the `02_final` energies before `04_static` has run |
| `--references FILE` | Another references file, to compare protocols |
| `--out DIR` | The tables go to DIR instead of `campaign/analysis`; `plot-profile` and `report` read them with `--analysis DIR` |

Then read how many intermediates have an energy and how many cycles are complete; every
`WARNING` (references not verified, intermediates computed with different settings); per
potential, the cycles of lowest Gmax and lowest eta_TD; and the lines on uphill chemical steps,
the spin check and shared protons. `cycles.csv` has one row per cycle and potential, `edges.csv`
one per step and potential, `thermodynamics.json` everything with references, settings and
warnings ([descriptors](../science/descriptors.md), [thermodynamics](../science/thermodynamics.md)).
Each run replaces the tables in `campaign/analysis/`, which `plot-profile` and `report` read: end
with the run you want to show, or keep other conditions apart with `--out DIR` and give
`plot-profile` and `report` the option `--analysis DIR`.

## One cycle

`mechanet show-cycle ID` prints the steps as reaction equations, each marked electrochemical or
chemical, with the IDs of the intermediates and the papers behind the family; after `thermo` it
adds the local moments with the spin check, and the shared protons. It writes no file, and also
shows a cycle that `pathways` found but did not adopt. `mechanet plot-profile ID --potential U`
draws the profile from the last `thermo` run: U must be one of its potentials, and every step
needs an energy ([figures for a paper](writing-it-up.md#figures-for-a-paper)).

## Every cycle: pathways

`mechanet pathways --rank` finds the route of lowest limiting potential over every balanced
cycle the steps allow, written by a family or not; the line per reaction gives the potential,
the cycle, and `curated` when a family wrote it. Its free energies go to
`campaign/pathways/analysis/`, leaving those of `thermo` alone. `--adopt best` copies the best
route into `network.json` when no family wrote it; run `thermo` again to analyse and draw it.
`--max-length` (6 steps) and `--max-sites` (2) bound the cycles it lists, not the search for the
lowest limiting potential ([pathway discovery](../science/pathways.md)).

## Surfaces: pourbaix

`mechanet pourbaix` covers pH 0 to 14 and −0.5 to 2.5 V vs SHE unless `--pH`, `--potential` and
`--scale` say otherwise. Read the share of the window each termination holds, the transitions at
pH 0, 7 and 14 (`--at-pH`), and the terminations left out because they give the product off
without electron transfer. `--electronic-only` and `--screening` use the screening level;
`--screening` always takes the `02_final` energies, which exist before `04_static` has run.
`--window` and `--figures` list and draw candidate surfaces for a mechanism
([surface first](surface-first.md#2-read-the-diagram-and-list-the-candidates),
[surface Pourbaix diagrams](../science/pourbaix.md)).

## The report

`mechanet report` writes `report.md`: the network, the progress of the calculations and the last
results of `thermo`, `pathways --rank` and `pourbaix`, with the level of the `thermo` run and its
warnings. It computes nothing: run it last. `mechanet report --analysis DIR` reports the free
energies of a `thermo --out DIR` run instead and writes `DIR/report.md`, so the campaign's own
`report.md` stays as it was.

## Files

| Command | Writes, in the campaign folder |
|---|---|
| `collect` | `analysis/`: `states.csv`, `states.json`, `magnetic_moments.csv`, `frequencies.csv`, `qc.json` |
| `thermo` | The same, and `nodes.csv`, `edges.csv`, `cycles.csv`, `cycle_moments.csv`, `resting_states.csv`, `thermodynamics.json`, `network_validation.json` |
| `plot-profile` | `analysis/profile_<cycle>_<U>V.png` and `.svg` (in the `--analysis` folder when given) |
| `pathways` | `pathways/`: `pathways.json`, `pathways.csv`; with `--rank`, `ranking.json` and `analysis/`; `--adopt` changes `network.json` |
| `pourbaix` | `pourbaix/`: `pourbaix.json`, `pourbaix.csv`, `pourbaix_1d.csv`; `pourbaix.png` and `.svg` with `--plot`; `candidates.csv` and `compositions.csv` with `--window`; more figures with `--figures` |
| `report` | `report.md` (`DIR/report.md` with `--analysis DIR`) |

Related: [Tutorial 4](../tutorials/analysis.md) · [checking results](checking-results.md) · [files and folders](../reference/files.md)
