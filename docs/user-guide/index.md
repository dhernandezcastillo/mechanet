---
html_theme.sidebar_secondary.remove: true
---

# User guide

Doing a study, phase by phase: what to run, what to check, what to decide. Short
[recipes](recipes/index.md) answer single questions.

## The phases of a study

Each command is `mechanet COMMAND`. Those that submit jobs or delete files do so only with
`--execute`: without it they show what they would do (a preview of `submit` still prepares the
states and writes their job scripts).

::::{container} mn-nowrap-code

| Step | Command | What happens |
|---|---|---|
| 1 | `init SLAB` | Finds the vacuum axis, active side, fixed region, reactive sites, symmetry and site pairs; proposes the partial-Hessian region, PAW datasets, starting moments and (for oxides) Hubbard U values; writes the project, the DFT inputs and the site map. [Setting up a project](setting-up.md), [DFT inputs](dft-inputs.md) |
| 2 | `generate` | Builds the network from the mechanism families of the scope, places every adsorbate without clashes, merges lattice-translation images of intermediates, skips starts that are rotations or mirror images of each other, and writes the starting structures. No DFT. [Building the network](building.md) |
| 3 | `plan`, `cycles`, `show-cycle` | Counts intermediates, cycles, structures and calculations, with node-hours once the pilot has run. [Choosing the scope](scope.md#see-the-cost-before-any-dft) |
| 4 | `prescreen --calculator mace-mp` (optional) | Relaxes every start with an ML potential, checks it as a DFT result would be checked, and lists the starts worth DFT, for `submit --states @campaign/prescreen/suggested_states.txt`. Nothing in the campaign changes. [Pre-screening](prescreening.md) |
| 5 | `submit --pilot` | The reference surface, one start per adsorbate and the most crowded start: checks your protocol and measures timings. [Running on an HPC system](cluster.md), [tutorial 3](../tutorials/cluster.md#5-run-the-pilot) |
| 6 | `submit`, then `status` | Every structure through `02_final`; repeat it whenever you like, and jobs stopped at the time limit continue. `status` shows where everything stands. [Following a campaign](following.md) |
| 7 | `collect`, `review`, `select` | Parses and checks every run and assigns each relaxed structure to the intermediate it became; `review` lists the finished structures that changed during the relaxation and records your decisions; `select` picks the variants that continue to frequencies. [Checking results](checking-results.md) |
| 8 | `submit --selected --through freq` | The single point and the partial Hessian, by restartable finite displacements. [Frequencies](frequencies.md) |
| 9 | `thermo` | Free energies of every intermediate, step and cycle; limiting potentials, overpotentials, Gmax(U), resting states, and the magnetic moments along each cycle. [Analysis](analysis.md#free-energies-thermo) |
| 10 | `pathways --rank` | Every balanced cycle of the network, written down or not, ranked: the route of lowest limiting potential. [Analysis](analysis.md#every-cycle-pathways) |
| 11 | `pourbaix --plot` | The most stable computed termination over pH and potential. [Analysis](analysis.md#surfaces-pourbaix), [surface first](surface-first.md) |
| 12 | `report` | `report.md` with the network, the progress and every analysis so far. [Analysis](analysis.md#the-report) |

::::

Every command prints a readable summary, or JSON with `--json`, and finds the project and its
campaign by itself when you run it inside the project folder.

## The pages

::::{grid} 1 2 3 3
:gutter: 2

:::{grid-item-card} Setting up a project
:link: setting-up
:link-type: doc

`init`, the site map, correcting sites and regions.
:::
:::{grid-item-card} Choosing the scope
:link: scope
:link-type: doc

Which families and pairs, and what they cost.
:::
:::{grid-item-card} DFT inputs
:link: dft-inputs
:link-type: doc

INCAR templates, Hubbard U, starting moments, PAW datasets.
:::
:::{grid-item-card} Building the network
:link: building
:link-type: doc

`generate`, `plan`, `cycles`, `show-cycle`, `validate`.
:::
:::{grid-item-card} Pre-screening
:link: prescreening
:link-type: doc

An ML potential before DFT, and what it may drop.
:::
:::{grid-item-card} Running on an HPC system
:link: cluster
:link-type: doc

Cluster profiles, the pilot, `submit`, the job cap and the refill.
:::
:::{grid-item-card} Following a campaign
:link: following
:link-type: doc

The status page and the terminal view.
:::
:::{grid-item-card} When runs stop
:link: when-runs-stop
:link-type: doc

Time limits, continue or retry.
:::
:::{grid-item-card} Checking results
:link: checking-results
:link-type: doc

`collect`, `review` and your decisions.
:::
:::{grid-item-card} Frequencies
:link: frequencies
:link-type: doc

`select`, and the partial Hessian by restartable displacements.
:::
:::{grid-item-card} Analysis
:link: analysis
:link-type: doc

Free energies, one cycle, every cycle, Pourbaix diagrams, the report.
:::
:::{grid-item-card} Surface first
:link: surface-first
:link-type: doc

Coverage, the surface Pourbaix diagram, then the mechanism.
:::
:::{grid-item-card} Writing it up
:link: writing-it-up
:link-type: doc

The method card, what to cite, figures for a paper.
:::
:::{grid-item-card} Reproducibility
:link: reproducibility
:link-type: doc

What MechaNet records, and what to keep.
:::
:::{grid-item-card} Cleaning up
:link: cleaning-up
:link-type: doc

Restart files that nothing needs any more.
:::
:::{grid-item-card} Recipes
:link: recipes/index
:link-type: doc

Short answers to single tasks.
:::
::::

```{toctree}
:hidden:

setting-up
scope
dft-inputs
building
prescreening
cluster
following
when-runs-stop
checking-results
frequencies
analysis
surface-first
writing-it-up
reproducibility
cleaning-up
recipes/index
```
