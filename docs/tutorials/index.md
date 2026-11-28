# Tutorials

Eight tutorials take you from a slab file to free-energy diagrams, limiting potentials and
surface Pourbaix diagrams. Tutorials 1, 2, 5, 7 and 8 run on any computer; 3 needs an HPC system
with SLURM and VASP. Tutorials 4 and 6 read the results of a campaign: they show a demo campaign of
RuO2(110) whose energies are made up and say so ("illustrative numbers"), so you can follow them
before your own results exist.

:::::{grid} 1 1 2 2
:gutter: 3

::::{grid-item-card} 1. Your first OER network
:link: first-network
:link-type: doc

An example slab, `init`, the site map, `generate`, `plan`, and reading the cycles.

:::{card-footer}
{bdg-success}`any computer`
:::
::::

::::{grid-item-card} 2. Bring your own slab
:link: own-slab
:link-type: doc

Building a slab, checking what `init` detected, fixing sites and regions, the scope and the
DFT inputs.

:::{card-footer}
{bdg-success}`any computer`
:::
::::

::::{grid-item-card} 3. Running on your HPC system
:link: cluster
:link-type: doc

A cluster profile from your job script, molecular references, the pilot, the full campaign,
following it, and the frequencies.

:::{card-footer}
{bdg-info}`SLURM, VASP and its PAW files`
:::
::::

::::{grid-item-card} 4. From energies to answers
:link: analysis
:link-type: doc

`thermo`, screening, free-energy profiles, magnetic moments, pathway ranking, Pourbaix
diagrams and the report.

:::{card-footer}
{bdg-info}`results of a campaign` {bdg-light}`shown with illustrative numbers`
:::
::::

::::{grid-item-card} 5. Other reactions and your own mechanisms
:link: other-reactions
:link-type: doc

Chlorine evolution, the HER plugin, and writing a mechanism family.

:::{card-footer}
{bdg-success}`any computer`
:::
::::

::::{grid-item-card} 6. Surface first
:link: surface-first
:link-type: doc

A coverage campaign, the surface Pourbaix diagram, the candidate surfaces, and the mechanism
on one of them.

:::{card-footer}
{bdg-info}`results of a coverage campaign` {bdg-light}`shown with illustrative numbers`
:::
::::

::::{grid-item-card} 7. Pre-screening with an ML potential
:link: prescreening
:link-type: doc

Relaxing every start with a fast potential, reading what it checked, and handing the
suggestion to `submit`.

:::{card-footer}
{bdg-success}`any computer`
:::
::::

::::{grid-item-card} 8. Write a reaction plugin
:link: plugin
:link-type: doc

Hydrogen evolution written part by part: a species, the reaction, an adsorbate, a family.

:::{card-footer}
{bdg-success}`any computer`
:::
::::
:::::

```{raw} html
:file: ../_generated/workflow_tutorials.html
```

Each box is one `mechanet` command, in the order you run it; click a box for its reference page.
Only the middle band needs SLURM and VASP.

## Before you start

- Python 3.10 or newer. Install with `pip install "mechanet[plots]"`; the `plots` extra adds
  matplotlib for figures. Until the first release is on PyPI, install it from the repository:
  `pip install "mechanet[plots] @ git+https://github.com/dhernandezcastillo/mechanet.git@v0.2.0a1"`.
- Every command prints a readable summary; add `--json` for scripts. `mechanet COMMAND --help`
  lists the options of a command, and the [command reference](../reference/commands/index.md) lists them all.
- Nothing is ever submitted to SLURM without `--execute`. Every other command is safe to try.

## Example projects

The source archive (and the [repository](https://github.com/dhernandezcastillo/mechanet/tree/main/examples))
has ready-made projects in `examples/`; set `cluster:` in a `project.yaml` and run
`mechanet generate` in its folder.

```{include} ../_generated/examples_table.md
```

The counts are what `mechanet generate` builds from each folder with MechaNet {{ version }}. These
project files predate settings that `mechanet init` writes into a new project
(`orientation_search.hbond_acceptor_variants`, `geometry.coupled_pair_bonded`), and a project
file without them builds the starting structures of earlier versions: a new RuO2(110) project
gets {{ n_starts }} ([Tutorial 1](first-network.md)).

The three slabs `RuO2_110`, `IrO2_110` and `Pt_111` also come with the package:
`mechanet examples NAME` writes one to start a project from. `examples/build_slabs.py`
rebuilds the oxide and metal slabs (pymatgen, ASE) from experimental lattice constants; relax
the bulk with your functional before production.

```{toctree}
:hidden:

first-network
own-slab
cluster
analysis
other-reactions
surface-first
prescreening
plugin
```
