---
html_theme.sidebar_secondary.remove: true
---

# MechaNet

:::::{container} mn-hero
::::{container} mn-hero-text
{.mn-lede}
Automated construction and first-principles evaluation of mechanistic networks in electrocatalysis

MechaNet is an open-source Python framework for the automated construction and first-principles
evaluation of mechanistic networks in heterogeneous electrocatalysis. Given a surface model, it
identifies the reactive sites and, from a surface Pourbaix diagram of their terminations, the
surfaces that are stable under the operating conditions. On each of these it enumerates the
intermediates, elementary steps and catalytic cycles of the mechanisms proposed in the literature
for the reaction (the oxygen and chlorine evolution reactions are included; others are added as
plugins) and generates the adsorbate configurations of every intermediate. These are computed with
VASP in a staged, restartable workflow on high-performance computing systems, and the free
energies are analysed within the computational hydrogen electrode framework: resting states,
limiting potentials, the descriptor Gmax(U) and the pathway of lowest overpotential across the
network.

:::{container} mn-buttons
```{button-ref} get-started/index
:ref-type: doc
:color: primary

Get started
```
```{button-ref} tutorials/index
:ref-type: doc
:color: primary
:outline:

Tutorials
```
```{button-ref} about/index
:ref-type: doc
:color: primary
:outline:

What's new in {{ version }}
```
:::
::::
::::{container} mn-hero-art
```{raw} html
:file: _generated/hero_door.html
```
The network MechaNet builds for RuO2(110): {{ n_intermediates }} intermediates joined by
{{ n_steps }} steps. Each intermediate stands in the column of the proton–electron pairs released
in forming it from the reference surface, so an electrochemical step moves one column and a
chemical step stays in its column. In orange, adsorbate evolution on Ru site 38.
[Explore the network](science/network.md#explore-the-network): pick a cycle, open an intermediate.
::::
:::::

## What you get

::::{grid} 1 2 2 4
:gutter: 3

:::{grid-item-card} The sites of your slab
:img-top: images/gallery-sites.png
:img-alt: Site map of RuO2(110): two bridging O ringed in orange, two open Ru sites ringed in green
:link: tutorials/first-network
:link-type: doc

`mechanet init` finds the vacuum, the active side, the fixed atoms and the reactive sites, and
draws them before anything is computed.
:::

:::{grid-item-card} Every calculation at a glance
:img-top: images/gallery-status.png
:img-alt: Status grid of a RuO2(110) campaign: rows of site pairs, columns of mechanisms, one coloured square per structure
:link: user-guide/following
:link-type: doc

`mechanet status` shows each site and mechanism of a running campaign, with one square per
structure: finished, running, queued, or waiting for you.
:::

:::{grid-item-card} Free-energy profiles
:img-top: images/gallery-profile.png
:img-alt: Free-energy profile of the adsorbate-evolution cycle on RuO2(110) at 1.23 V, with illustrative numbers
:link: tutorials/analysis
:link-type: doc

Free energies, limiting potentials and Gmax(U) for every cycle, and the local magnetic moments
of the active site along the way.
:::

:::{grid-item-card} Surface Pourbaix diagrams
:img-top: images/gallery-pourbaix.png
:img-alt: Surface Pourbaix diagram of the computed terminations of RuO2(110), with illustrative numbers
:link: tutorials/analysis
:link-type: doc

The most stable computed termination over pH and potential, with exact phase boundaries.
:::
::::

## How a study runs

```{raw} html
:file: _generated/workflow_home.html
```

Each box is one `mechanet` command, in the order you run it; click a box for its reference page.
Only the middle band needs SLURM and VASP, and nothing is submitted until you add `--execute`. The
[tutorials](tutorials/index.md) go through the bands one at a time.

## Mechanisms written as chemistry

Every intermediate, step and cycle has a readable name. `mechanet show-cycle` prints a cycle as
reaction equations, with the step that releases O₂ last. Here is Exner's bifunctional mechanism
II on RuO2(110), with a bridging O as the proton acceptor:

```{include} _generated/show_cycle.md
```

`*OH₃₈` is OH on the open Ru site 38, and `μ-O₁₉` is the O that bridges two Ru atoms at site 19.
Under each step are the IDs of its two intermediates and a note. The same names label the status
page, the free-energy profiles and the report;
[Reading the labels](user-guide/following.md#reading-the-labels) explains them.

## Where to start

::::{grid} 1 2 2 4
:gutter: 3

:::{grid-item-card} {octicon}`rocket` Try it on any computer
:link: get-started/index
:link-type: doc

A network in two minutes, no HPC system needed.
:::

:::{grid-item-card} {octicon}`server` Run a study
:link: user-guide/index
:link-type: doc

On your HPC system, phase by phase.
:::

:::{grid-item-card} {octicon}`beaker` Judge the science
:link: science/index
:link-type: doc

What is computed, what is assumed, and its sources.
:::

:::{grid-item-card} {octicon}`plug` Extend it
:link: extend/index
:link-type: doc

Your reaction, mechanism or ML potential, as a plugin.
:::
::::

## What it does not do

MechaNet computes thermodynamics under the computational hydrogen electrode. It does not compute
activation barriers, rates or constant-potential energetics, and a favourable descriptor does not
prove a mechanism. Placements and water arrangements are sampled, not exhausted, and every
structure starts from the same magnetic moments: MechaNet reports when intermediates end in
different magnetic solutions but does not search for them. On metal surfaces adsorbates sit on
top sites only. [The method in brief](science/overview.md) states what each number means and what is
left out.

## Citing

If MechaNet helps your work, please cite the software and the papers behind the mechanisms and
descriptors you use: [Citing MechaNet](about/citing.md) gives both.

```{toctree}
:hidden:

get-started/index
tutorials/index
user-guide/index
science/index
reference/index
extend/index
about/index
```
