# Quick start

:::{admonition} In one paragraph
:class: mn-summary
A first network takes two minutes on any computer, with no HPC system and no DFT. `mechanet examples`
writes the RuO2(110) example slab, `mechanet init` finds its reactive sites and writes a
project, `mechanet generate` builds the network and a starting structure for every
intermediate, `mechanet plan` says what the calculations would cost, and `mechanet show-cycle`
prints one mechanism as reaction equations. For RuO2(110) that is {{ n_intermediates }}
intermediates, {{ n_steps }} steps and {{ n_cycles }} catalytic cycles, with {{ n_starts }}
starting structures.
:::

```{raw} html
:file: ../_generated/hero_network.svg
```

{.mn-figcap}
The network these commands build for RuO2(110): {{ n_intermediates }} intermediates joined by
{{ n_steps }} steps. In orange, one adsorbate-evolution cycle.
[Explore the network](../science/network.md#explore-the-network): pick a cycle, open an
intermediate.

## The commands

```bash
$ mechanet examples RuO2_110              # the example slab, 48 atoms
$ mechanet init RuO2_110.vasp ruo2 --yes  # sites; accept every proposal
$ cd ruo2
$ mechanet generate                       # network and starting structures
$ mechanet plan                           # what it would cost
$ mechanet cycles                         # every cycle, by ID
```

None of them submits anything, and each prints what it did. Inside the project folder, a
command finds the project and its campaign by itself.

## 1. An example slab

`mechanet examples` lists the three slabs that come with MechaNet: RuO2(110), IrO2(110) and
Pt(111). `mechanet examples RuO2_110` writes `RuO2_110.vasp` into the folder you are in:
RuO2(110), 2×1, 48 atoms, the usual benchmark of oxygen evolution on an oxide. With a slab of
your own, start at the next step with its file, in any format ASE reads
([Tutorial 2](../tutorials/own-slab.md)).

## 2. A project

`mechanet init` inspects the slab: the vacuum and the active side, the fixed region, the
reactive sites, their symmetry and the pairs of sites. It reports what it found and asks only
what the structure cannot answer; `--yes` accepts every proposal. For RuO2(110) it proposes
four sites, two bridging O and two open Ru, and the seven mechanism families that oxygen
evolution builds by default. It writes the project folder `ruo2`:

- `project.yaml`, which records every decision of the study;
- `slab/`, with the slab, the inspection report and the site map;
- `inputs/`, with the INCAR templates, KPOINTS and a template of the molecular references.

Open `ruo2/slab/site_map.html` in a browser to check the sites:

```{figure} ../images/site-map-ruo2.png
:alt: Site map of RuO2(110): two bridging O ringed in orange, two open Ru sites ringed in green
:width: 460px

The site map of the example: two bridging O and two open Ru sites.
<a href="../site-map-ruo2.html">Open the interactive site map</a> to try it here.
```

[Setting up a project](../user-guide/setting-up.md) explains what to check, and how to correct
a site.

## 3. The network

`mechanet generate` writes every intermediate, step and catalytic cycle that the mechanism
families of the project propose on these sites, and a starting structure for every
intermediate: {{ n_intermediates }} intermediates, {{ n_steps }} steps and {{ n_cycles }}
catalytic cycles ({{ n_unique }} of them unique by symmetry), with {{ n_starts }} starting
structures ready for VASP, in `ruo2/campaign`. These numbers come from a build of the example
with MechaNet {{ snapshot_version }}. No DFT runs: `generate` only writes files.

## 4. The cost

`mechanet plan` counts what the campaign would compute: the intermediates, the cycles of each
family, the starting structures, the relaxation jobs and an estimate of the frequency
displacements, and the node-hours once a pilot has run on the HPC system. It also writes the
method card, `campaign/method_card.json`, the settings and versions a paper needs
([Writing it up](../user-guide/writing-it-up.md#the-method-card)). If the campaign is larger
than your question, [Choosing the scope](../user-guide/scope.md) shows what each scope costs.

## 5. One mechanism

`mechanet cycles` lists every cycle by its ID, with its family, its reaction and its number of
steps. `mechanet show-cycle ID` prints one as reaction equations, with the step that releases
O₂ last. Here is Exner's bifunctional mechanism II, with a bridging O as the proton acceptor:

```{include} ../_generated/show_cycle.md
```

`*OH₃₈` is OH on the open Ru site 38, and `μ-O₁₉` is the O that bridges two Ru atoms at
site 19. The line under the title names the papers the mechanism comes from, and under each
step are the IDs of its two intermediates and a note.
[Reading the labels](../user-guide/following.md#reading-the-labels) explains the names.

## A study, step by step

A study runs in twelve steps, from `mechanet init` to `mechanet report`; only the steps that
run the calculations need SLURM and VASP.
[The phases of a study](../user-guide/index.md#the-phases-of-a-study) lists them, with what
each does and the page that explains it.

## Where next

[Tutorial 1](../tutorials/first-network.md) goes through these commands one by one, and
[What you can study](what-you-can-study.md) says which reactions, mechanisms and slabs
MechaNet handles.

::::{grid} 1 2 2 2
:gutter: 3

:::{grid-item-card} {octicon}`mortar-board` Tutorials
:link: ../tutorials/index
:link-type: doc

From an example slab to free energies, Pourbaix diagrams and your own mechanisms.
:::

:::{grid-item-card} {octicon}`pulse` Following a campaign
:link: ../user-guide/following
:link-type: doc

What is finished, running or waiting for you, per structure and per mechanism.
:::

:::{grid-item-card} {octicon}`gear` project.yaml reference
:link: ../reference/project-yaml
:link-type: doc

Every setting of a project, with its default.
:::

:::{grid-item-card} {octicon}`comment` Messages
:link: ../reference/messages
:link-type: doc

Common messages and what to do about them.
:::
::::
