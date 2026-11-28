# Science

How MechaNet thinks: what it builds, what it computes, and what it leaves out. Every page opens
with a short summary and a picture, then gives the exact rules, and names its sources.

```{raw} html
<div class="mn-chain" role="list">
  <a class="mn-chain-step" role="listitem" href="sites.html"><b>Slab and sites</b><span>the reference surface, its reactive sites, its symmetry</span></a>
  <a class="mn-chain-step" role="listitem" href="network.html"><b>Network</b><span>intermediates, steps and cycles from the mechanism families</span></a>
  <a class="mn-chain-step" role="listitem" href="starting-structures.html"><b>Starting structures</b><span>one or more for each intermediate</span></a>
  <a class="mn-chain-step" role="listitem" href="stages.html"><b>DFT</b><span>staged, restartable VASP runs on your HPC system</span></a>
  <a class="mn-chain-step" role="listitem" href="relaxed-structures.html"><b>Reading the results</b><span>what each relaxation became</span></a>
  <a class="mn-chain-step" role="listitem" href="thermodynamics.html"><b>Free energies</b><span>the computational hydrogen electrode</span></a>
  <a class="mn-chain-step" role="listitem" href="descriptors.html"><b>Answers</b><span>limiting potentials, the best route, Pourbaix diagrams</span></a>
</div>
```

::::{grid} 1 2 3 3
:gutter: 2

:::{grid-item-card} The method in brief
:link: overview
:link-type: doc

The whole method on one page.
:::
:::{grid-item-card} Sites
:link: sites
:link-type: doc

The reference surface, its sites and pairs.
:::
:::{grid-item-card} The network
:link: network
:link-type: doc

Intermediates, steps and cycles.
:::
:::{grid-item-card} Mechanism families
:link: families/index
:link-type: doc

Seventeen families, one page each.
:::
:::{grid-item-card} Starting structures
:link: starting-structures
:link-type: doc

Placement, orientation, symmetry.
:::
:::{grid-item-card} Coverage and candidate surfaces
:link: coverage
:link-type: doc

Which surface a mechanism runs on.
:::
:::{grid-item-card} How a structure is computed
:link: stages
:link-type: doc

The VASP stages, continuation and retry.
:::
:::{grid-item-card} Reading a relaxed structure
:link: relaxed-structures
:link-type: doc

Assignment, tautomers, new intermediates.
:::
:::{grid-item-card} Thermodynamics
:link: thermodynamics
:link-type: doc

The computational hydrogen electrode.
:::
:::{grid-item-card} Descriptors
:link: descriptors
:link-type: doc

Limiting potential, Gmax(U), resting states.
:::
:::{grid-item-card} Pathway discovery
:link: pathways
:link-type: doc

Every balanced cycle, ranked.
:::
:::{grid-item-card} Surface Pourbaix diagrams
:link: pourbaix
:link-type: doc

The stable termination over pH and potential.
:::
:::{grid-item-card} Vibrations and magnetic moments
:link: vibrations
:link-type: doc

Partial Hessians, and moments as diagnostics.
:::
:::{grid-item-card} Limits
:link: limits
:link-type: doc

What is not included.
:::
:::{grid-item-card} Literature
:link: literature
:link-type: doc

Every source, with what MechaNet takes from it.
:::
::::

```{toctree}
:hidden:

overview
sites
network
families/index
starting-structures
coverage
stages
relaxed-structures
thermodynamics
descriptors
pathways
pourbaix
vibrations
limits
literature
```
