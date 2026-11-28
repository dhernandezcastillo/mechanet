---
html_theme.sidebar_secondary.remove: true
---

# The network: intermediates, steps and cycles

:::{admonition} In one paragraph
:class: mn-summary
MechaNet describes a reaction on a surface as a network. Its nodes are intermediates, each a state
of every reactive site, computed as one whole slab; its edges are steps, balanced reaction equations
between two intermediates; and its catalytic cycles are closed paths of steps that add up to exactly
one turnover of the reaction. The mechanism families write the network, and the same intermediates
usually allow more cycles than the families write.
:::

## Explore the network

The network the default families build on RuO2(110): {{ n_intermediates }} intermediates joined by
{{ n_steps }} steps, which form {{ n_cycles }} catalytic cycles ({{ n_unique }} of them unique by
symmetry). Pick a cycle to light it up, with its steps as `mechanet show-cycle` writes them. Click
an intermediate (a dot), or pick it in the list, to see its label, whether it is computed or a
symmetry image, the cycles through it and, for a computed one, its starting structures in 3D.

```{raw} html
:file: ../_generated/explorer.html
```

{.mn-figcap}
The RuO2(110) example as MechaNet {{ snapshot_version }} builds it, in the layout of the home page:
each intermediate in the column of the proton–electron pairs released in forming it from the
reference surface (the count that sets the slope of its line in a surface Pourbaix diagram); the
order within a column only reduces crossings.
The address of the page keeps what you picked, so a link to it opens the same cycle and
intermediate.

## Intermediates

An {term}`intermediate` is one configuration of the surface, defined by the state of every reactive
site (empty, O, OH, OOH, a vacancy, ...) and computed as one whole-slab calculation: adsorption
energies are never added up. Each has an ID (`n_m0038OH_9b2a79`, or `ref` for the
[reference surface](sites.md)) and a label (`*OH₃₈`). Its energy is the lowest of the structures
accepted for it. An intermediate that a lattice translation of the slab maps onto another is a
{term}`symmetry image`: the two are the same calculation, so only the representative is computed and
the image takes its energy.

## Steps

A {term}`step` turns one intermediate into another and is written as a balanced reaction equation,
for example `*O₃₈ + H₂O → *OOH₃₈ + H⁺ + e⁻`. What it exchanges with the solution and the gas is its
{term}`reservoir vector`; the electrons follow from charge balance. A step is electrochemical when an
electron crosses the interface, so its free energy shifts with the potential, and chemical when none
does. Every step must balance the change of the surface element by element, which `mechanet validate`
checks ([thermodynamics](thermodynamics.md)).

## Catalytic cycles

A {term}`catalytic cycle` is a closed sequence of steps that returns to its first intermediate and
adds up to exactly one turnover: for oxygen evolution, 2 H₂O → O₂ + 4 (H⁺ + e⁻). A cycle that does
not is refused when the campaign is generated. Cycles are shown with the step that releases the
product last, and their IDs read family, site and route (`aem_m0038_AEM`). The cycles the families
write are hypotheses from the literature; [pathway discovery](pathways.md) finds the other balanced
cycles of the same intermediates.

## Names you will read

`mechanet show-cycle` prints a cycle as reaction equations. Here is Exner's bifunctional mechanism
II on RuO2(110), with a bridging O as the proton acceptor:

```{include} ../_generated/show_cycle.md
```

`*OH₃₈` is OH on the open Ru site 38, and `μ-O₁₉` is the O that bridges two Ru atoms at site 19.
Under each step are the IDs of its two intermediates and a note. The same names label the status
page, the free-energy profiles and the report
([reading the labels](../user-guide/following.md#reading-the-labels)).
