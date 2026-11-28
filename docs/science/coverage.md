# Coverage and candidate surfaces

:::{admonition} In one paragraph
:class: mn-summary
A mechanism runs on a surface, and which surface a catalyst shows depends on the potential: under
reaction conditions the sites may hold other adsorbates than the slab file shows. So MechaNet can
work in two stages, as is usual in computational electrocatalysis. A coverage campaign computes the
terminations of chosen sites, the surface Pourbaix diagram ranks them over pH and potential, and
the surfaces within a margin of the most stable one each get a mechanism campaign of their own.
:::

```{figure} ../images/surface-lines.png
:alt: The stable surface along the potential, the formation free energies and the distance above the stable surface

The stable surface along the potential and how far the others lie above it, as
`mechanet pourbaix --figures` draws it (illustrative numbers).
```

## The coverage campaign

A {term}`coverage campaign` is a campaign of surfaces only, without steps or cycles, that
`mechanet generate --coverage` builds in `<project>/coverage`. The sites are tried in the states
listed under `scope.coverage` (O and OH, say), with up to `max_changed_sites` sites changed at once
(2 by default; `null` for every combination), and surfaces that a lattice translation maps onto each
other are built once. It is run, followed and checked like any campaign. The
[coverage](families/coverage.md) family builds it.

## The diagram and its candidates

The [surface Pourbaix diagram](pourbaix.md) of the coverage campaign shows the most stable computed
termination at each pH and potential. A {term}`candidate surface` is one that is the most stable
somewhere in a potential window at one pH, or comes within a margin of it somewhere in the window:
0.2 eV per cell by default, about what DFT cannot rank. `mechanet pourbaix --window` lists them in
`candidates.csv`, with each candidate's stable range and lead, or how close it comes, and
`mechanet select --candidates` sends the candidates and the reference surface on to the
frequencies.

## A mechanism on each candidate

`mechanet generate --on ID` builds the mechanism campaign on one candidate, in `<project>/on_ID`.
It starts from that relaxed surface and reuses the finished calculations of the coverage campaign,
but keeps the reference surface as its zero of energy, so every campaign of the project is on one
scale. Usama, Razzaq, Hättig, Steinmann and Exner (*Nat. Commun.* **16**, 6137 (2025)) work this way
for IrO2(110) and carry four surfaces of comparable stability into the mechanistic analysis, not one.

## What the diagram cannot tell

* Only surfaces that were computed can appear. A structure that turned into another surface
  during relaxation counts for the surface it became; one that became a surface the campaign
  does not list is reported by `mechanet review`, which can add it (`--discover`).
* The cell fixes the coverages: with four sites of a kind, a quarter is the smallest step.
* Configurational entropy and the interactions with the electrolyte are not included, as in
  any diagram from the computational hydrogen electrode.
* Surfaces can differ in their magnetic solution; `mechanet select` reports intermediates
  whose variants converged to different ones.

[Surface first](../user-guide/surface-first.md), in the user guide, goes through these steps with the commands
and their options.
