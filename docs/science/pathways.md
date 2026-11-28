# Pathway discovery

:::{admonition} In one paragraph
:class: mn-summary
The families write the mechanisms the literature proposes; `mechanet pathways` finds every other
balanced cycle that the same intermediates allow. It proposes the elementary steps no family wrote,
enumerates the cycles up to a length, and with `--rank` finds the route of lowest limiting potential
over all of them, at no extra DFT cost.
:::

```{raw} html
:file: ../_generated/hero_network.svg
```

{.mn-figcap}
The intermediates and steps of RuO2(110): the families write one cycle at a time, pathway discovery searches all the cycles they allow.

`mechanet pathways` turns the network into a directed multigraph (networkx; one edge per
step, keyed by its ID) and searches it:

1. **Elementary steps** between existing intermediates are proposed when they are local
   (one site, or two sites that form a pair), when at most one site changes its heavy atoms
   (the partner of a two-site step may only gain or lose one proton, or both sites couple,
   decouple or release the product together), and when the step's reservoir vector is one
   of the reaction's elementary vectors (one PCET, water attack or adsorption, an internal
   transfer, a product release, a Cl⁻ adsorption; `Reaction.elementary`), or a Walden step
   on one site that holds the product whole (`Reaction.walden`, [Walden mechanisms](families/walden.md)). A step that gives
   off the product is a release whatever the sites do, so the HER Tafel step 2 \*H → 2 \* + H2
   is proposed. Only steps in the reaction's direction are proposed unless `--allow-reverse`.
2. **Cycles.** A turnover moves the reaction's *marker* (`Reaction.release`: O2 given off in
   OER, Cl2 in CER, H2 in HER; O2 taken up in ORR) exactly once, so a depth-first search runs
   from the end of each marker step back to its start, over steps of the reaction's species
   that never move the marker backwards. Every closed walk found is kept only if it sums to
   exactly one turnover; for OER, CER, HER and ORR every such walk does, because their
   species admit a single balanced combination. The search prunes branches that move more
   electrons than a turnover (when every step runs in the reaction's direction) or touch
   more than `--max-sites` sites, and stops at `--max-length` steps or `--max-cycles` cycles
   (reported as truncated). Cycles mapped onto each other by a lattice translation form one
   class.
3. **Ranking.** With energies, every cycle is evaluated at each potential (the descriptors
   of [descriptors](descriptors.md)), and the cycles of each reaction are ranked against that reaction's own U_eq; the
   lists show one cycle per translation class. For every reaction of the network the lowest
   limiting potential is found exactly, without enumeration (so also when `--max-length` or
   `--max-sites` enumerate nothing), over every cycle of any length formed by the steps whose
   two ends have energies (curated and proposed steps; a step to an intermediate without an
   energy cannot take part, and the output says how many steps had energies). A cycle runs
   downhill at U when all its steps do ([descriptors](descriptors.md)); sweeping U over the thresholds of the steps in
   the reaction's direction, the first U at which a marker step u → v is closed by a
   downhill path v → u is the minimum (a bottleneck-path formulation of the
   minimum-overpotential search of Govind Rajan and Carter 2020). Without steps against
   the reaction's direction the thresholds are bisected; with them (`--allow-reverse`)
   they are scanned in increasing order, because such a step stops being downhill as U
   grows. A step without electron transfer that is uphill takes no part, by however little
   it is uphill, so the minimum leaves out every cycle through one. What that leaves out is
   said next to it: the smallest allowance for such steps (the free energy of an uphill
   chemical step of the network) at which a cycle with a lower potential exists, found by
   bisection over the same search, with that cycle and its step. Nothing is ranked by it. It
   is not searched when steps against the reaction's direction take part (the scan would be
   repeated about ten times); the output says so, and the rows of `ranking.json` still give
   the uphill chemical step of every enumerated cycle.
   The best route is reported under its own ID when it is a curated cycle (by the
   representative of its translation class) or an enumerated one, and recorded as a new
   `discovered_*` cycle only otherwise; `--adopt` never copies a cycle that `network.json`
   already holds. For a reaction whose species admit several balanced combinations (for
   example 2e⁻ and 4e⁻ ORR with H2O2 as a species), a closed walk need not be one turnover:
   the sweep is skipped, the output says so, and the best *enumerated* cycle is reported.
   The ranking computes its own free energies in `pathways/analysis/` and leaves the results
   of `mechanet thermo` in `analysis/` alone.
   The test suite checks the sweep against brute-force enumeration, with and without steps
   against the reaction's direction.

Discovered cycles reuse computed intermediates, so they cost no DFT. They combine steps
from different families or proposed automatically; they are hypotheses with the same
status as the curated ones (evidence scope recorded in `network.json` after `--adopt`).
