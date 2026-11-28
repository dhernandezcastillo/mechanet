# The reference surface and its sites

:::{admonition} In one paragraph
:class: mn-summary
MechaNet starts from the slab you give it, the reference surface of every intermediate. It finds
the vacuum, the active side, which elements are metals, ligands or spectators, and the reactive
sites: oxygens on one or two metals (terminal and bridging ligand sites) and metals that miss a
ligand (open metal sites). It also finds the lattice translations under which two sites are the
same, so that each intermediate is computed once.
:::

```{figure} ../images/site-map-ruo2.png
:alt: Site map of RuO2(110): two bridging O ringed in orange, two open Ru sites ringed in green

The site map `mechanet init` draws for RuO2(110): two bridging O and two open Ru sites.
<a href="../site-map-ruo2.html">Open the interactive site map</a>, the page `init` writes, with the
side view and the table of sites; hover an atom for its ID.
```

The slab you supply is the common reference ("native" surface) of every intermediate.
`mechanet inspect` / `init` analyse it:

* **Vacuum axis and normal.** The largest periodic gap along each lattice vector, after
  small unbound molecules (waters, intercalants) are set aside; the normal is the cross
  product of the two in-plane vectors, so skewed cells are handled exactly, also when the
  vacuum lies along *a* or *b* and the normal is off the Cartesian axes.
* **Active side.** Opposite the fixed atoms; without constraints the +axis side is assumed
  and `init` asks.
* **Element roles.** Metals carry ligands and form sites; O, N, S and halides are ligands;
  alkali and alkaline-earth cations are spectators. Roles can be overridden per element
  (`slab.roles`), for example framework Mg in an MgAl LDH.
* **Ligand sites.** Exposed O groups bound to one metal (*terminal*) or two (*bridge*),
  with their protonation (O, OH, H2O). μ3 and lattice O are reported but not proposed;
  add them explicitly to make them reactive.
* **Open metal sites.** Exposed metals coordinated below the slab interior (the bulk-like
  coordination of each element is taken from interior atoms, or from the host lattice for a
  dopant). The site sits along the direction of the missing ligand. On metal surfaces every
  exposed atom below bulk coordination is a top site. A thin slab (fewer than three layers
  and at most `interior_min_thickness_A`, 2.5 Å, thick) has no interior; stepped surfaces,
  whose atomic planes merge into one layer, keep theirs. When no interior atom of an element
  can serve as the reference (a 2D sheet, or a single-atom catalyst such as Fe–N4 in
  graphene), an exposed metal whose axial position is free and on the surface (no atom
  within `open_site_clearance_A`, 1.2 Å, of the probe position, and no heavy atom within
  `open_site_probe_radius_A`, 2.2 Å, laterally that is higher than the probe less 0.2 Å) is
  an open metal site; a buried dopant is not. Where the ligands nearly cancel (four in a
  plane), the site points along the surface normal.
* **Symmetry.** Lattice translations that map the slab, its constraints, the
  partial-Hessian mask and any explicit initial moments onto themselves (tolerance
  `geometry.symmetry_tolerance_A`, 0.005 Å). A node and its translation image are the same
  calculation: one representative is computed and the image inherits its energy
  (`computed_by`). This assumes both converge to the same electronic solution; an explicit
  `vasp.magmom_by_id` that breaks the translation disables the reduction. Rotations and
  mirrors of the slab are used only to avoid repeating a start of one intermediate
  ([starting structures](starting-structures.md)).
  A shift that is a translation of the atoms, or nearly one (every atom within 0.5 Å of an
  atom of its element), and that is not used is named by `mechanet inspect` and
  `mechanet generate` with the reason: atoms beyond the tolerance (with the largest distance,
  which is the tolerance that would use it), a fixed atom whose image is free, or starting
  moments that differ between an atom and its image (`translation_symmetry.not_used` of
  `build_report.json`). The intermediates on the sites it relates are then computed one by
  one, so a slab that lost a translation in the last decimals of a relaxation, or moments
  given atom by atom, can double a campaign: the line says so before anything runs.
  The translations that are used are a closed set: any two of them combine into one of
  them. Within a tolerance that does not follow by itself. Two translations can each keep
  every atom within `symmetry_tolerance_A` while the one they combine into does not (the
  deviations add up), and used together they would merge an intermediate into one that is
  itself merged into a third, which nothing computes. So the translations are taken in the
  order in which they are found, and one is used when everything it combines into with
  those already used fits the slab as well. One that fits by itself and is left out for
  this is named like the others (reason `closure`, with the translation it would combine
  into and the tolerance that would let that one fit; fewer intermediates are merged until
  then). A slab whose translations are a closed set already, which is the rule, keeps them
  all; a slab with a single translation always does.
  With `geometry.symmetry_moment_tolerance_muB` (0.05 μB, written by `mechanet init`)
  starting moments given atom by atom count as the same when they are no further apart than
  that, for these translations and for the rotations and mirrors of
  [starting structures](starting-structures.md): moments copied from
  a finished run differ in their last decimals between equivalent atoms, far less than two
  magnetic states of an atom do. A translation passes when every atom and its image start
  the same; only atoms that it maps onto each other are compared. The closed set holds here
  too, since "no further apart than" holds for two moments and need not hold for three: one
  that passes is used when everything it combines into with those already used passes as
  well, so that under the ones that are used an atom and all its images start within the
  tolerance of each other. Where more than one closed set would do, the order decides: on a
  3×3 cell whose moments rise in small steps along both cell vectors, the translations
  along one vector are used and those along the other are named. A translation that is used
  although moments differ is reported with the largest difference
  (`max_moment_difference_muB`). A project file without the key compares for identity, as
  before.
* **Partial-Hessian region.** The reactive ligand atoms and their H, plus every added atom,
  with the same background in every node so vibrational corrections are comparable.

Site IDs are atom IDs (`a0065` is the 65th atom of the slab file) or, for open metal sites,
`m` plus the metal's number (`m0038`). They follow atoms through every generated structure
(`state.json`).
