# Starting structures

:::{admonition} In one paragraph
:class: mn-summary
Every intermediate is built from the reference surface. The sites it leaves alone keep their atoms,
and the atoms it adds are placed by a scored search over orientations that rejects clashes. Most
intermediates get more than one start, chosen to differ in kind (an H that donates a hydrogen bond
and one that does not, end-on and side-on O₂), so that where a relaxation began does not decide
what it finds. Starts that a rotation or mirror of the slab maps onto each other are written once.
:::

```{figure} ../images/surface-orders.svg
:alt: With two or three adsorbates to orient every placement order is tried; from four on, two orders are tried

The order in which the sites of an intermediate are oriented: every order up to three sites, two orders beyond.
```

Every intermediate is built from the reference surface, the seed. Sites the intermediate
leaves native keep their atoms where they are. A site it changes keeps its own atom (its O
stays in place, its native H are removed); only an open metal site, which has no ligand of
its own, gets a new proximal atom, at the distance in the table below along the site's
outward direction. The new atoms of an adsorbate (the H of OH or water, the outer O of OO and
OOH, the H of OOH) are then placed by a scored search.

**The outward direction** of a site is the sum of its metal→ligand unit vectors. When that
sum points more than about 75° from the surface normal (cosine below 0.25) it is blended with
the normal; when it nearly cancels (an O bridging two metals in their plane) or the site has
no metal, the normal is used. Tilts are measured from this direction and azimuths around it.

**The grid** of each adsorbate (`geometry.orientation_search`, written into project.yaml by
`mechanet init`):

| Adsorbate | Built with | Searched | Candidates |
|---|---|---|---|
| OH | O–H 0.98 Å | tilt 20, 35, 50° × azimuth in 15° steps (24) | 72 |
| H2O | O–H 0.98 Å, H–O–H 104.5° | bisector tilt 0, 25, 50° × 24 azimuths (one at 0°) × roll about the bisector in 15° steps (12) | 588 |
| OO, end-on | O–O 1.34 Å | tilt 35, 55, 70° × 24 azimuths | 72 |
| OO, side-on | O–O 1.34 Å, both M–O 1.95 Å (single-metal sites) | 12 azimuths | 12 |
| OOH | O–O 1.43, O–H 0.98 Å, O–O–H 105° | tilt 35, 55, 70° × 24 azimuths × H torsion about O–O in 30° steps (12) | 864 |
| OCl | O–Cl 1.65 Å | tilt 35, 55, 70° × 24 azimuths | 72 |

At a terminal O, where the outward direction lies along the M–O bond, the OO/OOH tilts make
M–O–O angles of 145, 125 and 110°. A new proximal atom on an open metal site starts at M–O
1.75 (O), 1.95 (OH, OOH), 2.15 (H2O), 1.90 (OO, OCl) or M–Cl 2.35 Å.

## The starts of two intermediates, in 3D

Every start `mechanet generate` writes for two intermediates of the RuO2(110) example. Drag a
picture to turn it (the starts of one intermediate turn together) and pinch to zoom; click it
first to zoom with the mouse wheel or to use the arrow keys, + and -. Outlined atoms are the adsorbate, faded atoms belong to
the neighbouring cells, and rings mark the reactive sites, numbered as in the labels (a dashed ring
has no atom). Why an intermediate gets these starts is explained under
[starts that differ in kind](#starts-that-differ-in-kind) and
[starts towards the other neighbours](#starts-towards-the-other-neighbours).

```{raw} html
:file: ../_generated/starts_3d.html
```

## Feasibility

Every non-bonded contact of a new or moved atom must respect
`geometry.clash_floors_A` (H···H 1.5, O···H 1.5, O···O 2.2, M···H 1.8, M···O 1.6, a
spectator cation or a halogen with any atom 2.0, any other pair 1.35 Å), and an atom bonded
to a metal-coordinated O keeps
the M–O–X angle at or above `geometry.anchor_min_M_O_X_angle_deg` (100°). A site whose
geometry cannot reach that angle, an O bridging two metals in their plane (a CoO2-terminated
perovskite: the outward direction is the surface normal, 90° from both M–O bonds), keeps the
best angle it allows less 5°, so X stands perpendicular to the M–O–M axis.

## Score

A feasible candidate scores min(its clearance above the floors, 0.6 Å) plus 0.15
for each H-bond one of its new H donates (H···O 1.55–2.25 Å, angle at the H at least 130°;
the O that holds the H, and for OOH the inner O, do not count). The clearance term prefers open placements
up to the cap; the H-bond term prefers an H that points at a neighbouring O.

## Selection

The sites of an intermediate are placed one after another, keeping the
`beam_width` (6) best partial structures, each extended by up to three of the best diverse
candidates of the next site. Every placement order is tried and the results are pooled, so
an early greedy choice cannot block a later site. That holds up to `all_orders_up_to` (3)
sites that need an orientation, which covers every mechanism family. A surface pattern with
more of them (a coverage state with OOH or water on many sites) would need 24 orders for four
sites and 40,320 for eight, each costing seconds, so two orders are tried, the sites in
their order and in reverse, keeping two partial structures; the build report lists these
intermediates (`limited_orientation_search`). The `variants_per_site` (2) best
structures that differ by at least `diversity_min_displacement_A` (0.75 Å) are kept, with
atoms matched by element and labels ignored (a water rotated by 180° is the same start).

## Starts that differ in kind

Because of the H-bond term the two best structures are often
two of one kind: both point the H at a neighbour. An adsorbate that hands its H to the acceptor
it points at is then never started any other way, and "no bound minimum from two starts" rests
on two starts of the same kind. With `orientation_search.hbond_free_min_A` set (2.8 Å, written
by `mechanet init`), the kept starts of an adsorbate with a donor H hold, where the search finds
both, one that *donates* a hydrogen bond (the test of the score) and one that is *free*: every
donor H farther than that distance from every acceptor. A start that is neither is *near*: its
H points at an acceptor the score does not count, or lies between the two distances. A donor H
is an H on an atom of a ligand element (O, N, S, Se, Te and the halogens, or what `slab.roles`
says), so the H of OH, H2O and OOH and the H of an NH2 or a carboxyl of a plugin, and not an H
on carbon or on a metal. An acceptor is any other atom of such an element, of the slab or of
another adsorbate. The distance is given for oxygen; for another acceptor element it shifts by
the difference of the covalent radii (2.85 Å for N, 3.16 Å for Cl), a rule and not a
measurement. The kind is measured on the complete structure, the best-scoring start is always
kept, and `state.json` records the kind of each start (`variant.start_kind`), also whether an
adsorbate that can bind both ways is end-on or side-on. `build_report.json` (`start_kinds`)
lists the sites where no orientation is free, with the largest distance found. 2.8 Å is a
starting value, not a fitted one: just beyond the van der Waals contact of H and O (about
2.7 Å). An adsorbate opts out with `start_kinds=()`
([adsorbates](../extend/adsorbates.md#starts-that-differ-in-kind)).

## Starts towards the other neighbours

The start that donates points at whichever acceptor
scores best. Where an adsorbate has several neighbours that can take its hydrogen bond, the
others get no start: a hydroperoxo between a hydroxyl and a bridging oxo is started towards one
of them, and whether its proton can go to the other is never tried. With
`orientation_search.hbond_acceptor_variants` set (2, written by `mechanet init`; it needs
`hbond_free_min_A`), an intermediate gets up to that many further starts behind the ones chosen
by kind. Each has a donor H in a hydrogen bond (the test of the score) to a neighbour that no
start before it donates to. The neighbours are the acceptors the score counts: oxygen, or the
elements of `hbond_acceptors`. They are chosen when the other starts are written, against those:
a placement that clashes, or is a copy or a symmetry image of a start, gives way to the next
one, and an intermediate without any start gets none this way. The neighbours are taken in this
order:

1. a *kind* of neighbour that is not reached yet, then single atoms of the kinds already
   reached;
2. within each, an atom of a reactive site of the project, or of the adsorbate on one, before
   an atom of the lattice: a proton handed to a site gives another intermediate of the network;
3. among equals, the better score.

The kind of a neighbour is read from the structure: its element, the elements of the metals it
is bonded to, and the number of H and of other ligand atoms on it. `O:Fe+Ni+Ni:1H:0X` is the O
of a hydroxyl on three metals, `O::1H:1X` the outer O of a hydroperoxo, `N:Pt:0H:0X` a nitrido
on platinum, and `site` stands in front for an atom of a reactive site. The rule names no
adsorbate, element or material. Every start built without the setting is still built, the
same structure under the same name (its `state.json` gains what the start donates to): the
search chooses those starts from the same placements as before, keeps what it follows only for
a neighbour apart from them, and the further starts are written after all others (`__v3`,
`__v4` behind `__v1`, `__v2`). The limit counts for each way of binding (end-on, side-on)
separately, and a coupled pair, whose starts differ in their lift, gets none. `state.json`
records what each start donates to (`variant.start_kind.hbond.<site>.donates_to`) and marks the
further starts (`added_for_acceptors`); `build_report.json` (`start_kinds`) gives the number
added and the neighbours within reach that got no start of their own
(`acceptors_in_reach_without_a_start`), and `generate` prints both numbers. 2 is a limit on
cost, not a property of any surface; 0 or `null` switches the rule off, and a project file
without the key builds as before.

## Two site atoms bonded to each other

A coupled pair (two neighbouring O as a peroxo-like
unit, two \*CO through carbon) starts at its bond length. Where it starts relative to the
surface decides how the relaxed structure is read: the checks count a metal–ligand contact as
present in a start only up to a cutoff (2.35 Å for M–O), so a pair that starts beyond it and
relaxes onto its metals shows a contact "the start did not have" and waits for review. With
`geometry.coupled_pair_bonded: true` (as `mechanet init` writes it) the pair keeps its axis,
the line between the two site atoms, and is moved along it and lifted along the surface normal
in steps of 0.05 Å, never closer than 1.65 Å to any metal. A placement is judged by the larger
of the two deviations between the distance of an atom to the nearest metal of its own site and
the sum of their covalent radii. Among the placements within 0.1 Å of the smallest deviation
that any of them reaches, the one is taken that keeps the most metals an atom was bound to
within the cutoff (an oxygen that bridges two metals stays on both where that costs no more
than 0.1 Å of its nearest bond); then the one with the smallest deviation to 0.01 Å, the
lowest and the most central one. The covalent radii are a starting value for a single bond, not a claim
about the relaxed bond length. The further starts are that placement lifted by half and one
`coupled_pair_lift_A`; one that would put an atom beyond the cutoff from every metal of its
site is not built. The other checks of a start come afterwards: a placement that clashes with
a neighbour gives way to the next one, and a pair for which none passes is built lifted, as
without the key, so that the key takes no start away (`generate` says for how many). Without the
key the pair is centred between its two sites and lifted by `coupled_pair_lift_A` (0.50 Å, then
0.75 and 1.00 Å), and `generate` says how many starts begin with an atom off
the metals of its site. The rule names no element: it uses the metals a site is bound to and
the covalent radii.

## A way of binding that gave no start

An adsorbate that can bind two ways (a dioxygen,
end-on and side-on) is started both ways. When no orientation of one way meets the minimum
distances, the intermediate is computed from its other starts. `generate` says for how many
intermediates that is so and gives the nearest miss (the two atoms, their distance and by how
much it is inside the minimum); `build_report.json` lists them (`binding_modes_not_built`).
`geometry.clash_floors_A` changes a minimum distance, and `geometry.side_on_OO: false` builds
no side-on start at all.

Intermediates without any feasible placement are reported in `nodes_without_viable_start`
(with reasons in `rejected_placements.json`), never started from an unphysical geometry.

## Starts on a relaxed surface

In a campaign built on a surface that another campaign has
relaxed (`mechanet generate --on`), a start is made from that relaxed structure: every atom
of the slab and of the sites that are in the state they have on the surface sits where it
relaxed, and the search above places only the atoms of the sites that differ, scored against
that environment. The clearance floors apply to the new atoms; a contact the relaxed surface
already has is not counted as a clash. Rotations and mirrors of the slab are not used to
merge starts there, since a relaxed surface need not keep them.

## Symmetry images of a start

The difference is also measured after every rotation and
mirror of the slab that keeps its normal, its fixed and frequency regions and any explicit
MAGMOM, and maps the intermediate's sites onto sites in the same state (found with spglib,
within `symmetry_tolerance_A`). On a top site of Pt(111), with a three-fold axis and three
mirrors, a \*COOH turned by 120° is the same start as the original and gives the same DFT
result, so it is not kept twice: the second start is the next distinct orientation. A start
still found to be an image after the search is set aside and replaced
(`build_report.json`: `start_symmetry`); for a further start towards a neighbour, the next
placement towards a neighbour not yet reached is tried instead. Without spglib this is skipped
and `generate` says so. Lattice translations, which relate whole intermediates rather than starts, are handled
separately ([sites](sites.md)).

## Equal scores

Orientations that a symmetry of the site alone maps onto each other, without
being symmetry images on the whole slab, score the same up to rounding in the last digits (a
difference of 10⁻¹⁵). Which of them is kept then follows that rounding, which differs between
processors (numerical libraries choose their code by processor model), so two machines can
keep different tied orientations for a few starts: on the RuO2(110) example, 1 of 66 starts
between a Linux and a Windows machine, 15 between Apple Silicon and Windows. The choice carries
on: the other starts of an intermediate are chosen to differ from its first, and an intermediate
that combines adsorbates takes the orientations its sites have on their own, so the starts of
several intermediates can differ, and one can keep a start more or fewer. The network and the
intermediates do not depend on it.

## Shared protons

An H of the seed within `topology.shared_proton_max_OH_A` (1.6 Å) of two
O, one of them within 1.25 Å, is a proton shared in a short hydrogen bond (the inspector
lists them). When the intermediate changes the site of its acceptor O, the proton is moved
onto its donor at 0.98 Å; the relaxation decides where it ends ([reading a relaxed structure](relaxed-structures.md#shared-protons-are-tautomers-not-intermediates)).

These numbers are construction choices, not fitted values or predictions; the relaxation
moves every atom it is allowed to. One limit is worth knowing: the H-bond term cannot tell a
neighbouring O that only accepts an H-bond from a base that will take the proton during the
relaxation. An OOH whose H points at such a base can lose it (the structure then relaxes into
another intermediate, or into one the network does not list). The second start, at least
0.75 Å away and usually with another H orientation, is the hedge.
