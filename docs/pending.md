# Open design questions

Gaps that were looked at and left open on purpose, each with what is known and what a fix
would change. Every entry has an ID. The code carries the same ID as a comment, `PENDING(<id>)`,
at the places a fix would touch:

```bash
grep -rn "PENDING(" src tests
```

`tests/test_pending.py` fails when an entry here has no comment in the code, or a comment has
no entry here. Settle a question by removing its entry together with its comments.

What is decided and waits to be built is written out step by step, for someone who was not
part of the work, in [planned improvements](planned.md).

## `tie-break`

**Which of two equally scored orientations is kept depends on the processor.**

The orientation search scores every orientation of a new adsorbate and keeps the best ones
([starting structures](science/starting-structures.md)). Two orientations can score exactly the same, mirror images on a symmetric
site for instance. The order of the two is then decided by the last digit of the scores, which
processors round differently: numerical libraries choose their code by processor model, so
even two Intel or AMD machines can differ, and Apple Silicon (arm64) differs most.

- Two machines can keep different orientations of a tie, and the choice carries on: the other
  starts of an intermediate are chosen to differ from its first, and an intermediate that
  combines adsorbates takes the orientations its sites have on their own. So a tie can change
  the starts, and the score of the best start, of several intermediates, and an intermediate
  can keep one start more or fewer. On the RuO2(110) example, against the reference build:
  Linux kept another orientation for 1 of 66 starts, Apple Silicon for 15, and one Windows
  machine changed 10 starts of the four intermediates with O2 on m0046 and kept 65 starts.
  The network and the intermediates do not change; the files of the starts do.
- `generate` warns on a processor other than x86-64. `tests/test_regression_example.py` compares
  the frozen build of the RuO2(110) example: the network exactly, and of the starts what a tie
  cannot change.
- A rule every processor follows (scores rounded to 10⁻⁹, then the position in the search grid)
  was tried. Taking either the lower or the higher grid position among ties changes starts of the
  examples, starts of the frozen reference build included.
- Left open because either rule changes starts that existing campaigns and the frozen reference
  were built with. Decide before a release that may break that, and regenerate the reference
  with it.

## `two-site-adsorbates`

**An adsorbate holds the surface through one atom on one site.**

`Adsorbate.proximal` is one element on one site. An adsorbate bound through two atoms on two
sites cannot be written: formate through both O, a carboxyl lying down with C on one metal and
O on the next, CO bridging two metals, a peroxo group between two metals other than the coupled
O–O pair.

- A relaxation that ends that way is not lost: it waits for review with the new metal contacts
  named (`tests/test_co2rr_plugin.py`, `test_two_point_binding_waits_for_review`). It cannot be
  accepted as an intermediate of its own, because no intermediate describes it.
- A coupled pair (`coupling=(a, b)`) covers the one case where the two site atoms bond to each
  other.
- A fix needs an adsorbate that occupies two sites: its template placed over a pair of sites,
  a signature the checks recognise, and step rules for binding and releasing the second atom.
  Rings cannot be written as templates either.
- Not needed for oxygen and chlorine evolution on oxides; needed for CO2 reduction to formate
  and for most C2 chemistry.
- The same limit decides what a slab file may carry (`carried.py`): O2 bound side-on, a
  peroxo pair between two sites, CO on a bridge and H in a hollow are kept as part of the
  framework, with the reason said, instead of being read as states of sites.

## `many-site-placement`

**A surface with more than three adsorbates to orient is placed with two orders, not all.**

The orientation search places the sites of an intermediate one after another and tries every
order, so that an early choice cannot block a later site. The orders grow as a factorial: 24
for four sites, 40,320 for eight, at seconds each. Up to three sites nothing changed. Beyond
that two orders are tried (the sites in their order and in reverse) with two partial
structures kept, which builds a coverage state with OOH on four sites in 10 s instead of 190 s.

- Every start still passes the clash and bond checks, and DFT relaxes it; what the shorter
  search may miss is a better hydrogen-bond arrangement among many adsorbates.
- Not measured: how often the two-order start differs from the best of all orders for four
  and five sites, and whether the relaxed energies differ. Four sites can be compared directly
  (`geometry.orientation_search.all_orders_up_to: 4`).
- A coverage campaign is the case that needs it. Mechanism campaigns on a picked surface start
  from the relaxed surface and orient only the sites that differ, so they do not depend on it.

## `copied-intermediates`

**Only the picked surface is represented by its lowest structure. The other intermediates of
a campaign on a surface are copied from their own calculations.**

A campaign built with `mechanet generate --on` copies, for every intermediate the source
campaign has, the finished calculations that were built as that intermediate. A structure
that another start relaxed into (a proton hopped, a water formed) is used for the picked
surface, which starts from the lowest structure wherever it started. For the other
intermediates it is ignored.

- The energy of such an intermediate in the new campaign can lie above the lowest one the
  source campaign has, and a step that involves it is off by the difference. The Pourbaix
  diagram of the source campaign uses the lower structure, so the two can disagree.
- Nothing says so today.
- Decided: the same rule for every intermediate. An intermediate whose lowest structure came
  from another start then costs one short relaxation in the new campaign. The steps, the
  places in the code and the tests are in [planned improvements](planned.md).

## `found-surface-recomputed`

**A surface whose lowest structure came from another start is relaxed again; its finished
calculation is not reused.**

The folder of that calculation belongs to the intermediate it was built as: its atoms carry
the names of that pattern, and the VASP files keep that atom order. A campaign on the surface
needs a state whose names match where the atoms are, so it takes the positions, renames the
atoms and runs the surface again.

- The run starts from a relaxed structure and should take a few ionic steps. Frequencies of
  the surface are not carried over either.
- Not planned. What a fix would need, and the cheaper way round it, are in
  [planned improvements](planned.md).

## `relaxed-surface-images`

**Sites that the pattern of a surface makes equivalent are computed once, also when its
relaxed structure differs between them.**

A campaign on a surface merges intermediates that a lattice translation of the slab maps onto
each other, when that translation maps the pattern of the surface onto itself. The relaxed
surface the starts are made from need not keep the translation atom for atom: one OH may
donate a hydrogen bond that its image does not. The mechanism is then computed on the first
site, in its environment, and stands for the others.

- This is what one does by hand (one site per kind), and it is said so that it can be judged:
  above 0.5 Å (`SITES_DIFFER_A` in `builder.py`, a choice) `generate` names the pairs of sites,
  the atoms that differ most and what each hydrogen among them does (it donates a hydrogen
  bond to a named atom, or is free), and the build report lists them
  (`surface.sites_that_differ`, `surface.equivalent_sites_differ_by_A`).
- The same holds for a slab file that carries adsorbates on such sites (two hydroperoxo groups
  on two equivalent metals, turned differently): the file is measured the same way.
- `geometry.merge_sites_within_A` stops the merging over a translation under which the
  surface differs by more than the distance it gives: every site that translation relates is
  then computed. The message names the line. `geometry.symmetry_reduction: false` computes
  every site whatever the surface, at two to four times the cost in a 2 × 2 cell.
- Open: whether the key should have a default, and which. That needs relaxed surfaces from
  real campaigns: how large the differences are, and how much the step energies change
  between such sites.

## `point-operations`

**Intermediates are merged by lattice translations only, not by rotations and mirrors.**

Two intermediates that a lattice translation of the slab maps onto each other are one
calculation ([sites](science/sites.md)). Two that a rotation or a mirror of the slab maps onto each
other are computed separately: O on one of two sites that a mirror exchanges, and O on the
other. Rotations and mirrors are found (spglib) and used for two smaller things only: no two
starts of one intermediate are images of each other, and `prescreen` merges relaxed structures
that are.

- Nothing is merged that should not be: a translation is used only when the atoms, the fixed
  region, the frequency region and explicit moments all follow it, and the shifts that are
  not used are named with the reason. The cost is on the other side: a slab with rotations
  or mirrors computes more intermediates than it has distinct ones.
- Translations need no change of a start other than the shift. A rotation or mirror would
  also have to turn the orientation of every adsorbate, and to map selective dynamics, the
  frequency region and moments atom by atom; the energy of the image would be inherited as
  it is for translations (`computed_by`).
- It would apply to the slab as built only. A relaxed surface rarely keeps its rotations and
  mirrors (`relaxed-surface-images` is the same question for translations), and a magnetic
  order can break them while the positions keep them.
- Open: whether to offer it as a setting that is off unless asked for, and what must be shown
  first: that the image of a relaxed minimum is a minimum of the image (the same electronic
  state included) on a system where both have been computed.

## `carried-moments-scale`

**Whether a factor on carried moments keeps the magnetic state more often than none is not
measured.**

Where no charge density is handed on, the next run starts from MAGMOM alone, and MAGMOM is
then the last local moments of the run before (LORBIT), which leave out the part of the spin
density between the spheres: they add up to less than the moment of the cell. With
`vasp.carried_moment_factor` (1.2, written by `mechanet init`) they are multiplied before they
start the run; VASP's documentation advises starting moments 1.2 to 1.5 times the expected
ones.

- With a density this does not matter: VASP takes the moments from the density and uses MAGMOM
  for the symmetry only, and nothing is multiplied.
- One factor acts on every atom of an element alike. An atom in the lower of two magnetic
  states that lie a factor of 1.2 to 1.5 apart is started near the upper one.
- Every run whose moments were multiplied records the factor, its restart check compares with
  the moments as printed, and `collect` counts at how many moments-only restarts the state
  changed.
- Open: the right value, and whether it should differ by element. Run the same states with a
  factor of 1 and of 1.2 from a loose stage on other grids than the final one, and compare
  the two counts.

## `first-loop-wavefunctions`

**A relaxation gets the charge density of its first electronic loop, not its wavefunctions.**

With `vasp.first_loop_nelm` a run that starts without a charge density runs its first
electronic loop alone, and the relaxation then reads the density of that loop (ICHARG = 1)
with orbitals that start from random numbers. VASP keeps the density fixed for the first
steps (NELMDL, 5 by default) while the orbitals form, and goes on self-consistently from
there.

- What that costs: the steps in which the orbitals are rebuilt (the NELMDL steps, and what
  the loop then needs to meet EDIFF again), once per relaxation run that starts this way.
  With the wavefunctions handed on as well (ISTART = 1) the relaxation would start converged,
  at the price of a WAVECAR per structure, written and read once: a file of the order of GB
  for a slab of a hundred atoms.
- What could go wrong: the relaxation could settle in another electronic state than the loop
  had reached, or its own first loop could fail to converge although the density was
  converged. Neither passes unseen. Every relaxation is compared with its loop at the same
  geometry (`first_loop_check` in `attempt.json`; energy and local moments), `collect` counts
  how many went on in another state, and a relaxation whose own first loop did not converge
  is not accepted.
- VASP reverts to a start from scratch, without stopping, when it finds a WAVECAR unfit (other
  k-points or bands), as it does for a CHGCAR it cannot read. Either file is an offer.
- Open: whether the density alone is enough on systems whose first loop is hard. The counts
  of `collect` after a campaign answer it: if relaxations leave the state of their loop, or
  need many steps to return to it, hand on the wavefunctions too.
- Open as well: the step limit `mechanet init` writes, 200. `collect` gives the range of
  steps the loops needed, which says whether it is generous or tight for a system.

## `moments-from-a-run`

**Starting moments atom by atom come from a finished run by hand.**

`vasp.magmom_by_id` starts every structure of a campaign from given moments, the way to keep a
magnetic order found in a calculation of the slab. Writing it means copying moments atom by
atom from an OUTCAR; a command could do it from a finished state.

- Moments printed by a run differ in their last decimals between two atoms that a lattice
  translation maps onto each other. With `geometry.symmetry_moment_tolerance_muB` (0.05 μB,
  written by `mechanet init`) those count as the same and the translation still merges
  intermediates; in a project file without the key they switch it off, and `generate`
  names the translation and the pair of atoms ([sites](science/sites.md)).
- Where the run shows a real difference between such atoms, a magnetic order that breaks the
  translation, the map keeps it and the campaign grows; that is said as well.
- A map from the reference slab starts a metal that an intermediate oxidises or reduces at
  the moment of the state it had in the slab, not above the one it will have.
- Open: whether starts atom by atom find the state more reliably than starts by element, and
  where the moments should come from (a relaxation of the slab, a state of a campaign). A
  command is worth building once that is known. Related: `carried-moments-scale`, since both
  are about moments read from a run.
