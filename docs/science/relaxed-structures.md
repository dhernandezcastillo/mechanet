# Reading a relaxed structure

:::{admonition} In one paragraph
:class: mn-summary
After a relaxation MechaNet reads what the structure became: which bonds formed or broke, what sits
on each site, and so which intermediate it is. A structure that became another intermediate counts
for that one; one whose own adsorbate left counts for none; one that became something the network
does not list waits for your decision. Shared protons, atoms that changed places, and changes of
the slab itself are read with rules of their own.
:::

```{figure} ../images/surface-changed.svg
:alt: A start built as surface A is relaxed and read again: it counts for A, counts for another surface B of the campaign, or is reported as a new surface C

A start built as one intermediate is read again after its relaxation: it counts for that intermediate, for another one of the campaign, or for one the campaign does not list.
```

## Bonds formed and broken

Relaxed connectivity is compared with the starting structure with hysteresis (an O–H bond
is lost beyond 1.35 Å and forms below 1.20 Å; O–O 1.75/1.95 Å; M–O 2.20/2.50 Å; O–Cl and
M–Cl analogous; for elements that plugin adsorbates bring, such as C or N, 1.15 and 1.35
times the sum of the covalent radii, with 1.40 Å for a metal; metal–H the same way, 1.97 and
2.31 Å, when an adsorbate is bound through H, and then H–H as well: two H closer than 1.00 Å
are molecular hydrogen, not two adsorbed H, and beyond 1.30 Å they are apart). The H–H limits
are a choice made here. Free H2 is 0.74 Å long; in metal dihydrogen complexes the H2 ligand is
described as intact up to about 1.0 Å and as two hydrides from about 1.3 Å, and the
"elongated" pairs in between are named differently by different authors (the field is reviewed
by G. J. Kubas, Chem. Rev. 107, 4152, 2007), so that range is reported as ambiguous rather
than decided. Two site atoms bonded to each other are a coupled pair when both adsorbates allow
it: two O, or two \*CO through C. When it changed, the relaxed
structure is classified site by site with the
adsorbate signatures of the registry and assigned to the node with that occupancy, where it
competes with that node's own variants. A distance between the two limits of its bond keeps
what the start had, and `mechanet review` prints such distances, also for accepted
structures ([checking results](../user-guide/checking-results.md#where-a-reading-rests-on-one-number)).
Ambiguous structures (a proton in transit, a
detached O–O fragment, an occupancy outside the network) are not assigned automatically and
are listed for review. A molecule that the reaction declares (`Reaction.free_molecules`:
O2 for the oxygen evolution) is read as formed while it still rests on the surface: a whole
molecule with the declared bond length and no atom inside the lower metal–ligand edge is no
ligand, so the structure gives its intermediate no energy, and the surface it leaves behind is
read from the structure without the molecule
([a molecule that has formed](../extend/species.md#a-molecule-that-has-formed)). `mechanet review` describes the change, and a decision in
`states/<state>/review.json` (accept the structure as its own node, or assign it to another
node of the same composition, each with a comment) is applied at the next collect. Large
electronic entropies (|EENTRO| above `analysis.max_eentro_eV`) are flagged, since E(σ→0)
still depends on SIGMA for partially occupied states.

## A site is read by the atom that sits on it

The reading above follows every atom by its
name: the atom called after a site is that site's atom wherever it went, and a metal contact
counts as new or lost against the start. That fails when atoms change places. The outer O of
M–OO next to an oxygen vacancy drops into the vacancy: the structure is M=O with the lattice
O in place, read by names as an O–O bond that broke and an adsorbate atom bound to two new
metals. A lattice O leaves its place and bonds to the adsorbed O: M–OO next to a vacancy. An
adsorbate moves to the next metal. So when the reading by names fails (the sites cannot be
read, or metal contacts changed that are no change of binding mode) and no molecule left or
formed, the sites are read once more by position:

* A site is the place its metals define: the metals that the slab file has within the distance
  that counts as a bond in a start (2.35 Å for a metal–oxygen bond; `sites.json` may list
  farther ones, which are not counted), and for an open metal site its metal. An atom *fits*
  a site when it is bonded to every metal of the site (below the lower limit of that bond) and
  to no other metal (none within the upper limit). No decision rests on a distance between the
  two limits. In a campaign whose `sites.json` does not say which metals a site has, or where
  a site's ligand is farther from every metal than a bond in a start, nothing is read by
  position.
* A site is *free* when its atom is absent, or has none of the metals of the site within the
  upper limit, or fits another site that is free itself. The last case covers two atoms that
  exchanged places next to a shared metal: the adsorbed O that took the place of a lattice O on
  the same metal is still near its own metal. An atom that is off some of its metals and still
  on others (a lattice O on three metals that leans towards a neighbour) keeps its site; the
  metal out of reach is then a contact the sites do not account for, and the structure waits
  for a decision.
* A free site is given to the one atom that fits it. Only atoms that left their own site and
  atoms that adsorbates added are considered, of the elements adsorbates bind through. An atom
  of the slab that is no site is never taken: the place it left would be a vacancy that no
  site describes. An atom that left its site for no other is no site's atom any more.
* When an atom of the slab that is no site has come to sit on a free site (a lattice O from
  below that moved up into a vacancy), nothing is decided: the site is not empty, and the slab
  has a vacancy the sites do not describe. It is told by the metals the atom is bonded to,
  which are those of the site and were others in the start, or by its lying within 1 Å of
  where the slab file has the site.
* Where two sites are bound to the same metals (the two bridging O of a rutile row in a cell
  two units long), the positions of the slab file decide which of them an atom lies on; when
  it is not nearer to one by 0.5 Å, nothing is decided.
* The sites are then read as above under the new names. The reading stands only if it gives
  an occupancy (every atom accounted for, the composition of the structure), and if no atom of
  a site is off one of its metals and no other atom is bonded to a metal, except the outer
  atom of an adsorbate on the metal its inner atom sits on. An atom of the slab that belongs to
  the frequency region without being a site changed no place: it is held to the metals it had
  in the start. Otherwise the structure waits for a decision as before. Atoms of the slab
  outside the frequency region are followed apart from the sites (below).

The result counts like any other reading: for the structure's own intermediate
(`same_occupancy_read_by_position`), for another intermediate of the campaign, or as an
occupancy the campaign does not list, which `review --discover` can add. The topology record
keeps the new name of every renamed atom with its old one (`read_by_position`) and what the
names alone gave (`read_by_names`); `review` and `collect` say it for every such structure.
Whatever follows the atoms of an accepted structure by their names uses the names as read:
the local moments of the spin checks, and a relaxed structure taken as the surface of a
campaign, which is renamed and relaxed again and never taken as it is. In those names the
atom on a site is called after the site; an atom that left its site and is the outer atom of
an adsorbate (a lattice O that joined an adsorbed O) is called `d_<site>`, as in every
structure built with that adsorbate; any other atom that left its site is `x_<name>`.
(`select` and `prescreen` compare the structures of one intermediate without any names, each
atom with its nearest partner of the same element, so they recognise such a structure as the
copy it may be.) A decision in `review.json` comes first. `topology.read_by_position: false` reads by names only (set in
`project.yaml` before `generate`; a campaign that exists is read with its own `config.json`).

This is a reading of connectivity, like the rest of the check. It says that the atoms hold
the sites of an intermediate; it does not say how they got there, and an exchange of two
atoms of one element is a different trajectory with the same end.

## The slab is followed too

A reading of the sites says what sits on each of them and takes
the rest of the slab as it was in the start. That fails where the slab changes and no site
does: an oxygen from the layer below that moves up into an oxygen vacancy leaves every bond of
the sites and adsorbates as it was, and the structure reads as the intermediate with the
vacancy although the vacancy is below the surface. So every bond between a metal and an atom
outside the frequency region is compared with the start as well, for the elements the check
knows a bond for (O, Cl, and those that adsorbates bring; not H) and with the limits above:
bonded in a start up to its cutoff (2.35 Å for a metal–oxygen bond), lost beyond the upper
limit, new below the lower one. These bonds are kept apart from those of the sites
(`lost_slab_metal_contacts`, `new_slab_metal_contacts`) and do not enter the reading of the
sites: when one changed, the sites are read as before, what they give is recorded
(`sites_read`), and the structure waits for a decision (`slab_contacts_changed`). A molecule
that left or formed comes first, since there is no bound minimum then; the surface it leaves
behind is then not named, because the sites would name it as if the slab were whole. A
decision in `review.json` stands. A bond that ends between its two limits on the other side
of the cutoff than it began keeps what the start had, like every distance there, and is
printed as a note.
The rule does not tell a change that matters from one that does not: an oxygen deep in the
slab that found another minimum makes the structure wait like the one that filled a vacancy,
and the decision is the reader's. It also inherits the limits of the check, which were chosen
for the bonds at the sites: on a slab whose own metal–oxygen bonds lie close to 2.35 Å a bond
that only stretched can read as lost (`topology.hysteresis_A` sets the limits). And it sees
bonds to metals only: a metal whose metal neighbours changed while every such bond stayed is
not noticed. With a frequency region that the project names itself and that leaves the atom
of a site out, that atom is followed here. `topology.follow_slab: false` switches the check
off (in `project.yaml` before `generate`; a campaign that exists is read with its own
`config.json`).

## Shared protons are tautomers, not intermediates

In a short hydrogen bond (O···O near
2.5 Å) a proton is not owned by either oxygen in any chemically meaningful sense: in
water–hydroxyl layers on metals, path-integral simulations find the distinction between the
covalent bond and the hydrogen bond partly or almost entirely lost, depending on the O···O
distances the substrate imposes [Li 2010], and protons hop quickly between surface oxygens
at wet oxide surfaces [Merte 2012; Tocci 2014]. Which O a
geometry optimization leaves such a proton on is therefore a configuration of the
intermediate, as long as the intermediate does not act on either O. The rule: a shared proton
of the seed ([starting structures](starting-structures.md)) is *background* for an intermediate when both of its oxygens are reactive
sites the intermediate leaves at their native occupancy. Where it sits is read from the H
atoms around its two oxygens, not from atom labels (protons are indistinguishable): as in the
seed, transferred (one H went from the seed's oxygen to the other), or centred (an H within
the upper O–H edge of both); an H bonded to neither, or also close to a third O, leaves it
unread. When the relaxed occupancy, read literally, matches no node, it is read again with
transferred or centred background protons put back as in the seed, and that reading is kept
only if it leaves both of their oxygens native. A structure whose second reading is its own
intermediate is accepted for it (`same_node_other_tautomer`); `analysis/states.json` records
where each shared proton sits (`tautomer`). An exact match comes first: if the relaxed
occupancy, read literally, is another node of the network, the structure counts for that
node. A shared proton next to a site the intermediate changes is chemistry: the builder puts
it on its donor ([starting structures](starting-structures.md)), and wherever it ends up decides the intermediate.

The free energy of an intermediate is that of its lowest tautomer. Another tautomer weighs
exp(−ΔE/kT) relative to it: 14 % at 0.05 eV, 2 % at 0.1 eV and 0.04 % at 0.2 eV (298 K), so
the lowest one is a fair thermodynamic value whatever the gap; there is no threshold on it.
The gap matters for consistency instead: when two intermediates of a cycle were computed in
different tautomers, neither in the other's, the step between them contains the energy between
two tautomers, which nobody computed. `select` lists the intermediates computed in several
tautomers with their energies; `thermo` checks every cycle (`tautomer_check`:
`consistent`, `mixed_both_computed` or `needs_review`, written to cycles.csv and to the
`tautomers` section of thermodynamics.json), and `show-cycle` shows where each shared H sits
and which intermediate was not computed in which tautomer. A proton is compared only between
the intermediates that leave both its oxygens native, and the tautomer of an intermediate is
compared as a whole (all its shared protons at once); a centred proton matches either side.
"Computed" means an accepted structure of the intermediate: its 02_final geometry, the level at
which `select` compares the structures of one intermediate, or the geometry its analysis-level
energy belongs to.

## Discovered intermediates

A relaxation can end in a sensible intermediate the network did
not list: the H of \*OOH handed to a neighbouring bridge O gives \*OO₆₅ · μ-OH₆₄. Its site
occupancy is read as in the classification above (background protons back on their seed
oxygens, so a tautomer never becomes a node) and named with the same notation as every other
intermediate. `mechanet review --discover STATE "why"` adds it to network.json as a node of
the campaign, with its composition, its lattice-translation images and where it came from;
the structure then counts for it, and `mechanet pathways` proposes the balanced steps and
cycles through it. As in automated reaction-network exploration, where a new minimum found
along the way becomes a member of the network [Unsleber 2022], the node is defined by what
the relaxed structure is; here the user decides, because a single accidental structure is
thin evidence: no orientation search and no spin variants of its own. A campaign built on
such a surface (`mechanet generate --on`) starts from that structure, with its atoms renamed
by the place each one holds in it ([surface first](../user-guide/surface-first.md#3-pick-the-surfaces-and-build-the-mechanism-on-each)).

## One intermediate, several minima

The reading above says which intermediate a relaxed structure is: which adsorbate sits on which
site. It does not say whether two structures of one intermediate are the same structure. Two
starts of one intermediate can end in different minima. If the surface holds water molecules or
hydroxyls, they can end in different hydrogen-bond networks. An adsorbate can point another way.
On a magnetic surface, the relaxation can find another magnetic solution, for example one in
which an unpaired electron sits on another metal atom. Such minima can differ in energy by tenths
of an eV. An intermediate therefore takes the energy of its lowest structure
(`mechanet pourbaix`, `select`, `thermo`), and the others are minima of the same intermediate,
not repeats.

Two structures of one intermediate are the same minimum only when all three of these agree:

* their energies, within `thermo_selection.duplicate_energy_eV` (5 meV);
* their atoms: every atom within `thermo_selection.duplicate_max_shift_A` (0.1 Å) of a partner
  of its element. Atoms are matched by element, not by name, so two hydrogens that changed
  places still match.
* their local moments: each within `analysis.moment_change_muB` (0.5 μB).

No single criterion is enough. Two different minima can lie within a few meV of each other, for
example when molecules held only by hydrogen bonds settle in two arrangements of nearly the same
energy. And two minima with the same local moments can still lie tenths of an eV apart.

`mechanet select` merges such repeats before the frequencies. `mechanet record` files every
finished structure of every campaign of a project this way
([what a project has computed](../user-guide/surface-first.md#what-a-project-has-computed)).

```{figure} ../images/surface-minima.svg
:alt: A finished relaxation is read for its pattern; a pattern no campaign has is new; a known pattern is compared with its minima: a structure that agrees with one in energy, atoms and moments repeats it, one that differs in any of them is a new minimum, and the lowest gives the energy

A finished structure is a new pattern, a new minimum of a known pattern, or a repeat of a minimum already found.
```

The three limits are choices. If the surface holds a weakly bound molecule, such as a water
molecule held only by hydrogen bonds, two relaxations that reach the same minimum can still leave
it more than 0.1 Å apart, and the geometry test then counts two minima. The record therefore
keeps the three numbers of every comparison, not only the verdict.

## No bound minimum

A relaxation in which a molecule leaves the surface (an O₂ that lost
its metal, a water that drifted off) is reported in chemical terms ("O₂ (O m0038, O d_m0038)
released from Ru a0038") and gives its intermediate no energy, as relaxations that end in
desorption or dissociation are discarded as anomalies in high-throughput adsorption work
[Lan 2023]. A molecule is released when, after it lost a metal contact, none of its O or Cl
atoms is within the upper M–O (M–Cl) hysteresis edge of any metal; the verdict needs it to be
the intermediate's own adsorbate (an atom of a site the intermediate changes, or one it added)
and no other contact to the metals to have changed. A spectator ligand that left still needs
review. When the adsorbate left together with an atom of the surface that the intermediate
did not change (O₂ made of an adsorbed O and a lattice O, the step of a lattice-oxygen
route), the structure still gives its intermediate no energy, but it is not filed as an
anomaly: the surface left behind is read from the structure without the molecule and named,
as an intermediate of the campaign (the vacancy of a bridging O, say) or as a possible one the
campaign does not list. `mechanet review --discover` adds such a surface to the campaign with
a start of its own: the positions of the relaxed structure without the molecule, and the atom
order, relaxation and frequency masks and intended bonds that the builder gives an
intermediate with that occupancy, so its vibrational correction covers the same active region
as any other start. It is relaxed again; the structure it came from never counts for it. An
atom of the slab that is not a declared site cannot be followed this way; the report says
which atom to declare. An intermediate whose finished
starts all end that way has no bound minimum from those starts; its cycles are listed apart
from the held-up ones (`mechanet review`, the ∅ mark of `mechanet status`). Every start began
from the same magnetic moments ([magnetic moments](vibrations.md#magnetic-moments)), so a start from other moments could still find a
bound one.
