# Checking results: `mechanet review`

:::{admonition} In one paragraph
:class: mn-summary
A finished structure gives its energy to the analysis only when `collect` accepts it: its files
unchanged, its relaxation converged, and its bonds still those of the intermediate it was built
for. Most changes are settled without you: a structure that relaxed into another intermediate
counts for that one, and one whose molecule left has no bound minimum. `mechanet review` lists the
rest, says in plain words what changed, and records your decision: accept it, count it for
another intermediate, add it as a new one, or run another start.
:::

```{raw} html
:file: ../_generated/decision-review.svg
```

{.mn-figcap}
What to do with a structure that `review` lists. The [outcomes](#the-outcomes) and [deciding](#deciding) below give the details.

A structure counts as *finished* when its 02_final relaxation ran to the end and the runner
accepted the run. Its energy only enters the analysis once `collect` also accepts it:

- **its files** are still the ones the runner accepted, and its inputs those it ran with;
- **the relaxation converged**: electronically, and with every movable atom below the EDIFFG
  force criterion;
- **the relaxed structure is still the intermediate it was built for.** `collect` compares its
  bonds with the starting structure: which H sits on which O, whether O–O bonds survived, and
  which O atoms are bound to which metal.

On real surfaces the third check is the one that matters. A proton hops to a neighbouring O,
an OOH gives its H to a water molecule, an O₂ leaves the metal, a water molecule binds to an
open site. Such a structure is still a valid calculation, but no longer of the intermediate
it was meant to be, so its energy cannot be used for it. Four cases are settled without you:
a structure that relaxed into another intermediate of the campaign counts for that one; a
proton shared between two neighbouring O that moved to its other O, away from the sites the
intermediate changes, leaves the intermediate the same ([another tautomer](#shared-protons-tautomers));
atoms that changed places are read by where they are
([below](#atoms-that-changed-places)); and a molecule that left the surface means no bound
minimum from that start ([below](#no-bound-minimum)).

## The command

```bash
mechanet review
```

It collects the campaign, then lists every finished structure that gives no energy to its own
intermediate, says in plain words what changed, which complete cycles that holds up, and what
to do:

```text
9 finished structures: 8 accepted for their intermediate, 1 not

Needs your review: the relaxed structure changed
  n_m0038OOH_5560a2__v1  *OOH₃₈
      H p_m0038 moved from O d_m0038 to O a0032
      outside the site model: the proton count on framework oxygen a0032 changed
      another start of *OOH₃₈: n_m0038OOH_5560a2__v2 (not run yet)

Cycles (2 symmetry-unique): 0 with an accepted structure for every intermediate
Held up (every intermediate finished, some without an accepted structure):
  aem_m0038_AEM  Adsorbate evolution (AEM)
      *OOH₃₈: needs review; 1 more start not finished
  aem_m0038_bound_OO  AEM with O₂ held on the site before it leaves
      *OOH₃₈: needs review; 1 more start not finished

What to do: look at each structure (states/STATE/02_final/CONTCAR), then
  mechanet review --accept STATE "why"         it is still its intermediate
  mechanet review --assign STATE NODE "why"    it is another intermediate of the same composition
  mechanet submit --states STATE --execute     run another start of the intermediate
and run mechanet thermo again: it reads the decisions.
```

Atoms are named by element and ID: `a0032` is the 32nd atom of the slab file, and the atoms an
adsorbate adds carry the site they belong to (`d_m0038` is the outer O and `p_m0038` the H of
the OOH on site m0038). The example is adsorbate evolution on the open Ru site m0038 of the
RuO2(110) example, with the bridging O a0019 next to it as a site too. `collect` and `thermo` say how many finished structures were not
accepted, and `show-cycle` points here when an intermediate has no energy.

## The outcomes

| Outcome | What it means | What to do |
|---|---|---|
| Accepted | The structure is its intermediate; its energy is used | Nothing |
| Accepted in another tautomer | Only shared protons between two sites the intermediate leaves native moved; it is the same intermediate | Nothing; `thermo` checks the cycles (below) |
| Accepted, read by where the atoms are | Atoms changed places (two exchanged, or the adsorbate sits on an equivalent site) and every site holds what the intermediate says | Nothing; `review` names the atoms ([below](#atoms-that-changed-places)) |
| Relaxed into another intermediate | Its bonds now describe another intermediate of the campaign, typically because a proton moved to a neighbouring site. Its energy counts for that one, where it competes with that intermediate's own structures | Nothing for the structure. The intended intermediate needs another start that stays intact, or this is the chemistry: the intermediate is not a minimum there |
| Needs your review | The bonds changed into something no intermediate of the campaign describes, a bond to the metal changed in a way the sites do not account for, or the slab itself changed ([below](#when-the-slab-itself-changed)) | Look at the relaxed structure, then decide (below), or run another start |
| No bound minimum | A molecule (O₂, OOH, water) left the surface, or a molecule the reaction declares (O₂ in oxygen evolution) has formed and rests on it | Nothing to decide (below) |
| Rejected | Files changed after the run, or convergence or forces fail | Read the reasons; a run whose OUTCAR or CONTCAR changed afterwards has to be restored or run again |

## Deciding

Look at the relaxed structure (`states/STATE/02_final/CONTCAR`) next to its starting
structure (`states/STATE/POSCAR`). Then:

- **It is still the intended intermediate.** For example, the H of an OH turned towards an
  oxygen of the slab that is not a reactive site and took it over, three ångström from the
  site, while the O stayed on its metal. Accept it, with your reason:

  ```bash
  mechanet review --accept n_m0038OH_9b2a79__v1 "Site 38 keeps its O; only the H went to an oxygen of the slab"
  ```

- **It is another intermediate of the campaign with the same atoms.** Count it for that one:

  ```bash
  mechanet review --assign STATE NODE "why"
  ```

  `mechanet show-cycle ID` lists the IDs of a cycle's intermediates under its steps. A
  structure can only count for an intermediate with the same composition.

- **It is a new intermediate.** The relaxed sites form a sensible intermediate the network
  did not list; `review` names it ("the sites are now \*OO₆₅ · μ-OH₆₄, which is not an
  intermediate of this campaign"). Add it to the campaign
  ([below](#a-new-intermediate)):

  ```bash
  mechanet review --discover STATE "why"
  ```

- **It is neither.** Leave it. If the intermediate has another start that has not run, run it
  (`mechanet submit --states STATE --execute`). If every start ends the same way, the
  intermediate is not a minimum on this surface, which is itself a result about the mechanism.

Each decision is a small file, `states/STATE/review.json`, with your comment, so it stays with
the structure and can be read later:

```json
{"accept_relaxed_topology": true, "comment": "Site 65 stays a bare metal; only the shared proton next door moved",
 "written_by": "mechanet review", "written_utc": "2026-11-02T15:51:39+00:00"}
```

`{"assign_to_node": "NODE", "comment": "..."}` counts the structure for another intermediate.
`mechanet review --clear STATE` removes the decision. After any change, run `mechanet thermo`
again: decisions take effect when the results are collected.

Accept only what you would defend in a paper. A structure accepted for an intermediate brings
everything that moved with it into that intermediate's energy: the ΔG of the steps on both
sides includes it. When the change is chemistry, such as an OOH that gives its proton away as
soon as it forms, the honest answer is a different mechanism, not a relabelled energy.

## Shared protons: tautomers

Some slabs hold protons shared between two neighbouring oxygens in a short hydrogen bond
(O···O near 2.5 Å; the inspector lists them in `surface_analysis.json`). Such a proton is not
owned by either oxygen, and a relaxation may leave it on the other one. When both oxygens are
reactive sites that the intermediate leaves as they are, that is the same intermediate in
another tautomer: the structure is accepted for it, and `review` lists it as such:

On a slab with a shared H a0041 between the sites a0022 and a0023 (the IDs here are
illustrative; the examples of MechaNet have no shared protons):

```text
Accepted in another tautomer: a shared H between two sites the intermediate leaves native moved
  n_0021O_3c51e0__v1  *O₂₁
      the shared H a0041 moved from O a0023 to O a0022
```

The free energy of an intermediate is that of its lowest tautomer, whatever the gap to the
others: another tautomer 0.05 eV higher weighs 14 % of the lowest at room temperature, one
0.1 eV higher 2 %. The gap matters for consistency instead. If \*O₂₁ was computed with the
shared H on O a0022 and the bare surface only with it on O a0023, the step between them
contains the energy between two tautomers, which nobody computed. `thermo` checks every cycle
for this and `show-cycle` shows it:

```text
  shared protons: the intermediates use different tautomers and some were not computed in the others'
    shared H a0041: on O a0022 in *O₂₁, *OOH₂₁; on O a0023 in *₂₁, *OH₂₁
      *₂₁ was not computed with H a0041 on O a0022
      *OH₂₁ was not computed with H a0041 on O a0022
      *OOH₂₁ was not computed with H a0041 on O a0023
    the step energies between these intermediates may contain the energy between two tautomers
```

A cycle passes when its intermediates agree, or when each was computed in the tautomer of
every other (the lowest then counts for each). Where a shared proton sits is read from how
many H each of its two oxygens holds, so two H that only swapped places are no tautomer. A
shared proton next to a site the intermediate changes is not a tautomer: it belongs to the
chemistry of the step, and where it ends decides the intermediate.

## A new intermediate

When a relaxation ends in an arrangement of the sites that is a sensible intermediate the
network did not list, `--discover` adds it to the campaign:

```text
$ mechanet review --discover n_m0038OOH_5560a2__v2 "the OOH proton went to the bridging O"
added *OO₃₈ · μ-OH₁₉ (n_0019OH_m0038OO_724d42) to network.json as an intermediate of this campaign
  from n_m0038OOH_5560a2__v2, built for *OOH₃₈ (n_m0038OOH_5560a2)
  symmetry images: n_0016OH_m0046OO_55b6d7
  n_m0038OOH_5560a2__v2 now counts for it
```

The new intermediate is defined like every other one, by the state of each reactive site,
and named the same way, so free-energy diagrams label it in the same notation. Its
symmetry images are added with it, the structure counts for it from the next collect, and
`mechanet pathways` proposes the steps and cycles through it (`--adopt ID` copies one into
network.json, after which `thermo`, `show-cycle` and `plot-profile` treat it like the others).
It has one structure, made from a start built for another intermediate: no orientation search
and no spin variants of its own, and like every structure it still needs `select`, the static
check and the frequencies. `mechanet review --undiscover NODE` removes it again, with its
images and any adopted step or cycle that uses it. Both collect the campaign again, so
`status` shows the change at once.

Only a structure whose sites can be read as an occupancy qualifies: a proton that moved to an
oxygen that is not a reactive site, or an atom bonded to a metal that is not of its site,
cannot be written that way. A structure in which atoms changed places qualifies when the
sites, read by the atom that sits on each, account for all of it
([below](#atoms-that-changed-places)); the new intermediate then records which atoms were
taken for which sites.

## No bound minimum

A relaxation can end with a molecule off the surface: the O₂ of \*OO left the metal, a water
drifted away. `review` says what left and from where, and lists these structures apart:

```text
No bound minimum from this start: a molecule left the surface
  n_m0038OO_f306e8__v1  *OO₃₈
      O₂ (O m0038, O d_m0038) released from Ru a0038
      no bound minimum from this start
      the surface left behind is the reference surface (ref), an intermediate of this campaign
```

There is nothing to decide: the structure gives its intermediate no energy. (When the molecule
that left is not the intermediate's own adsorbate, a water of a neighbouring site say, the
structure needs your review instead.)

The last line names what the molecule left behind, read from the structure without it. Often
that is the surface the adsorbate was put on. It is another one when an atom of the adsorbate
stayed: a hydroperoxo that gives its O₂ off and leaves its H on a neighbouring oxygen has made
a step of its own, and the surface it produced is either an intermediate of the campaign or one
the campaign does not list:

```text
      the surface left behind is μ-OH₁₉, a possible intermediate that this campaign does not list: mechanet review --discover can add it, with a start made from this structure without the molecule
```

`--discover` then adds it with a start of its own, as described below for a lattice oxygen. In
that start each H has the name the builder gives the H of the group it sits on, whatever it was
called in the structure it comes from (`from_relaxed.renamed_atom_ids` in its `state.json`). A
surface that the structure shows with a shared H on its other oxygen is named without the
offer: no start can be made from that structure.

A product molecule can also form and stay next to the surface, closer than the distance at
which the checks call a ligand gone (2.50 Å for M–O) and farther than the one below which they
call it bonded (2.20 Å). For a molecule the reaction declares
([a molecule that has formed](../extend/species.md#a-molecule-that-has-formed): O₂ in oxygen evolution) `review` reads it as
what it is, and prints the numbers it judged by with the margin each leaves to its limit:

```text
No bound minimum from this start: a molecule left the surface, or formed and rests on it
  n_m0038OO_f306e8__v1  *OO₃₈
      O₂ (O d_m0038, O m0038) has formed and rests on the surface: O–O 1.230 A, 0.030 A inside the limit of 1.26 A; nearest metal Ru a0038 at 2.300 A, 0.100 A beyond the limit of 2.20 A
      no bound minimum from this start
      the surface left behind is native surface (ref), an intermediate of this campaign
```

A small margin means that the reading rests on little: look at the structure, and change the
limit for the project if it is not the right one (`topology.free_molecules`). The surface left
behind is read from the structure without the molecule. When the campaign does not list it,
`--discover` adds it with a start made from that structure, as below; when another bond to a
metal changed as well, the line says that it cannot be written with the sites. A molecule made
of the atoms of two sites is named as a coupling. If you accept or assign such a structure all
the same, the decision stands, and `review` keeps saying that the molecule has formed: the
intermediate then gets the energy of a surface with that molecule resting on it.

A molecule can also take an atom of the surface along: O₂ made of the adsorbed O and a lattice
O. That is the step of a lattice-oxygen route, and the surface it leaves behind is a possible
intermediate, so `review` names it:

```text
  n_m0038O_d0b786__v1  *O₃₈
      O₂ (O a0019, O m0038) released from Ru a0038 and Ru a0039 and Ru a0045
      a O a0019–O m0038 bond formed
      it took O a0019 of the surface along: no bound minimum from this start
      the surface left behind is μ-□₁₉ (n_0019empty_e98bc7), an intermediate of this campaign: a lattice route leads there from this one
```

When the campaign does not list that surface, the line says so, and `--discover` adds it:

```bash
mechanet review --discover n_m0038O_d0b786__v1 "O2 left with the bridging O"
mechanet prepare
mechanet submit --states n_0019empty_e98bc7__v1 --execute
```

The new intermediate gets a start of its own, `states/<intermediate>__v1`: the relaxed
structure without the molecule. It is prepared, run and judged like any other start, and
`mechanet pathways` then proposes the steps through it. The structure it was found in still
holds the molecule, so it gives neither intermediate an energy. `--undiscover` removes the
intermediate again; a start that was never run goes with it, and one with calculations is
moved to `undiscovered/` in the campaign, not deleted. When the atom is not a declared site,
the line names the atom to declare, and there is nothing to add until it is one. When every
finished start of an intermediate ends this way, its cycles are listed apart from the held-up
ones ("no bound minimum found from 3 starts: O₂ left the surface"), and on the status page the
intermediate is marked ∅. All starts of an intermediate begin from the same magnetic moments,
so a start from other moments could still find a bound one.

## On the status page

`mechanet status` shows what the last collect did not accept. These structures keep their
group, finished, but their square carries a question mark and a red ring, and a table lists
them with what happened:

![The status page with a structure the last collect did not accept: the table "Finished, but not accepted" and the marked squares in the two cells of the aem grid](../images/status-not-accepted.png)

A complete cycle with such a structure is held up: its fraction is no longer in bold, and the
summary counts it. `mechanet status --cycles` marks the intermediate with `?`, or with `∅`
when every finished start lost its adsorbate (no bound minimum). An intermediate added with
`--discover` shows the structure that relaxed into it. The marks come from the last `collect`
(or `review` or `thermo`, which collect too); a structure that ran or was decided since then
shows without a mark until the next one.

## Atoms that changed places

The checks follow every atom by its name: the atom called after a site is that site's atom,
wherever it went. A relaxation can move atoms so that the names no longer say where they
are. The outer O of M–OO drops into the oxygen vacancy next to it, which gives M=O with the
lattice O in place. A lattice O leaves its place and bonds to the adsorbed O, which gives M–OO
next to a vacancy. An adsorbate moves to the next metal. By names each of these is a broken
bond and a metal contact that changed, and waits for a decision.

When the reading by names fails and no molecule left or formed, the sites are read once more
by position: each site is given to the atom that sits on it, the one bonded to every metal of
the site and to no other. What comes out counts like any other reading, and `review` says it
wherever it was used:

```text
Relaxed into another intermediate: the energy counts there
  n_0016empty_m0046OO_719946__v1  *OO₄₆ · μ-□₁₆  ->  *O₄₆, image of *O₃₈ (n_m0038O_d0b786)
      the O d_m0046–O m0046 bond broke
      O d_m0046 is now bound to Ru a0039
      O d_m0046 is now bound to Ru a0045
      read by where the atoms are, not by their names: O d_m0046 sits on the site a0016
  n_m0038O_d0b786__v1  *O₃₈  ->  *OO₃₈ · μ-□₁₉, image of *OO₄₆ · μ-□₁₆ (n_0016empty_m0046OO_719946)
      a O a0019–O m0038 bond formed
      O a0019 is no longer bound to Ru a0039
      O a0019 is no longer bound to Ru a0045
      read by where the atoms are, not by their names: O a0019 has left its site and is the outer atom on m0038

Accepted, read by where the atoms are: atoms changed places and the structure is still its intermediate (nothing to decide; topology.read_by_position: false reads by names only: in project.yaml before generate, in config.json of a campaign that exists)
  n_m0038OH_9b2a79__v1  *OH₃₈
      O m0038 is no longer bound to Ru a0038
      O m0038 is now bound to Ru a0046
      read by where the atoms are, not by their names: O m0038 sits on the site m0046
```

The first structure was built as M–OO next to a vacancy and is M=O; the second was built as
M=O and is M–OO next to a vacancy (the two isomers of the lattice-oxygen mechanism, each
relaxed into the other); in the third the OH sits on the neighbouring Ru, which a translation
of the slab takes onto its own, so it is the same intermediate. A structure that reads as an
occupancy the campaign does not list is offered for `--discover` like any other.

The reading is cautious. An atom of the slab that is no reactive site never takes a site: the
place it left would be a vacancy that no site describes, so when such an atom has moved onto
a free site nothing is decided and the structure waits
([below](#when-the-slab-itself-changed)). Nothing is decided either on a distance between the two
limits of a bond, or when two atoms fit one site. And the result stands only
if the sites then account for every atom of the sites and adsorbates and for every metal
contact of the atoms the checks follow (the frequency region); otherwise the structure
waits for a decision as before. Look at a structure read this way as at any other that
changed: the sentence says which atom was taken for which site. `collect` counts these
structures and keeps the sentence with each state (`read_by_position` in
`analysis/states.json`); the topology record has the new and old name of every renamed atom
and what the names alone gave (`read_by_position`, `read_by_names`). A decision of yours in
`review.json` comes first, and `topology.read_by_position: false` in `project.yaml` (in a
campaign that exists: under `topology` in its `config.json`) switches the reading off.

## When the slab itself changed

The sites describe the surface: what sits on each of them. They say nothing about the rest of
the slab, and a relaxation can change that too. The case that matters is an oxygen vacancy: an
oxygen from the layer below moves up into it. No bond of a site or of an adsorbate changes,
so by its sites the structure is still the intermediate with the vacancy, while the vacancy is
now below the surface and the energy belongs to another structure.

So the bonds between the metals and the other atoms of the slab are compared with the start as
well, with the same limits (for a metal–oxygen bond: lost beyond 2.50 Å, new below 2.20 Å).
When one changed, the structure waits for your decision, whatever its sites say:

```text
Needs your review: the relaxed structure changed
  n_0016empty_m0046OO_719946__v1  *OO₄₆ · μ-□₁₆
      in the slab, O a0009 is no longer bound to Ru a0036
      the slab itself changed, which the sites do not describe
      by its sites alone the structure is still its own intermediate
```

The structure was built as M–OO next to a vacancy in the row of bridging oxygens. O a0009,
which lay below that row on three Ru, has moved up into the vacancy and left the Ru beneath
it. The last line says what the sites hold when the slab is not looked at: the structure's own
intermediate, another one of the campaign (with its name, for `--assign`), or an occupancy the
campaign does not list. It is there to help you decide and decides nothing.

What to do with such a structure is a question of chemistry:

- Run the other starts of the intermediate. If one of them keeps the slab, that one gives the
  energy, and this structure can stay undecided: it then gives no energy to anything.
- If every start ends this way, the intermediate as it was written is no minimum on this
  surface (here: the vacancy does not stay in the surface layer). That is a result. The sites
  cannot write a vacancy below the surface, so `--discover` refuses such a structure;
  `--accept` counts its energy for the intermediate all the same, with your comment saying
  what the structure is.
- If the change does not matter for your question (an atom far from the sites that found
  another minimum), accept the structure.

Followed are the atoms outside the frequency region, which unless the project names another
region is every atom of the slab that is not the atom of a site: of every element the checks
know a bond to a metal for (O, Cl and what the adsorbates of the project bring), not H. Where
a molecule left or formed there is no bound minimum anyway, and the lines "in the slab, …" are
listed with it; the surface left behind is then not named and `--discover` cannot add it,
since an atom of the slab may sit where the molecule took one from. A bond that ends between
its two limits, on the other side of 2.35 Å than it began, counts as in the start and is
printed as a note
([below](#where-a-reading-rests-on-one-number)). The limits have to suit the material, here
as for the sites: on a slab whose metal–oxygen bonds are close to 2.35 Å a bond that only
stretched can read as lost, and `topology.hysteresis_A` should be set.
`topology.follow_slab: false` in `project.yaml` (in a campaign that exists: under `topology`
in its `config.json`) switches the check off.

## Where a reading rests on one number

Every bond has two limits: it has formed below the lower one and is lost beyond the upper one
(2.20 and 2.50 Å for a metal–oxygen bond). In between, a relaxed structure keeps what its start
had. A distance that lies there, and a product molecule that passes one of its two tests and
fails the other, decide nothing by themselves, but they say that the reading rests on a
distance close to a limit. `review` prints them: as notes under a structure it lists
anyway, and for accepted structures in a section of their own.

```text
Accepted, with a number close to a limit of the checks (nothing to decide: it says where the reading of the structure rests on one distance)
  n_m0038OO_f306e8__v1  *OO₃₈
      O₂ (O d_m0038, O m0038) is counted as bound by its distance to a metal alone: nearest metal Ru a0038 at 2.150 A, 0.050 A inside the limit of 2.20 A; O–O 1.230 A, 0.030 A inside the limit of 1.26 A. A little farther from the metal it would count as formed
  n_m0038OO_f306e8__v2  *OO₃₈
      Ru a0038–O m0038 is 2.30 A, between the two limits of a metal–O bond (2.20 and 2.50 A): counted as bonded, as in the start (1.92 A there)
      O₂ (O d_m0038, O m0038) is not counted as formed by the length of a bond alone: O–O 1.300 A, 0.040 A beyond the limit of 1.26 A; nearest metal Ru a0038 at 2.300 A, 0.100 A beyond the limit of 2.20 A
```

A molecule is named this way only when it has the bonds of the free molecule and is nearer to
a metal than the free molecule may be by less than the distance between the lower edge of that
bond and the cutoff of a start (0.15 Å for a metal–oxygen bond), or when it is beyond that
distance and a bond is longer than the declared limit by no more than 5 % of it (1.32 Å for
the 1.26 Å of O₂). A ligand nearer to its metal says nothing, and neither does one with a
longer bond: a peroxo is not nearly molecular oxygen. A distance of a molecule that has formed
is said with that molecule, not once more. Of the accepted structures `review` prints the first
twenty (`--json` has all); `collect` counts them and keeps the sentences with each state
(`reading_notes` in `analysis/states.json`). A bond between a metal and an atom of the slab
outside the frequency region is printed only when it ends between its limits on the other
side of the cutoff of a start than it began (2.35 Å for a metal–oxygen bond), and its line
begins with "in the slab,". If the reading is not the right one for your
system, the limits are settings: `topology.hysteresis_A` and `topology.free_molecules`.

The thresholds of the bond comparison and the classification of changed structures are in
[reading a relaxed structure](../science/relaxed-structures.md).
