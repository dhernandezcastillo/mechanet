# Surface first: coverage, then the mechanism

:::{admonition} In one paragraph
:class: mn-summary
Which surface a catalyst shows depends on the potential, so a study can start with the surface: a
coverage campaign computes terminations of chosen sites, `mechanet pourbaix --window` ranks them
over pH and potential and lists the candidates, and `mechanet generate --on ID` builds the
mechanism on each candidate. [Coverage and candidate surfaces](../science/coverage.md) explains
the method; this page goes through the commands.
:::

A mechanism runs on a surface, and which surface a catalyst shows depends on the potential.
The slab file you start from carries one termination; under reaction conditions the sites
may hold other adsorbates. The usual procedure in computational electrocatalysis therefore
has two stages: a surface Pourbaix diagram first, built from many coverages of the sites, and
the mechanism second, on the surfaces the diagram selects. Usama, Razzaq, Hättig, Steinmann
and Exner (*Nat. Commun.* **16**, 6137 (2025)) do this for IrO2(110) and carry four surfaces
of comparable stability into the mechanistic analysis, not one.

This page follows that order.

## 1. Probe adsorbates on the sites

List in `project.yaml` the states to try, per kind of site or per single site:

```yaml
scope:
  families: [aem, bifunctional]        # the mechanism, for later
  coverage:
    states:
      open_metal: [empty, O, OH, H2O]  # every open metal site is tried in these states
      bridge: [O, OH]
      # m0038: [empty, O, OH]          # one site can have its own list
    max_changed_sites: null            # null: every combination; 2 (the default): up to two sites at once
```

Any adsorbate the campaign knows can be listed on any site: `empty` (a vacancy, or a bare
metal), O, OH, H2O, OOH and OO are built in, Cl and OCl come with the chlorine evolution
reaction, and a plugin adds others ([adsorbates](../extend/adsorbates.md)). A site keeps its ID from
`mechanet init`; `sites:` restricts the probe to some of them.

Count before you build:

```bash
mechanet generate --coverage --count
```

```text
coverage: 64 surfaces on 4 sites, 36 distinct after symmetry (bridge: O, OH; open_metal: H2O, O, OH, empty; every combination)
  nothing built (--count)
```

The first number is every combination, the slab as given included. The second leaves out
surfaces that a lattice translation of the slab maps onto another one: they are the same
calculation, so only one of them is built and run. The example is RuO2(110) with its two
bridging O and two open Ru sites.

Then build the campaign:

```bash
mechanet generate --coverage
```

It goes to `<project>/coverage`, next to the mechanism campaign that `mechanet generate`
writes to `<project>/campaign`, and is run, followed and checked like any campaign
(`plan`, `submit`, `status`, `review`). It holds surfaces only: no steps and no cycles.

Three things keep the count affordable:

* **Fewer states.** Four states on four sites and two on four others are 4,096 surfaces.
* **`max_changed_sites`.** With 2, only surfaces that differ from the slab at one or two sites
  are built: a look at the neighbourhood of the termination you have.
* **Two passes.** O and OH everywhere first; the other adsorbates in a second campaign, on
  the surfaces the first diagram brings out.

`generate --coverage` warns above 400 distinct surfaces.

### Surfaces with many adsorbates

When a starting structure is built, the adsorbates that have a direction to choose (the H of
OH and OOH, the tilt of water) are placed one after another, and each takes the best free
orientation given the ones already there. The result depends on the order, so the builder
tries every order and keeps the best starts
([starting structures](../science/starting-structures.md)).

![With two or three adsorbates to orient every placement order is tried; from four on, two orders are tried](../images/surface-orders.svg)

The number of orders grows as a factorial. Up to three adsorbates to orient, every order is
tried, as for every intermediate of a mechanism. From four on, two are tried: the listed
order and its reverse, which builds a surface with OOH on four sites in seconds instead of
minutes. Every start still passes the clash and bond checks and is relaxed by DFT. What the
shorter search can miss is a better hydrogen-bond arrangement in the starting structure, and
how often it does has not been measured ([open points](../pending.md)). The build report says
for how many surfaces it was used, and `geometry.orientation_search.all_orders_up_to` moves
the limit. In the example above no surface needs it: a site that keeps the state it has in
the slab is not oriented anew, and at most two sites change to a state with a direction.

### Structures that change during relaxation

With many adsorbates next to each other, protons hop, water forms and O–O bonds close during
relaxation. A structure that became another surface is a result, not a failure: it is a real
minimum, and it has to count for the surface it has become, not for the one it was started
as. MechaNet reads every relaxed structure for what it is:

![A start built as surface A is relaxed and read again: it counts for A, counts for another surface B of the campaign, or is reported as a new surface C](../images/surface-changed.svg)

* **Still the surface it was built as.** It counts for it.
* **Another surface of the campaign.** It counts for that one, and `mechanet review` names
  the change (`μ-OH₁₆ · *O₃₈ -> *OH₃₈`). A surface can then have several structures: the
  lowest stands for it in the diagram, and `mechanet select` merges those that are the same
  minimum (within 5 meV and 0.1 Å). A structure that arrived this way can lie below the one
  built for the surface, because it found a better arrangement of the protons.
* **A surface the campaign did not list** (a terminal water, when only O and OH were probed).
  `review` reports it, and `mechanet review --discover STATE "why"` adds it to the campaign.
  From then on it is in the diagram and can be a candidate. The decision is yours: one
  structure that got there by accident has had no orientation search of its own. When such
  surfaces keep appearing, list that state in `scope.coverage` and build them properly.

A structure that fits no pattern of the sites (a molecule left, a bond the sites do not
describe) waits for your decision in `mechanet review`
([checking results](checking-results.md)).

## 2. Read the diagram and list the candidates

Once the surfaces are relaxed, draw the diagram and ask for the candidates in the potential
window you care about:

```bash
mechanet pourbaix --screening --scale RHE --window 1.0:1.8 --figures
```

```text
  candidates between 1 and 1.8 V vs RHE at pH 0 (stable there, or within 0.2 eV of the stable surface):
     1  terminal 1 OH, 1 empty | bridge 2 O   n_m0038OH_9b2a79   stable 0.80 to 1.50 V, ahead by at most 0.40 eV  [no free energy yet]
     2  terminal 1 OOH, 1 empty | bridge 2 O  n_m0038OOH_5560a2  stable above 1.50 V, ahead by at most 0.40 eV (gives the product off downhill)  [no free energy yet]
     3  terminal 1 O, 1 empty | bridge 2 O    n_m0038O_d0b786    0.10 eV above the stable surface at 1.50 V  [no free energy yet]
     4  terminal 2 empty | bridge 2 O         ref                0.20 eV above the stable surface at 1.00 V  [no free energy yet]
    (candidates.csv; `mechanet select --candidates` sends them to the frequency stage, `mechanet generate --on ID` builds the mechanism on one)
```

The numbers are those of the example of [tutorial 4](../tutorials/analysis.md). A candidate is a
surface that is the most stable one somewhere in the window, or lies within the margin of the
most stable one somewhere in it. The distance is exact: it is smallest at an end of the window
or where the stable surface changes, and these points are evaluated. Each row gives:

* the name of the surface (how many sites of each class are in each state) and its ID;
* for a stable surface, the range over which it is stable and its lead: by how much it
  beats its closest competitor at most. A lead of a few hundredths of an eV is a stability
  the method cannot assert;
* for the others, how far above the stable surface they come at their closest, and where;
* a note when the surface gives the product off downhill there: then it is an intermediate
  of the reaction under turnover, not a surface at rest.

`--margin` sets the distance (0.2 eV per cell by default, about what separates two surfaces
that density-functional theory cannot rank) and `--window-pH` the pH (default: the campaign's
`thermodynamics.pH`; on the RHE scale it does not matter when every step is a proton-coupled
electron transfer). `candidates.csv` holds the table and `compositions.csv` the surfaces
grouped by composition: how many were computed for each, the lowest one, how far the others
lie above it, and how far that lowest one is from being stable at the two ends and the middle
of the window (`--at-potential` chooses other potentials).

### Two levels, and frequencies for the candidates only

`--screening` uses the relaxed energy plus a tabulated ZPE − TS for every atom the surface
has more or less than the slab (0.30 eV per H and 0.05 eV per O by default,
`thermodynamics.electronic_mode_corrections`). It needs no frequency calculation, so it is
available for every surface as soon as it is relaxed: the energy is that of the relaxation
(`02_final`) under either protocol. (`--electronic-only` applies the same corrections to the
energies the protocol analyses, which with `frequency.central: refine` are those of
`04_static` and do not exist yet at this point.) Energies alone are not a level to choose
surfaces with: every proton removed changes the vibrational terms by about 0.3 eV, so the
transitions move by tenths of a volt.

The screening level ranks surfaces that are far apart correctly and can swap two that are
close. Hence the margin, and the second pass:

```bash
mechanet select --candidates        # only the candidates and the reference surface go on
mechanet submit --execute
mechanet pourbaix --scale RHE --window 1.0:1.8 --figures     # now with free energies
```

`select --candidates` sends the candidates and the reference surface (the slab as given):
every formation energy is counted from it, so its free energy is needed even when it is not
a candidate itself, and `select` says that it added it. Without `--screening` the diagram
uses free energies and contains the surfaces that have one. A candidate without a frequency
calculation is marked `[no free energy yet]` in the table.

### The figures

`--figures` writes five figures next to the tables, at the pH of the candidates:

| File | What it shows |
|---|---|
| `pourbaix_lines.png` | The stable surface along the potential with the potentials where it changes; ΔG_f(U) of every surface; and how far each surface lies above the stable one, with the margin as a line. A surface is stable where its curve touches zero. |
| `pourbaix_hull.png` | Every surface as a point over the electrons released on forming it, at the middle of the window. The corners of the lower convex hull are the stable surfaces, and the potential under each edge is the transition between its two ends. A point just above the hull is almost stable. |
| `pourbaix_margins.png` | Per composition, how far its lowest surface is from being stable at each potential of `compositions.csv`. |
| `pourbaix_levels.png` | The stable surface along the potential with free energies, with tabulated corrections, and with energies alone. A level that cannot be evaluated yet says so. |
| `pourbaix_isomers.png` | The surfaces of each composition above the lowest one (drawn when a composition has more than one). Marks close together are surfaces that need the higher level to be told apart. |

![The stable surface along the potential, the formation free energies and the distance above the stable surface](../images/surface-lines.png)

A surface keeps its colour in all figures of a run, and every number in them is in
`candidates.csv`, `compositions.csv` or `pourbaix.json`.

### What the diagram cannot tell

* Only surfaces that were computed can appear. A structure that turned into another surface
  during relaxation counts for the surface it became; one that became a surface the campaign
  does not list is reported by `mechanet review`, which can add it (`--discover`).
* The cell fixes the coverages: with four sites of a kind, a quarter is the smallest step.
* Configurational entropy and the interactions with the electrolyte are not included, as in
  any diagram from the computational hydrogen electrode
  ([surface Pourbaix diagrams](../science/pourbaix.md)).
* Surfaces can differ in their magnetic solution; `mechanet select` reports intermediates
  whose variants converged to different ones.

## 3. Pick the surfaces and build the mechanism on each

Give `generate` the ID of a candidate (they are in the table and in `candidates.csv`):

```bash
mechanet generate --on n_m0038OH_m0046OH_69d918
```

```text
campaign: ruo2/on_n_m0038OH_m0046OH_69d918
  on the surface n_m0038OH_m0046OH_69d918: terminal 2 OH | bridge 2 O (n_m0038OH_m0046OH_69d918)
  10 finished calculations of 9 intermediates copied from ruo2/coverage; 5 new intermediates start from the relaxed surface (n_m0038OH_m0046OH_69d918__v1)
  candidate nodes: 25
  ...
```

Repeat `--on` to build one campaign per surface in one go. Each goes to its own folder,
`<project>/on_NAME`, and is planned, run, checked and analysed like any campaign: its
cycles, its `pathways`, its limiting potentials are those of the mechanism on that surface.

What the campaign contains:

* **The families of `scope.families`, written on the surface.** A family names the states
  of the sites it works on: the adsorbate evolution on a terminal site writes that site as
  empty, OH, O, OOH and OO. Every site it does not name keeps the state it has on the picked
  surface. The families themselves are unchanged, and so are the names of the cycles.
* **The slab as given**, as the zero of energy the coverage campaign and every campaign on a
  surface share. Formation energies are therefore on one scale across them.
* **The finished calculations of the coverage campaign**, for every intermediate it already
  has: the picked surface itself, the slab as given, and any other surface of the coverage
  campaign that the mechanism passes through. Their folders are copied as they are, with a
  note of where they come from (`imported.json`); nothing is computed twice, and the coverage
  campaign is only read. A calculation whose relaxed structure is no longer the surface it
  was built as is not copied: that intermediate gets a fresh start here. A start that has
  not finished there is left behind when another start of the same intermediate has; both
  are said and listed (`surface.not_copied` in `build_report.json`). The copies are a
  snapshot: build the campaign when the coverage campaign has finished what you want from it.
* **New intermediates that start from the relaxed surface.** Their atoms sit where the
  surface relaxed; only the sites that differ from the surface are rebuilt and oriented, in
  that environment. This is what one does by hand when editing the CONTCAR of a surface, and
  it keeps the spectators of all intermediates of a cycle in the same arrangement, so that a
  step energy is not the difference between two hydrogen-bond patterns. `state.json` records
  it (`seeded_from`). The atoms of the surface are never turned. If an adsorbate of the
  surface leans over the site so that no start fits next to it, that one intermediate is
  started as in a campaign without the relaxed surface, from the slab with every adsorbate
  placed anew; `generate` says how many, and `surface.started_anew` lists them.
* **The surface is represented by its lowest structure**, as in the diagram. Usually that is
  a calculation built as the surface itself, which is copied. It can also be a structure that
  another start relaxed into (section 1), and for a surface added with `review --discover`
  it always is. The atoms of such a structure carry the names of the intermediate it was
  built as, so MechaNet renames them by the place each one holds now (an H that hopped onto
  a hydroxyl is an H of that water), reads the renamed structure back to make sure it shows
  the surface, and starts the surface and its intermediates from it. That start is relaxed
  again here, which takes a few steps: the finished calculation belongs to the other
  intermediate and is not copied, and a higher calculation of the surface itself is left
  behind too. `generate` says which structure it used (`surface.found_in` in the build
  report, `seeded_from` in state.json). If the atoms cannot be renamed, the note says why and
  the surface falls back to its own calculation, or to the slab with every adsorbate placed
  anew.
* **Every other intermediate is represented the same way, from the whole project.** See
  [what a mechanism campaign takes over](#what-a-mechanism-campaign-takes-over).

Symmetry follows the surface: of the lattice translations of the slab, only those that map
the surface onto itself merge intermediates. A surface with OH on every second site has
fewer equivalent sites than the bare slab, and more intermediates are computed.

The pattern decides this, not the relaxed structure. Two sites that the pattern makes
equivalent can differ in the relaxed surface (one OH donates a hydrogen bond, its image does
not), and the mechanism is then computed on the first of them only. `generate` says so when an
atom lies more than 0.5 Å from where such a translation puts it, in a form that can be judged
(here for a slab file of RuO2(110) that carries a hydroperoxo on each of its two metals, the
two turned differently):

```text
  SITES THAT COUNT AS THE SAME DIFFER on the slab as given (atoms up to 3.07 A from where a lattice translation puts them). Each intermediate on such a pair is computed once, on the first site:
    a0033 and a0034: H p_a0033 on a0033 donates a hydrogen bond to O d_a0034 (2.17 A); H p_a0034 on a0034 donates a hydrogen bond to O a0016 (2.20 A)
    If that difference matters for the chemistry (another hydrogen bond next to the site, say): put `merge_sites_within_A: 0.5` under `geometry:` in project.yaml and run `mechanet generate` again into a new folder. A lattice translation under which the surface differs then merges nothing, so every site it relates is computed: at most 4 more intermediates. If the difference is only how a spectator happens to sit, leave it.
```

Each pair is named with the two atoms that differ most and, for hydrogens, what each of
them does by the tests of the orientation search: it donates a hydrogen bond (to which atom),
it is free, or it lies in between. The pairs are in `surface.sites_that_differ` of the build
report, the largest distance in `surface.equivalent_sites_differ_by_A`.

`geometry.merge_sites_within_A` is the line the message names. With it a lattice translation
merges intermediates only when the surface the starts are made from agrees between the sites it
relates within that distance. One under which the surface differs merges nothing and is named
with that reason: every site it relates is then computed, also a pair that agrees under it,
since the translation is no symmetry of that surface. (On a cell with one translation these
are the two halves; on a cell with several, one group that sits differently can undo them
all.) A value below `symmetry_tolerance_A` acts as that tolerance, which is what the slab
itself keeps of a translation. The starts that were built before are built again unchanged, so the campaign of
the first `generate` loses nothing: generate into a new folder, or, when the first campaign
has finished calculations, build the new one from it (`mechanet generate --on ID --from
CAMPAIGN`, section 3), which copies what is finished. `geometry.symmetry_reduction: false`
goes further and computes every site, also those that do not differ
([open points](../pending.md)).

`mechanet pourbaix` on such a campaign labels its intermediates by what differs from the
surface (`the surface`, `m0046:OOH`), so the diagram reads as the neighbourhood of the
surface you picked.

### A site that rests in an intermediate

The diagram can give a surface on which a metal holds OOH, or O. That site is not blocked. It
is an active site in the state it rests in at that potential, and its catalytic cycle is the
usual one, read from there:

![A site that holds OOH on the surface goes to OO, releases O2, and returns through OH and O to OOH: four steps release a proton and an electron](../images/surface-resting.svg)

MechaNet writes it that way. On a surface with OOH on a metal, the adsorbate evolution on
that metal runs through empty, OH, O, OOH and OO as on any site; the surface you picked is
the \*OOH of that cycle, and its finished calculation is copied into it. The same family also
writes the cycle on the neighbouring metal, where the OOH is a spectator. Both are in the
campaign, so the two readings can be compared.

Where a cycle is started does not change its steps, so the limiting potential is the same
whether it is written from the empty site or from \*OOH. What the resting state changes is
the climb the reaction faces at a given potential. `mechanet thermo` reports for every cycle
its lowest intermediate at each potential (`lowest_intermediate_node`), Exner's Gmax(U), and
the span over the repeating cycle (`cyclic_span_eV`), which counts a climb that runs from the
end of one turnover into the next ([descriptors](../science/descriptors.md)).

A surface that the candidates table marks as giving the product off downhill is such a case.
It is stable among the surfaces that only exchange protons and electrons, yet the reaction
proceeds from it: it is an intermediate under turnover, and the site that holds the
adsorbate is where to look for the mechanism.

### A surface you already know

A surface can also be written by hand, for instance from a diagram computed elsewhere:

```yaml
surfaces:
  oxidised: {m0038: O, m0046: O}       # the sites that differ from the slab file, and their state
```

```bash
mechanet generate --on oxidised
```

Without a coverage campaign there is nothing to copy and no relaxed surface, so every start
is built from the slab with all adsorbates placed anew. (If you have the relaxed structure of
the surface itself, give that file to `mechanet init` instead:
[a slab that already carries adsorbates](recipes/carried-adsorbates.md).) To get the starts from the relaxed
surface, relax it first in a campaign of its own and name that campaign with `--from`:
`mechanet generate --on oxidised --from DIR` takes the surface, its relaxed structure and
the finished calculations from any campaign of the same project (`--from none` uses none;
an ID is then still read from the coverage campaign, for its pattern only).
A campaign built from another slab file, or run with other INCAR or KPOINTS files, is
refused: its energies would not be comparable. Other `vasp` or `frequency` settings in
project.yaml are noticed when the copied calculations are prepared: `prepare` refuses a copy
prepared with other settings, unless they differ only in tags that leave the energy surface
alone ([see below](#what-a-mechanism-campaign-takes-over)).

### A second pass around a surface

`mechanet generate --coverage --on ID` builds the coverage states around a surface instead
of around the slab: the combinations of `scope.coverage` are counted from the surface. With
`max_changed_sites: 2` this probes, for example, OOH, OO and water next to a surface that a
first pass with O and OH brought out, at a fraction of the cost of every combination. The
campaign goes to `<project>/coverage_on_NAME`. Surfaces that another campaign of the project has
already started or computed are left out ([rounds](#rounds-a-new-campaign-each)).

### What a project has computed

After a few campaigns the same surface can lie in several of them. It may have been computed
in one, copied into another, or reached by a start of a third that relaxed into it.
`mechanet record` reads every campaign of the project and shows it all in one place:

```bash
mechanet record
```

Every finished relaxation is filed once:

* **Under the pattern it relaxed into**, whatever its start was built as. A pattern and its
  copies shifted by a lattice translation of the slab are one pattern. A structure that relaxed
  into a pattern its campaign does not list is filed too, under the pattern it shows.
* **Within that pattern, under the minimum it reached.** It is either a minimum of its own or a
  repeat of one found before
  ([one intermediate, several minima](../science/relaxed-structures.md#one-intermediate-several-minima)).
* **A calculation copied by `generate --from` counts once.**

The record also lists two kinds of pattern that hold no structure:

* patterns that were built but whose every start relaxed into another pattern;
* patterns that wait for a start to finish.

Energies are compared only between campaigns whose energy surfaces are the same:

* the same slab, with the same fixed atoms, the same sites and the same KPOINTS;
* the same INCAR of the relaxation the energies come from (02_final), as it runs: its template
  with the tags project.yaml adds. Tags that leave the energy surface alone do not count:
  parallelization (KPAR, NCORE, NPAR), convergence (NELM, EDIFF, EDIFFG), the algorithm and the
  mixing, output (LWAVE, LCHARG, LORBIT) and the starting moments (MAGMOM). The INCAR of 01_loose
  does not count either: it only says where 02_final starts;
* the same `vasp.dft_u` and `vasp.potcar_variants`.

A campaign built with another ENCUT, say, is listed as a group of its own, and the record names
the tags that differ. A round run with other KPAR and NCORE, for another machine, stays in the
group.

The command reads what each campaign's last `mechanet collect` wrote and changes no campaign. It
writes three files into `<project>/record/`:

* `record.json`: everything;
* `patterns.csv`: one row per pattern, with its structures, minima, repeats, lowest energy and
  spread;
* `structures.csv`: one row per structure, with the three numbers of its comparison.

Run `collect` on a campaign first. A campaign without tables counts with its starts, as
running, but its structures are not read; the record also says when relaxations finished after
the last collect.

#### Counts, starts and sources

For each group the record counts the patterns three ways:

* **attempted**: built with a start of their own;
* **observed**: holding at least one structure;
* **observed only**: holding structures although no start was built as them, because starts
  built as other patterns relaxed into them.

A statement such as "every surface near the stable one was computed" rests on these counts, not
on the number of starts.

Each structure also names what its start was built from (its parent: the slab file, or a relaxed
surface of another campaign) and the kind of start. `start_families` in `patterns.csv` counts the
different ones among a pattern's structures. Several structures built from one parent in one way
are not independent samples of the pattern.

`--only DIR` (repeat it for several) reads the campaigns named and no other. `record.json` lists
every campaign it read with the sha256 of the files it read from it, so a later reader can tell
whether a campaign has changed since.

#### One diagram from all the campaigns

With a potential window, the record also draws the surface Pourbaix diagram of each group from
all its campaigns and lists the candidates in the window, as `pourbaix --window` does for one
campaign:

```bash
mechanet record --window 1.0:1.8 --scale RHE
```

Each pattern takes the energy of its lowest structure in any campaign of the group. The level is
that of `pourbaix --screening`: the relaxed energy (02_final E0) plus the tabulated ZPE − TS. From
one campaign alone, the record gives the stable surfaces and the candidates that
`pourbaix --screening` gives for that campaign. There is one exception. A campaign built on a
relaxed surface can keep a pattern and its shifted copy apart, when that surface differs between
the sites they occupy. The record still counts them as one pattern, with the energy of the lower.

It draws the diagram twice:

* from the structures `collect` accepts, the ones `pourbaix` uses;
* with the held structures as well, those that relaxed into a pattern their campaign does not
  list. A held structure whose reading rests on one number (a distance between the two limits of
  a bond, a molecule that nearly counts as free) is left out of both.

A held structure counts once someone has decided on it (`review --discover`). Until then the
record shows both diagrams and says what the held structures change. Each candidate names the
structure that gives its energy, and says when that structure is a held one.

The record marks every pattern that lies outside the site states the coverage campaigns of the
group declare (`scope.coverage.states`), such as water on a metal when the coverage lists only O
and OH. Such a pattern competes in the diagram, but the coverage did not set out to compute it:
build around it only after a decision.

The other settings are those of `pourbaix`: `--margin`, `--window-pH`, `--potential` and
`--references`. The temperature, the pH, the water pressure and the tabulated corrections are
those of the group's first campaign; the record warns when another campaign of the group sets
them otherwise. The candidates go to `record/candidates.csv`, one row per candidate and diagram.

### Rounds: a new campaign each

A coverage is often computed in rounds: a first pass, then more states or sites, or the states
around a surface the first pass brought out. Each round is a campaign of its own, and no campaign
is changed once it is built. Before a coverage campaign is built, `generate` asks the record of
the project:

* **A surface that another campaign has started or computed is left out.** That holds whether
  the campaign holds a structure of it (built as it, arrived from another start, or held), has a
  start of it that is still running, or saw every start of it relax into another surface. It
  also holds under any name: a copy shifted by a lattice translation of the slab is the same
  surface.
* **Only comparable campaigns count**, by the rule of the record: another KPAR or NCORE does not
  matter, another ENCUT does. A campaign that is not comparable is named with what differs, and
  its surfaces are built again.
* **A surface left out stays in the network**, marked `known_elsewhere` with where its structure
  lies, and gets no start. The slab as given is left out too once another campaign has it.
* **When nothing new is left, `generate` refuses** instead of writing an empty campaign.

```bash
mechanet generate --coverage --count          # how many surfaces are known, how many new
mechanet generate --coverage --out round2     # builds only the new ones
mechanet generate --coverage --on ID          # the states around a surface, new ones only
```

`--build-known` builds every surface again, as before.

A round alone holds only its new surfaces, so its own `pourbaix` would leave the others out, and
it says so. Draw the diagram of all the rounds with `mechanet record --window LO:HI`. Collect each
round as it finishes: the record reads the campaigns where they are, and a round copies nothing
from the others.

### What a mechanism campaign takes over

A campaign for a mechanism (`generate`, or `generate --on ID` without `--coverage`) needs every
intermediate of its cycles in itself, so it does not leave a known one out. It takes over what
the comparable campaigns of the project computed, for each intermediate in turn:

1. **A lower structure found in another start.** One relaxed from a start built as another
   intermediate (or held there, unless its reading rests on one number) may lie lower than every
   calculation of the intermediate itself, by more than 5 meV. Then the intermediate gets one
   start at the positions of that structure, its atoms renamed as for the surface, and is
   relaxed again here, which takes a few steps. Its own calculations stay where they are.
2. **Otherwise, its own calculations are copied**, from whichever campaign holds them, each once.
   The copy of `--from` comes first, as before.
3. **What no campaign has gets fresh starts.**

`generate` says how many intermediates start from a structure found elsewhere. The build report
lists them with both energies, together with the calculations left behind
(`taken_over.started_from_found`, `taken_over.not_copied`). Only campaigns that have been
collected are read; collect them before you build. A structure that cannot be renamed is listed
with the reason (`taken_over.not_renamed`), and the intermediate falls back to steps 2 and 3. A
structure that only exists as a shifted copy, on other sites, is not taken over yet.
`--build-known` takes over nothing but the copies of `--from`, as before; `--from none` takes over
nothing at all.

A copied calculation keeps the settings it was prepared with: its `plan.json` and INCARs stay as
they ran, so that `collect` still accepts what it computed. When the new campaign differs from
them only in tags that leave the energy surface alone (KPAR and NCORE for other nodes, NELM,
EDIFF, ALGO, LWAVE, the starting moments, ...), `prepare` keeps the copy and says which tags
differ; a later stage of it (04_static, 05_freq) runs with its own settings too, and the layout
of the jobs is checked against them. Any other difference (ENCUT, say) is refused: build without
copies (`--build-known`, or `--from none`), or restore the settings.
