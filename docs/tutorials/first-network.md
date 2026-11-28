# Tutorial 1: Your first OER network

On any computer, you build the oxygen-evolution network of RuO2(110), with {{ n_intermediates }}
intermediates, {{ n_steps }} steps, {{ n_cycles }} catalytic cycles and {{ n_starts }} starting
structures ready for VASP, and read its cycles as reaction equations.

:::{container} mn-chips
{bdg-success}`Needs: any computer` {bdg-info}`You learn: examples · init · generate · plan · show-cycle · pathways` {bdg-light}`Result: a network and its starting structures`
:::

## 1. Get an example slab

MechaNet comes with three example slabs, so all you need is MechaNet itself
([Install](../get-started/install.md)). Make a folder and write the RuO2(110) slab into
it:

```bash
$ mkdir oer-tutorial && cd oer-tutorial
$ mechanet examples RuO2_110
```

```text
wrote RuO2_110.vasp (RuO2(110) 2x1, 48 atoms: bridging O and coordinatively unsaturated Ru (OER benchmark))
next: mechanet init RuO2_110.vasp ruo2
```

`mechanet examples` without a name lists all three: RuO2(110), IrO2(110) and Pt(111).

:::{admonition} Check
:class: mn-check
`RuO2_110.vasp` is in the folder, and the `next:` line names the command of step 2.
:::

## 2. Create the project

`mechanet init` reads the slab, reports what it found, and then asks what the structure alone cannot
answer:

```bash
$ mechanet init RuO2_110.vasp ruo2
```

```text
RuO2_110.vasp: O32 Ru16 (48 atoms)
  vacuum along c (gap 16.6 A, high); normal [0.0, 0.0, 1.0]
  active side: +c [high: the fixed atoms sit on the other side]; thickness 12.016 A, 12 layers
  fixed region: 22 fixed / 26 movable atoms (from file)
  roles: ligand O; metal Ru
  bulk-like CN: Ru=6 (interior atoms)
  proposed reactive sites (4): 2x bridge O, 2x open_metal empty
       a0016  bridge     native O
       a0019  bridge     native O
       m0038  open_metal native empty on a0038
       m0046  open_metal native empty on a0046
  exposed ligands not proposed: 4 lattice-like (three or more metals)
  symmetry: 1 lattice translation(s) within 0.005 A -> 2 site class(es) by translation; spglib 8 surface operation(s)
  site pairs within 3.3 A: 4
  frequency region proposal: 2 atoms (reactive ligand atoms and their H; every added atom is active too)
  formal count: average metal oxidation state 4.0; bare O: 2 on the active face, 28 inside, 2 on the opposite face
```

It found the reactive sites: two bridging O and two open Ru, the coordinatively unsaturated Ru that
miss one O. `a0016` is the 16th atom of the slab file, and `m0038` is the open site on Ru `a0038`.
[Tutorial 2](own-slab.md#2-inspect-before-you-commit) reads every line of this report.

Then come four questions. Press Enter at each to accept the proposal, the choice marked `*` or the
capital letter:

```text
  [ask] Use the 4 proposed reactive site(s)? [Y/n]
  [ask] Reaction
      1) cer: Chlorine evolution reaction
     *2) oer: Oxygen evolution reaction
        choice [2]:
  [ask] Mechanism scope
      1) aem: adsorbate evolution (*OH, *O, *OOH) on each terminal site and open metal [aem]
      2) aem+bifunctional: AEM plus proton transfer to a neighbouring acceptor site [aem, bifunctional]
     *3) core: every core family of the reaction (the curated literature set) [aem, surface_bridge, pair_coupling, terminal_bridge_coupling, bifunctional, hydrated, walden]
      4) all: every registered family of the reaction, including the expensive ones [...]
        choice [3]:
  [note] this scope leaves out 5 of the 12 mechanism families of oer:
           oo_oo: OO/OO recombination (O4) hypothesis on terminal pairs; writes separate TS-search seeds
           ...
         their intermediates and cycles are not built. scope.families in project.yaml adds a family; the scope `all` builds every one
  [ask] Partial-Hessian region: the 2 reactive ligand atoms and their H (every added atom is active too)? [Y/n]
  [note] no cluster profile yet: run `mechanet cluster import JOB_SCRIPT --name NAME` with a job script that runs VASP on your HPC system, then set `cluster:` in project.yaml
wrote ruo2/project.yaml (4 sites; families: aem, surface_bridge, pair_coupling, terminal_bridge_coupling, bifunctional, hydrated, walden; protocol: preset pbe-d3 (review inputs/INCAR_*); cluster: not set)
site map: ruo2/slab/site_map.html
next:
  review ruo2/project.yaml and inputs/INCAR_* (open slab/site_map.html to check the sites)
  mechanet generate ruo2
  mechanet plan ruo2/campaign
  mechanet submit ruo2/campaign --pilot            # preview; add --execute to submit
```

The scope is the list of mechanism families to build. It decides how many intermediates, and so how
many calculations, you get ([choosing the scope](../user-guide/scope.md)). The last question sets
which atoms vibrate in the frequency calculations: the two bridging O, and every atom an
intermediate adds ([vibrations](../science/vibrations.md)). `mechanet init RuO2_110.vasp ruo2 --yes`
accepts every proposal without asking.

| Written by `init` | What it is |
|---|---|
| `ruo2/project.yaml` | Every decision of the study, in one file you can edit |
| `ruo2/slab/site_map.html` | A picture of the sites, to check them |
| `ruo2/inputs/INCAR_loose`, `INCAR_final`, `KPOINTS` | DFT inputs from the `pbe-d3` preset; review them before production ([DFT inputs](../user-guide/dft-inputs.md)) |
| `ruo2/inputs/references.yaml` | The molecular references, H2 and H2O, to compute later ([molecular references](../user-guide/recipes/references.md)) |

:::{admonition} Check
:class: mn-check
`ruo2/` holds `project.yaml`, `slab/` and `inputs/`, and the last lines name the next commands.
Nothing has been computed yet.
:::

## 3. Check the sites

Open `ruo2/slab/site_map.html` in a browser; it needs no server.
<a href="../site-map-ruo2.html">Open the interactive site map</a> of this example to try it here.

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item}
**The site map**

![The site map of RuO2(110): two bridging O and two open Ru sites](../images/site-map-ruo2.png)
:::

:::{grid-item}
**Rotate the slab in 3D**

```{raw} html
:file: ../_generated/slab_3d.html
```
:::
::::

The top view looks down onto the active side. Orange rings mark the two bridging O (`a0016`,
`a0019`), green rings the two open Ru (`m0038`, `m0046`), which start empty. Faded atoms are periodic
images, the dashed line is the cell, and hovering an atom shows its ID. The table under the map
lists each site with its metals. The 3D view shows the same slab at an angle: drag it to turn it
and pinch to zoom (or click it and use the mouse wheel); the dashed rings show where an adsorbate
on an open Ru will sit.

:::{admonition} Check
:class: mn-check
Four rings on the top layer, two orange and two green, each labelled with its site ID. If a site
were missing or wrong, you would correct it in `project.yaml` now
([setting up a project](../user-guide/setting-up.md#correct-sites-roles-and-regions)).
:::

## 4. Read the project file

Open `ruo2/project.yaml` in a text editor. Most lines carry a comment: `[auto]` marks what `init`
detected without asking, `[confirmed]` what you answered, and `[file]` what comes from the slab
file. The part that decides the network:

```yaml
slab:
  file: slab/RuO2_110.vasp
  vacuum_axis: 2                  # [auto] lattice vector across the vacuum
  surface_sign: 1                 # [auto] +1: the active side faces +normal
  fixed: {source: file}           # [file] selective dynamics of the slab file
  frequency_atoms: [a0016, a0019]  # [confirmed] partial-Hessian region (added atoms join it)
  roles: {}                       # element role overrides, e.g. {Mg: spectator, La: metal}

sites:                            # [confirmed] reactive sites; delete an entry to exclude it
  - {id: a0016, kind: bridge, native: O}
  - {id: a0019, kind: bridge, native: O}
  - {id: m0038, kind: open_metal, native: empty, metal: a0038}
  - {id: m0046, kind: open_metal, native: empty, metal: a0046}

scope:
  # [confirmed]
  families: [aem, surface_bridge, pair_coupling, terminal_bridge_coupling, bifunctional, hydrated,
             walden]
  pair_max_distance_A: 3.3        # two-site families pair sites within this distance
```

Every value is used as written. A misspelled key is refused with the closest known one, so edits
are safe to try; with `ph: 0` in place of `pH: 0`, the next command stops with

```text
ERROR: .../ruo2/project.yaml is not a valid mechanet project:
  - unknown thermodynamics keys: 'ph' (did you mean 'pH'?); known: activities, electronic_mode_corrections, imaginary_tolerance_cm1, low_frequency_cutoff_cm1, pH, potential_scale, potentials_V, references, temperature_K, water_equilibrium_pressure_bar
```

:::{admonition} Check
:class: mn-check
`sites:` lists the four sites of the site map, and `scope.families` the seven core families of
oxygen evolution. [project.yaml](../reference/project-yaml.md) describes every key.
:::

## 5. Build the network

`mechanet generate` turns the project into a campaign: the network of intermediates, steps and
cycles, and the starting structures of the calculations. It takes a minute or two and runs no DFT.

```bash
$ cd ruo2
$ mechanet generate
```

```text
campaign: .../ruo2/campaign
  candidate nodes: 65
  computed nodes: 36
  symmetry equivalent nodes: 29
  unique initial structures: 80
  proposed edges: 154
  complete stoichiometric cycles: 106
  symmetry unique cycles: 53
  14 starts point at a neighbour that no other start of the intermediate donates a hydrogen bond to (hbond_acceptor_variants: 2); 13 neighbours within reach got no start of their own (build_report.json: start_kinds)
  the 3 starts of a coupled pair are built at bonding distance from the metals of the two sites (geometry.coupled_pair_bonded)
  WARNING: No cluster profile in project.yaml: set `cluster:` and run `mechanet cluster use NAME .../ruo2/campaign` before submitting.
```

The candidate nodes are the {{ n_intermediates }} intermediates. Some are lattice-translation images
of others, the same calculation shifted by a lattice vector: these `symmetry equivalent nodes` take
the energy of their partner, and only the `computed nodes` are calculated. An intermediate can get
more than one starting placement, which gives the {{ n_starts }} starting structures; a placement
that a rotation or mirror of the slab turns into another is not written twice.

The {{ n_steps }} edges are the elementary steps, and each of the {{ n_cycles }} cycles adds up to
exactly one turnover, 2 H₂O → O₂ + 4 (H⁺ + e⁻); {{ n_unique }} of them are unique by symmetry. The
two lines about starts are explained in [starting structures](../science/starting-structures.md),
and the warning is expected until [Tutorial 3](cluster.md).

| In `ruo2/campaign/` | What it is |
|---|---|
| `network.json` | The intermediates, steps and cycles |
| `states/` | One folder per starting structure, with its `POSCAR` |

From here on, every command reads the campaign, not `project.yaml`
([building the network](../user-guide/building.md) lists the other files).

:::{admonition} Check
:class: mn-check
{{ n_intermediates }} candidate nodes, {{ n_starts }} unique initial structures and {{ n_cycles }}
cycles, and `campaign/states/` holds one folder per starting structure.
:::

## 6. See what it will cost

```bash
$ mechanet plan
```

```text
campaign (oer): 65 intermediates (36 computed, 29 symmetry images), 154 steps, 106 cycles (53 symmetry-unique)
  cycles by family: aem 4, bifunctional 20, hydrated 24, pair_coupling 24, surface_bridge 4, terminal_bridge_coupling 24, walden 6
  starting structures: 80
  stages: 01_loose -> 02_final -> 04_static -> 05_freq (frequency.central = final)
  relaxation_jobs (01_loose + 02_final): 80
  states_continuing_to_04_static_05_freq (estimate): 54
  frequency_displacements (estimate): 1524
  node-hours: unknown. No finished runs yet: submit the pilot (`mechanet submit --pilot --execute`) and run `mechanet plan` again for a node-hour estimate.
  method card: campaign/method_card.json
```

Every starting structure is one job, a loose and then a final relaxation (`01_loose`, `02_final`).
The relaxed structures of each computed intermediate that lie lowest in energy then continue to a
single point and a partial Hessian by finite displacements (`04_static`, `05_freq`); the two
estimates assume up to two structures per intermediate and count the displacement single points.
Node-hours appear once the pilot of [Tutorial 3](cluster.md) has run. `plan` also writes the method
card, the protocol of the study for your methods section
([writing it up](../user-guide/writing-it-up.md#the-method-card)).

A smaller scope costs less: with `--scope aem`, the same slab gives {{ n_aem_intermediates }} intermediates
and {{ n_aem_starts }} starting structures. [Choosing the scope](../user-guide/scope.md#see-the-cost-before-any-dft)
compares the scopes for this slab.

:::{admonition} Check
:class: mn-check
The first line repeats the counts of `generate`. `node-hours: unknown` is expected: nothing has run
yet.
:::

## 7. Explore the cycles

`mechanet cycles` lists the cycles; `--unique` keeps one of each set related by symmetry:

```bash
$ mechanet cycles --unique
```

```text
id                                                                   family                    reaction  steps  symmetry_representative  all_starts_built
-------------------------------------------------------------------  ------------------------  --------  -----  -----------------------  ----------------
aem_m0038_AEM                                                        aem                       oer       4      True                     True
aem_m0038_bound_OO                                                   aem                       oer       5      True                     True
surface_bridge_a0016_AEM                                             surface_bridge            oer       4      True                     True
surface_bridge_a0016_bound_OO                                        surface_bridge            oer       5      True                     True
pair_coupling_a0016_a0019_0016R_0019R_0016D_0019D_direct             pair_coupling             oer       5      True                     True
...
bifunctional_m0038_a0019_BF1                                         bifunctional              oer       4      True                     True
bifunctional_m0038_a0019_BF2                                         bifunctional              oer       5      True                     True
...
... 13 more (--limit 0 lists all)
```

A cycle ID reads family, site or sites, and route: `aem_m0038_AEM` is adsorbate evolution on the
open Ru `m0038`, and `aem_m0038_bound_OO` the same with O₂ held on the site before it leaves.
`mechanet show-cycle` writes one cycle as reaction equations:

```bash
$ mechanet show-cycle aem_m0038_AEM
```

```text
aem_m0038_AEM: Adsorbate evolution (AEM)  [aem; oer]
  Proposed on this surface. Sources: Rossmeisl et al. 2005, 2007; Man et al. 2011; Dionigi et al. 2020; Shi et al. 2025
  sites: 38 = m0038: open site on Ru a0038 (bare)
  1. *₃₈ + H₂O → *OH₃₈ + H⁺ + e⁻     electrochemical
       ref -> n_m0038OH_9b2a79   [Refill the vacant site from water (or adsorb OH on a bare metal).]
  2. *OH₃₈ → *O₃₈ + H⁺ + e⁻          electrochemical
       n_m0038OH_9b2a79 -> n_m0038O_d0b786   [Paired proton/electron removal.]
  3. *O₃₈ + H₂O → *OOH₃₈ + H⁺ + e⁻   electrochemical
       n_m0038O_d0b786 -> n_m0038OOH_5560a2   [Water attack / hydroperoxo formation hypothesis.]
  4. *OOH₃₈ → *₃₈ + O₂ + H⁺ + e⁻     electrochemical
       n_m0038OOH_5560a2 -> ref   [O2 release with one PCET; path unverified.]
  symmetry-equivalent: aem_m0046_AEM
```

This is the textbook adsorbate-evolution mechanism on the open Ru, with the step that releases O₂
last. `*₃₈` is the bare Ru of site `m0038` (the subscript is the site number) and `*OH₃₈` the same
Ru with OH ([reading the labels](../user-guide/following.md#reading-the-labels)). A step is
electrochemical when an electron crosses the interface. Under each step are the IDs of its two
intermediates, `ref` being the slab as you gave it, and a note. The other families add O–O coupling
between neighbouring sites, proton transfer to a neighbour and water-assisted routes;
`mechanet plugins` lists them all, and [mechanism families](../science/families/index.md) has a page
for each.

:::{admonition} Check
:class: mn-check
Four steps, each with one H⁺ + e⁻: two H₂O in and one O₂ out, one turnover. `symmetry-equivalent`
names the same cycle on the other open Ru.
:::

## 8. Find cycles nobody wrote down

```bash
$ mechanet pathways
```

```text
8002 cycles of up to 6 steps on 2 sites: 106 of 106 curated cycles recovered, 7896 discovered (3948 symmetry-unique), 176 steps proposed
files: campaign/pathways/pathways.json, campaign/pathways/pathways.csv
```

MechaNet adds the elementary steps between intermediates that the families did not write, then
lists every balanced cycle of up to six steps on at most two sites (`--max-length` and `--max-sites`
change the limits). The cycles the families wrote are found again; the rest are discovered. Without energies this is a
census: [Tutorial 4](analysis.md) ranks the cycles and finds the route of lowest overpotential, and
[pathway discovery](../science/pathways.md) explains the method.

:::{admonition} Check
:class: mn-check
All {{ n_cycles }} curated cycles are recovered, so every cycle of step 7 is among them.
`campaign/pathways/pathways.csv` lists them all.
:::

## What you did

- Wrote the RuO2(110) example slab with `mechanet examples`.
- Created a project with `mechanet init` and accepted its proposals.
- Checked the four reactive sites on the site map.
- Read `project.yaml`, where every decision of the study lives.
- Built the network and its starting structures with `mechanet generate`.
- Counted the calculations with `mechanet plan`.
- Read the cycles with `mechanet cycles` and `mechanet show-cycle`.
- Found every balanced cycle with `mechanet pathways`.

Next: [Tutorial 2: Bring your own slab](own-slab.md)
