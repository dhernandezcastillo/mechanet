# Tutorial 5: Other reactions and your own mechanisms

You build the chlorine-evolution network of RuO2(110), load hydrogen evolution on Pt(111) from a
plugin, and write a mechanism family of your own, all on any computer.

:::{container} mn-chips
{bdg-success}`Needs: any computer; git for step 3` {bdg-info}`You learn: init --reaction · init --plugin · a mechanism family` {bdg-light}`Result: CER and HER networks, and cycles of your own`
:::

Steps 1 and 2 run chlorine evolution, steps 3 and 4 hydrogen evolution from a plugin, and steps 5
to 7 a family you write yourself. All three parts work in one folder.

## 1. Build the chlorine-evolution network

A project computes one reaction, chosen at `init`. `--reaction cer` builds chlorine evolution,
2 Cl⁻ → Cl₂ + 2 e⁻, on the RuO2(110) slab of [Tutorial 1](first-network.md):

```bash
$ mkdir other-reactions && cd other-reactions
$ mechanet examples RuO2_110
$ mechanet init RuO2_110.vasp cer --reaction cer --yes
```

```text
...
  [note] this scope leaves out 1 of the 3 mechanism families of cer:
           cer_volmer_tafel: Two Volmer steps and Tafel recombination on neighbouring bare sites
         their intermediates and cycles are not built. scope.families in project.yaml adds a family; the scope `all` builds every one
  [note] no cluster profile yet: run `mechanet cluster import JOB_SCRIPT --name NAME` with a job script that runs VASP on your HPC system, then set `cluster:` in project.yaml
wrote cer/project.yaml (4 sites; families: cer_volmer_heyrovsky, cer_ocl; protocol: preset pbe-d3 (review inputs/INCAR_*); cluster: not set)
...
```

The sites are those of Tutorial 1. The project differs from the OER one in five places:
`reaction: cer`, the families, Cl in `vasp.potcar_variants` and in `vasp.magmom_by_element`, and the
potentials, 1.36, 1.46 and 1.56 V on the SHE scale. Build it:

```bash
$ cd cer
$ mechanet generate
$ mechanet cycles
```

```text
campaign: .../cer/campaign
  candidate nodes: 9
  computed nodes: 5
  symmetry equivalent nodes: 4
  unique initial structures: 7
  proposed edges: 12
  complete stoichiometric cycles: 6
  symmetry unique cycles: 3
  WARNING: No cluster profile in project.yaml: set `cluster:` and run `mechanet cluster use NAME .../cer/campaign` before submitting.
id                          family                reaction  steps  symmetry_representative  all_starts_built
--------------------------  --------------------  --------  -----  -----------------------  ----------------
cer_volmer_heyrovsky_m0038  cer_volmer_heyrovsky  cer       2      True                     True
cer_volmer_heyrovsky_m0046  cer_volmer_heyrovsky  cer       2      False                    True
cer_ocl_a0016               cer_ocl               cer       2      True                     True
cer_ocl_a0019               cer_ocl               cer       2      False                    True
cer_ocl_m0038               cer_ocl               cer       2      True                     True
cer_ocl_m0046               cer_ocl               cer       2      False                    True
```

`cer_volmer_heyrovsky` adsorbs Cl on the bare Ru and releases Cl₂ with a second chloride; `cer_ocl`
forms OCl on an oxygen-covered site, a bridging O or a Ru that carries O. `cer_volmer_tafel`, two Cl
recombining on neighbouring bare sites, is built on request: add it to `scope.families`
([mechanism families](../science/families/index.md)).

:::{admonition} Check
:class: mn-check
Six cycles, three of them symmetry representatives, and `all_starts_built` is `True` for each.
:::

## 2. Read a chlorine-evolution cycle

```bash
$ mechanet show-cycle cer_ocl_m0038
```

```text
cer_ocl_m0038: Chlorine evolution through *OCl on an oxygen-covered site  [cer_ocl; cer]
  CER intermediates on rutile (110) cus sites (Hansen et al. 2010); transferred to this surface. Sources: Hansen et al. 2010
  sites: 38 = m0038: open site on Ru a0038 (bare)
  1. *O₃₈ + Cl⁻ → *OCl₃₈ + e⁻         electrochemical
       n_m0038O_d0b786 -> n_m0038OCl_e1a4a5   [*O + Cl- -> *OCl + e-]
  2. *OCl₃₈ + Cl⁻ → *O₃₈ + Cl₂ + e⁻   electrochemical
       n_m0038OCl_e1a4a5 -> n_m0038O_d0b786   [*OCl + Cl- -> *O + Cl2 + e-]
  symmetry-equivalent: cer_ocl_m0046
```

On the open Ru the OCl route runs on the oxygen-covered Ru, `*O₃₈`, and never visits the bare slab:
each step takes up one Cl⁻ and gives one electron to the electrode. Cl₂ joins the molecular
references, so their inputs now include it:

```bash
$ mechanet references --molecules refs
```

```text
wrote refs/H2, refs/H2O, refs/Cl2
run relax/, copy CONTCAR to freq/POSCAR, run freq/, then `mechanet references --collect refs`
```

They run on the HPC system like those of oxygen evolution
([molecular references](../user-guide/recipes/references.md)). The analysis then works on the SHE
scale, from the Cl₂/Cl⁻ equilibrium at 1.358 V, and `mechanet thermo --activity Cl-=0.5` sets the
chloride activity (1 by default). To compare with oxygen evolution on the same slab, run both
reactions with identical inputs and analyse them at the same potentials and pH:
[CER against OER selectivity](../user-guide/recipes/cer-vs-oer.md).

:::{admonition} Check
:class: mn-check
Two steps, each with one Cl⁻ in and one e⁻ out, and Cl₂ leaves in the second. `refs/` has a folder
for each of H2, H2O and Cl2.
:::

## 3. Load hydrogen evolution from a plugin

A reaction that MechaNet does not have comes from a plugin, a Python file. `examples/plugins/her.py`
of the repository adds hydrogen evolution in about 60 lines: a reservoir species (H₂), the reaction
(2 H⁺ + 2 e⁻ → H₂ on the RHE scale), an adsorbate (H on top of a metal, 1.6 Å) and a family (Volmer,
then Heyrovsky, on every bare site). The installed package does not include it, so get the sources
and start a Pt(111) project with it:

```bash
$ cd ..
$ git clone --depth 1 --branch v0.2.0a1 https://github.com/dhernandezcastillo/mechanet.git mechanet-src
$ mechanet examples Pt_111
$ mechanet init Pt_111.vasp pt --plugin mechanet-src/examples/plugins/her.py --reaction her --yes
```

```text
Pt_111.vasp: Pt36 (36 atoms)
  ...
  proposed reactive sites (9): 9x open_metal empty
       m0010  open_metal native empty on a0010
       ...
       m0036  open_metal native empty on a0036
  symmetry: 8 lattice translation(s) within 0.005 A -> 1 site class(es) by translation; spglib 54 surface operation(s)
  ...
  [note] plugin file(s) copied into pt/plugins; the project loads these copies
wrote pt/project.yaml (9 sites; families: her_volmer_heyrovsky; protocol: preset pbe-d3 (review inputs/INCAR_*); cluster: not set)
...
```

`--plugin` loads the file before the questions, so `--reaction` can name the reaction it adds.
`init` copies the file into `pt/plugins/`, lists it under `plugins:` in `project.yaml`, chooses the
HER family and writes the HER potentials, 0, −0.1 and −0.2 V vs RHE. The nine Pt of the top layer
are the sites. In a project folder, `mechanet plugins` lists what its plugins add:

```bash
$ cd pt
$ mechanet plugins
```

```text
Reactions:
name  scale  net                     title
----  -----  ----------------------  ---------------------------
cer   SHE    2Cl- -> Cl2 + 2e-       Chlorine evolution reaction
her   RHE    2H+ + 2e- -> H2         Hydrogen evolution reaction
oer   RHE    2H2O -> 4H+ + O2 + 4e-  Oxygen evolution reaction

Reservoir species:
name  charge  phase    origin
----  ------  -------  ---------------------
...
H2    0       gas      .../pt/plugins/her.py

Mechanism families:
name                      reaction  core   origin                 description
...
her_volmer_heyrovsky      her       True   .../pt/plugins/her.py  Volmer-Heyrovsky HER on bare top sites

Adsorbates:
name   geometry  description
...
H      atom      Adsorbed hydrogen
...
```

:::{admonition} Check
:class: mn-check
`her` is among the reactions, `her_volmer_heyrovsky` comes from `pt/plugins/her.py`, and the
adsorbate `H` is listed.
:::

## 4. Build the HER network of Pt(111)

```bash
$ mechanet generate
$ mechanet plan
$ mechanet show-cycle her_volmer_heyrovsky_m0010
```

```text
campaign: .../pt/campaign
  candidate nodes: 10
  computed nodes: 2
  symmetry equivalent nodes: 8
  unique initial structures: 2
  proposed edges: 18
  complete stoichiometric cycles: 9
  symmetry unique cycles: 1
  WARNING: No cluster profile in project.yaml: set `cluster:` and run `mechanet cluster use NAME .../pt/campaign` before submitting.
campaign (her): 10 intermediates (2 computed, 8 symmetry images), 18 steps, 9 cycles (1 symmetry-unique)
  cycles by family: her_volmer_heyrovsky 9
  starting structures: 2
  ...
her_volmer_heyrovsky_m0010: Volmer-Heyrovsky HER on bare top sites  [her_volmer_heyrovsky; her]
  Volmer-Heyrovsky on a top site. Sources: Norskov et al. 2005
  sites: 10 = m0010: open site on Pt a0010 (bare)
  1. *₁₀ + H⁺ + e⁻ → *H₁₀        electrochemical
       ref -> n_m0010H_7b060c   [Volmer: * + H+ + e- -> *H]
  2. *H₁₀ + H⁺ + e⁻ → *₁₀ + H₂   electrochemical
       n_m0010H_7b060c -> ref   [Heyrovsky: *H + H+ + e- -> * + H2]
  symmetry-equivalent: her_volmer_heyrovsky_m0011, her_volmer_heyrovsky_m0016, ...
```

The nine top sites are equivalent, so two calculations, the bare slab and H on one site, cover all
nine cycles. Placement, the VASP stages, thermodynamics, pathways and Pourbaix diagrams come from
MechaNet unchanged. `generate` copies the plugin into the campaign as well
(`campaign/inputs/plugins/her.py`), so the campaign keeps its reaction wherever you copy it. To share
a plugin, package it with an entry point in the `mechanet.families` group that points at its
`register` function; `pip install` then makes it available to every project.
[Tutorial 8](plugin.md) writes this plugin part by part, and
[Example: hydrogen evolution](../extend/example-her.md) says what it declares and what its tests check.

:::{admonition} Check
:class: mn-check
10 intermediates of which 2 are computed, 9 cycles of which 1 is unique, and 2 starting structures.
The Volmer step takes up H⁺ + e⁻ to form \*H; the Heyrovsky step takes up another and releases H₂.
:::

## 5. Write a mechanism family

A family is a Python function that writes intermediates, steps and cycles for the sites of a slab.
This one runs the adsorbate-evolution cycle on an open Ru whose neighbour is held as O. (MechaNet can
also build a whole mechanism on such a surface, see [surface first](../user-guide/surface-first.md);
here the point is how a family is written.) Start an OER project with the `aem` scope:

```bash
$ cd ..
$ mechanet init RuO2_110.vasp mine --scope aem --yes
```

```text
...
wrote mine/project.yaml (4 sites; families: aem; protocol: preset pbe-d3 (review inputs/INCAR_*); cluster: not set)
...
```

Save this as `mine/my_families.py`:

```python
"""My mechanisms: the adsorbate-evolution cycle next to an oxidised neighbour."""
from mechanet.plugins import Family


def aem_o_neighbour(ctx):
    family = "aem_o_neighbour"
    for a, b in ctx.nearby_pairs():
        for site, neighbour in ((a, b), (b, a)):
            # the cycle runs on a terminal-class site; the neighbour is held as O,
            # unless O is already its native state (then this is plain aem)
            if ctx.site_class(site) != "terminal" or ctx.native[neighbour] == "O":
                continue
            n = {s: ctx.node({site: s, neighbour: "O"}, family, f"{site}+{neighbour}")
                 for s in ("empty", "OH", "O", "OOH")}
            ctx.oer_cycle(
                f"{family}_{site}_{neighbour}",
                [  # (from, to, H2O consumed, O2 released, note); each step moves one H+ + e-
                    (n["empty"], n["OH"], 1, 0, "OH forms from water"),
                    (n["OH"], n["O"], 0, 0, "OH deprotonates"),
                    (n["O"], n["OOH"], 1, 0, "Water attacks the oxo"),
                    (n["OOH"], n["empty"], 0, 1, "OOH deprotonates and O2 leaves"),
                ],
                family,
            )


def register(registry):
    registry.add_family(
        Family("aem_o_neighbour", aem_o_neighbour, "oer",
               "Adsorbate evolution next to an O-covered neighbour")
    )
```

Then, in `mine/project.yaml`, add the family to the scope and the file to the plugins:

```yaml
scope:
  families: [aem, aem_o_neighbour]
...
plugins: [./my_families.py]
```

The pieces you used:

| In your family | What it gives you |
|---|---|
| `ctx.sites`, `ctx.native[site]` | The reactive sites of project.yaml and their native states |
| `ctx.site_class(site)` | `terminal` (one metal: a terminal ligand or an open metal) or `bridge` |
| `ctx.nearby_pairs()` | Site pairs within `scope.pair_max_distance_A` (3.3 Å) |
| `ctx.node({site: status, ...}, family, label)` | An intermediate. Statuses are adsorbate names (`mechanet plugins` lists them); the same occupation written by two families is one intermediate |
| `ctx.oer_cycle(id, links, family)` | An OER cycle from (from, to, H2O consumed, O2 released, note) links; the H⁺ + e⁻ pairs follow from the atoms |
| `ctx.step(a, b, family, note, given={...})`, `ctx.cycle(id, steps, family)` | The general form for any reaction, as in `her.py` |

:::{admonition} Check
:class: mn-check
`mine/` holds `my_families.py` next to `project.yaml`, and `scope.families` names `aem_o_neighbour`.
:::

## 6. Build and read your cycles

```bash
$ cd mine
$ mechanet generate
$ mechanet cycles --family aem_o_neighbour
$ mechanet show-cycle aem_o_neighbour_m0038_m0046
```

```text
campaign: .../mine/campaign
  candidate nodes: 14
  computed nodes: 8
  symmetry equivalent nodes: 6
  unique initial structures: 18
  proposed edges: 20
  complete stoichiometric cycles: 6
  symmetry unique cycles: 3
  4 starts point at a neighbour that no other start of the intermediate donates a hydrogen bond to (hbond_acceptor_variants: 2)
  WARNING: No cluster profile in project.yaml: set `cluster:` and run `mechanet cluster use NAME .../mine/campaign` before submitting.
id                           family           reaction  steps  symmetry_representative  all_starts_built
---------------------------  ---------------  --------  -----  -----------------------  ----------------
aem_o_neighbour_m0038_m0046  aem_o_neighbour  oer       4      False                    True
aem_o_neighbour_m0046_m0038  aem_o_neighbour  oer       4      True                     True
aem_o_neighbour_m0038_m0046: Adsorbate evolution next to an O-covered neighbour  [aem_o_neighbour; oer]
  Proposed on this surface
  sites: 38 = m0038: open site on Ru a0038 (bare); 46 = m0046: open site on Ru a0046 (bare)
  1. *₃₈ · *O₄₆ + H₂O → *OH₃₈ · *O₄₆ + H⁺ + e⁻     electrochemical
       n_m0046O_940db2 -> n_m0038OH_m0046O_b0631e   [OH forms from water]
  2. *OH₃₈ · *O₄₆ → *O₃₈ · *O₄₆ + H⁺ + e⁻          electrochemical
       n_m0038OH_m0046O_b0631e -> n_m0038O_m0046O_45a0e8   [OH deprotonates]
  3. *O₃₈ · *O₄₆ + H₂O → *OOH₃₈ · *O₄₆ + H⁺ + e⁻   electrochemical
       n_m0038O_m0046O_45a0e8 -> n_m0038OOH_m0046O_8adfe2   [Water attacks the oxo]
  4. *OOH₃₈ · *O₄₆ → *₃₈ · *O₄₆ + O₂ + H⁺ + e⁻     electrochemical
       n_m0038OOH_m0046O_8adfe2 -> n_m0046O_940db2   [OOH deprotonates and O2 leaves]
  symmetry-equivalent: aem_o_neighbour_m0046_m0038
```

On RuO2(110) the family adds two cycles, one per open Ru, related by symmetry. The neighbour keeps
its O throughout (`*O₄₆`). The cycle starts and ends at `n_m0046O_940db2`, the slab with O on the
other Ru, which is also an intermediate of `aem`: one occupation is one intermediate, whichever family
writes it. The campaign keeps a copy of your file (`campaign/inputs/plugins/my_families.py`).

A step whose atoms do not add up, or a cycle that is not exactly one turnover, stops `generate`, so a
mistake costs seconds, not node-hours. With `0` in place of `1` for the O₂ of the last step:

```text
ERROR: oer: step does not balance; unaccounted atoms {'H': 1.0, 'O': 2.0} (surface change {'H': -1, 'O': -2}, given {})
```

A build that stops removes what it wrote, so `generate` runs again as soon as the file is corrected.

:::{admonition} Check
:class: mn-check
Two cycles of `aem_o_neighbour`, four steps each with one H⁺ + e⁻, two H₂O in and one O₂ out.
`symmetry-equivalent` names the other.
:::

## 7. Count the pathways through your intermediates

```bash
$ mechanet pathways
```

```text
38 cycles of up to 6 steps on 2 sites: 6 of 6 curated cycles recovered, 32 discovered (16 symmetry-unique), 13 steps proposed
files: campaign/pathways/pathways.json, campaign/pathways/pathways.csv
```

Your intermediates join the graph that `pathways` searches: with `aem` alone, the census of this slab
finds 6 cycles, 2 of them discovered. [Pathway discovery](../science/pathways.md) explains how the
steps between intermediates are proposed.

:::{admonition} Check
:class: mn-check
6 of 6 curated cycles recovered: the four of `aem` and your two.
:::

## What you did

- Built the chlorine-evolution network of RuO2(110) with `mechanet init --reaction cer`.
- Read a chlorine-evolution cycle and wrote the inputs of its molecular references.
- Loaded hydrogen evolution from a plugin file with `mechanet init --plugin`.
- Built the HER network of Pt(111): two calculations for nine cycles.
- Wrote a mechanism family of your own and added it to a project.
- Built and read its cycles, and counted the pathways through them.

Next: [Tutorial 6: Surface first](surface-first.md)
