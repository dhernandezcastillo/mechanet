# Tutorial 2: Bring your own slab

You build a SrCoO3(001) slab with a short script, check what MechaNet reads in it, start a project
with a small scope, correct a setting, and see the DFT inputs one structure gets.

:::{container} mn-chips
{bdg-success}`Needs: any computer` {bdg-info}`You learn: inspect · init --scope · generate --out · prepare --states` {bdg-light}`Result: a project for your own slab`
:::

## 1. Build the slab

MechaNet takes any slab file that ASE reads. It needs vacuum along one lattice vector, and it reads
the active side from the fixed atoms: fix the atoms of the inactive side by selective dynamics.
Without fixed atoms, `init` asks which side is active and proposes layers to fix. A file that lists
an element in two blocks is regrouped by element in the project's copy, and atom IDs follow that
copy.

This script builds SrCoO3(001) with CoO2 on both faces, 2×2 in plane, and fixes its lower half. It
uses ASE, which comes with MechaNet. Save it as `make_slab.py` in a new folder:

```python
# make_slab.py: SrCoO3(001) with CoO2 on both faces, 2x2 in plane, lower half fixed
from ase import Atoms
from ase.constraints import FixAtoms
from ase.io import write

a = 3.829  # cubic SrCoO3 (A); for production, use the bulk relaxed with your own functional

# Seven layers a/2 apart, CoO2 / SrO / CoO2 / ... / CoO2, in fractions of a
layers = []
for k in range(7):
    z = k * a / 2
    if k % 2 == 0:  # CoO2: Co in the middle of the square, O between two Co
        layers += [("Co", 0.5, 0.5, z), ("O", 0.5, 0.0, z), ("O", 0.0, 0.5, z)]
    else:  # SrO: Sr at the corner, O between two Co of the layers above and below
        layers += [("Sr", 0.0, 0.0, z), ("O", 0.5, 0.5, z)]

# 2x2 in plane; one block per element, as a POSCAR lists them, each from the bottom up
symbols, positions = [], []
for element in ("Sr", "Co", "O"):
    for symbol, x, y, z in layers:
        if symbol == element:
            for i in (0, 1):
                for j in (0, 1):
                    symbols.append(symbol)
                    positions.append(((x + i) * a, (y + j) * a, z))

slab = Atoms(symbols, positions=positions, cell=[2 * a, 2 * a, 0], pbc=True)
slab.center(vacuum=7.5, axis=2)  # 15 A of vacuum between the slab and its periodic image

# Fix the lower half (selective dynamics): the top face is the active side
height = slab.positions[:, 2]
fixed = height < height.min() + 0.45 * (height.max() - height.min())
slab.set_constraint(FixAtoms(mask=fixed))
write("SrCoO3_001.vasp", slab, format="vasp", direct=True)
print(f"wrote SrCoO3_001.vasp: {len(slab)} atoms ({slab.get_chemical_formula()}), {fixed.sum()} fixed")
```

```bash
$ python make_slab.py
```

```text
wrote SrCoO3_001.vasp: 72 atoms (Co16O44Sr12), 32 fixed
```

For other facets and terminations, ASE's `ase.build.surface` and pymatgen's `SlabGenerator` build
slabs too; `SlabGenerator.get_slabs()` lists every termination of a facet.

:::{admonition} Check
:class: mn-check
`SrCoO3_001.vasp` lists Sr, Co and O in three blocks under `Selective dynamics`, with `F F F` on the
32 atoms of the lower half and `T T T` on the others.
:::

## 2. Inspect before you commit

`mechanet inspect` reports what MechaNet reads in a slab. It writes no file unless you ask for one,
here the site map:

```bash
$ mechanet inspect SrCoO3_001.vasp --site-map srco_map.html
```

```text
SrCoO3_001.vasp: Sr12 Co16 O44 (72 atoms)
  vacuum along c (gap 15.0 A, high); normal [0.0, 0.0, 1.0]
  active side: +c [high: the fixed atoms sit on the other side]; thickness 11.487 A, 7 layers
  fixed region: 32 fixed / 40 movable atoms (from file)
  roles: ligand O; metal Co; spectator Sr
  bulk-like CN: Co=6 (interior atoms)
  proposed reactive sites (12): 8x bridge O, 4x open_metal empty
       a0065  bridge     native O
       a0066  bridge     native O
       a0067  bridge     native O
       a0068  bridge     native O
       a0069  bridge     native O
       a0070  bridge     native O
       a0071  bridge     native O
       a0072  bridge     native O
       m0025  open_metal native empty on a0025
       m0026  open_metal native empty on a0026
       m0027  open_metal native empty on a0027
       m0028  open_metal native empty on a0028
  symmetry: 3 lattice translation(s) within 0.005 A -> 3 site class(es) by translation; spglib 32 surface operation(s)
  site pairs within 3.3 A: 32
  frequency region proposal: 8 atoms (reactive ligand atoms and their H; every added atom is active too)
  formal count: average metal oxidation state 4.0; bare O: 8 on the active face, 28 inside, 8 on the opposite face
  site map: srco_map.html
```

![The site map of SrCoO3(001): eight bridging O and four open Co sites](../images/site-map-srco.png)

The O between two Co of the top layer are bridge sites, and the five-coordinated Co are open metal
sites; Sr is read as a spectator cation. The 2×2 cell repeats the 1×1 pattern, so three lattice
translations map the slab onto itself. They sort the 12 sites into 3 sets: the four O between Co
along one direction, the four along the other, and the four Co. An intermediate that a translation
maps onto another is the same calculation and is computed once.

| Line of the report | What it decides |
|---|---|
| vacuum, active side | Where adsorbates go; a "low" confidence means `init` asks |
| fixed region | Atoms frozen in every relaxation, from the file or a proposal of bottom layers |
| roles | Each element as `metal`, `ligand`, `spectator` or `nonmetal` |
| bulk-like CN | The coordination of the interior metals; an exposed metal below it is an open metal site |
| reactive sites | `terminal`, `bridge`, `mu3`, `framework` or `open_metal`, with the native occupant |
| exposed ligands not proposed | Exposed O that are no site, such as an O on three or more metals (the line appears for RuO2(110) in [Tutorial 1](first-network.md)); a line under `sites:` makes one reactive |
| symmetry | The translations under which intermediates are computed once; the rotations and mirrors that spglib finds only keep a start from being written twice |
| site pairs | Neighbours within 3.3 Å, for the mechanisms of two sites |
| frequency region | The atoms of the partial Hessian: the reactive O and their H, and every atom an intermediate adds |
| formal count | A diagnostic: the average oxidation state of the metals, and where the bare O sit |

[The reference surface and its sites](../science/sites.md) gives the rules behind each line.

:::{admonition} Check
:class: mn-check
12 proposed sites, 8 bridging O and 4 open Co; 32 fixed atoms; Sr read as a spectator. If a line is
wrong, fix the slab file, or correct the project in step 4.
:::

## 3. Create the project with a first scope

For a new material, start small: the `aem` scope, adsorbate evolution on each terminal site and open
metal, shows the sites and the cost before you commit to more.

```bash
$ mechanet init SrCoO3_001.vasp srco --scope aem
```

`init` prints the report of step 2 and then asks; `--scope aem` answers the scope in advance. For Co
it adds a question on the Hubbard U:

```text
  [ask] Use the 12 proposed reactive site(s)? [Y/n]
  [ask] Reaction
      1) cer: Chlorine evolution reaction
     *2) oer: Oxygen evolution reaction
        choice [2]:
  [note] this scope leaves out 11 of the 12 mechanism families of oer:
           surface_bridge: Vacancy refill / oxidation cycle on bridging O sites
           ...
         their intermediates and cycles are not built. scope.families in project.yaml adds a family; the scope `all` builds every one
  [ask] Partial-Hessian region: the 8 reactive ligand atoms and their H (every added atom is active too)? [Y/n]
  [ask] Use the Materials Project Hubbard U values for Co (U = 3.32 eV)? [Y/n]
  [note] no cluster profile yet: run `mechanet cluster import JOB_SCRIPT --name NAME` with a job script that runs VASP on your HPC system, then set `cluster:` in project.yaml
wrote srco/project.yaml (12 sites; families: aem; protocol: preset pbe-d3 (review inputs/INCAR_*); cluster: not set)
```

Press Enter at each question, then build the network:

```bash
$ cd srco
$ mechanet generate
```

```text
campaign: .../srco/campaign
  candidate nodes: 17
  computed nodes: 5
  symmetry equivalent nodes: 12
  unique initial structures: 8
  proposed edges: 24
  complete stoichiometric cycles: 8
  symmetry unique cycles: 2
  WARNING: No cluster profile in project.yaml: set `cluster:` and run `mechanet cluster use NAME .../srco/campaign` before submitting.
```

The `aem` family acts on the four open Co: \*OH, \*O, \*OO and \*OOH on each, and the bare slab. The
translations make three of the four Co images of the first, so five intermediates are computed: the
bare slab and the four adsorbates on one Co. The bridging O take part in the families of the wider
scopes:

| Scope | Families | Use it for |
|---|---|---|
| `aem` | `aem`: \*OH, \*O, \*OOH on terminal ligands and open metals | A first look at a new material |
| `aem+bifunctional` | adds `bifunctional`, proton transfer to a neighbouring acceptor | Oxides with a basic O next to the active metal |
| `core` | `aem`, `surface_bridge`, `pair_coupling`, `terminal_bridge_coupling`, `bifunctional`, `hydrated`, `walden` | A full study of the literature mechanisms |
| `all` | `core` plus `oo_oo` (O4 recombination) and the four lattice-oxygen routes (`lattice_vacancy`, `lattice_ring`, `lattice_pair`, `lattice_hop`) | Completeness |
| a list | `--scope aem,bifunctional`, or `scope.families` in project.yaml | Your own selection |

A wider scope is a new campaign, and `generate` copies no calculation into it: settle the scope with
`mechanet plan` before the production runs
([choosing the scope](../user-guide/scope.md#widening-the-scope-later)).

:::{admonition} Check
:class: mn-check
17 candidate nodes, 5 computed, and 8 starting structures. In `project.yaml`, `vasp.dft_u` reads
`{Co: {L: 2, U: 3.32, J: 0.0}}`, marked `[confirmed]`.
:::

## 4. Correct what was detected

Every decision lives in `project.yaml`. After an edit, build again into a new folder: a campaign is
never overwritten. Try it with a site: delete the line of `m0028` under `sites:`, and build into
`campaign_v2`:

```bash
$ mechanet generate --out campaign_v2
```

```text
campaign: campaign_v2
  candidate nodes: 13
  computed nodes: 13
  symmetry equivalent nodes: 0
  unique initial structures: 22
  proposed edges: 18
  complete stoichiometric cycles: 6
  symmetry unique cycles: 6
  a lattice translation of the slab (0, 0.5, 0 of its cell vectors) is not used: it does not take every reactive site onto a reactive site of the same kind in the same native state. Intermediates on the sites it relates are computed one by one
  a lattice translation of the slab (0.5, 0, 0 of its cell vectors) is not used: it does not take every reactive site onto a reactive site of the same kind in the same native state. Intermediates on the sites it relates are computed one by one
  a lattice translation of the slab (0.5, 0.5, 0 of its cell vectors) is not used: it does not take every reactive site onto a reactive site of the same kind in the same native state. Intermediates on the sites it relates are computed one by one
  WARNING: No cluster profile in project.yaml: set `cluster:` and run `mechanet cluster use NAME campaign_v2` before submitting.
```

With one Co fewer, no translation maps the sites onto themselves, and every intermediate is
computed: 13 calculations for 6 cycles, against 5 for 8. Add or drop sites in the sets that a
translation relates. Put the line of `m0028` back, and delete `campaign_v2`; `campaign/` is
untouched.

The other corrections you may need on your own slab:

| To | Edit in project.yaml |
|---|---|
| Drop a site | Delete its line under `sites:`, with the sites a translation relates to it |
| Add a site | A new line under `sites:`, with an atom ID from the site map (hover); kinds `terminal`, `bridge`, `mu3`, `framework`, `open_metal` |
| Point an open metal site elsewhere | `direction: [x, y, z]` in its line |
| Flip the active side | `slab.surface_sign: -1` |
| Read an element differently | `slab.roles`: element to `metal`, `ligand`, `spectator` or `nonmetal` |
| Choose the fixed atoms | `slab.fixed: {source: file}` or `{fixed_ids: [a0001, a0002]}` |
| Choose the vibrating atoms | `slab.frequency_atoms`, or `slab.frequency_mask: FILE` |

An atom ID such as `a0065` is the 65th atom of the slab file, and `m0025` is the open site on Co
`a0025`. A single-atom catalyst such as Fe in N-doped graphene needs no `open_metal` line of your
own: the inspector proposes the open site on the Fe, whose axial position is free.
[A site that init missed](../user-guide/recipes/missing-site.md) adds one step by step, and
[setting up a project](../user-guide/setting-up.md#correct-sites-roles-and-regions) gives the forms.

:::{admonition} Check
:class: mn-check
`campaign_v2` names the three translations it no longer uses, and all 13 intermediates are
computed. With the line of `m0028` back, `project.yaml` holds the 12 sites again.
:::

## 5. Choose the DFT inputs

`init` wrote `inputs/INCAR_loose` and `inputs/INCAR_final` from the `pbe-d3` preset (PBE, D3(BJ),
500 eV, spin-polarised, dipole correction) and a Γ-centred `KPOINTS` mesh at 0.25 Å⁻¹ spacing
(4×4×1 here). From them each structure gets its own INCAR for each stage. Write those of the bare
slab, `ref`, and read them before anything runs:

```bash
$ mechanet prepare --states ref
$ grep -E "LDAU|MAGMOM" campaign/states/ref/01_loose/INCAR
```

```text
prepared 1 state(s); nothing was submitted.
state_id  potcar_ready
--------  ------------
ref       False
NOTE: No cluster profile in config.json, so no job scripts were written; set one with `mechanet cluster use NAME` (submit writes the job scripts).
LDAUL = -1 2 -1
LDAUU = 0 3.32 0
LDAUJ = 0 0 0
LDAU = .TRUE.
LDAUTYPE = 2
MAGMOM = 0 0 0 0 0 0 0 0 0 0 0 0 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0
```

The LDAU arrays follow the elements of the structure, Sr, Co and O, from `vasp.dft_u`; MAGMOM has one
value per atom from `vasp.magmom_by_element`, 3 μB on each Co, the high-spin start that `init`
proposes. A structure with an adsorbate gets arrays of its own: \*OH on a Co adds a fourth LDAU
entry, for H, and two moments. `potcar_ready False` means no POTCAR yet: `mechanet prepare --potcars` assembles them on
the HPC system from your licensed library ([Tutorial 3](cluster.md)).

- **Your own protocol.** Give both INCAR files, and a KPOINTS if you like, to `init`:
  `mechanet init SrCoO3_001.vasp srco --incar-loose INCAR_loose --incar-final INCAR_final --kpoints KPOINTS`.
  MechaNet uses their tags as written, except those it sets for each stage, and writes the LDAU
  arrays for the elements of each structure. With your own templates, `init` leaves `vasp.dft_u`
  empty: the U then comes from your LDAU arrays, read in the order of the slab's elements. A MAGMOM
  list in your templates gives one moment per atom of the bare slab, which fits no structure with an
  adsorbate: `init` reads it into `vasp.magmom_by_element`, one moment per element (atom by atom in
  `vasp.magmom_by_id` for an element with an up/down pattern), and the atoms adsorbates add start at
  0 μB. Without MAGMOM in the templates, VASP's default start applies to every structure.
- **Hubbard U.** `init` proposes the Materials Project values for oxides and fluorides. Set or
  remove them in `vasp.dft_u`, or decide at `init`: `--dft-u Co=3.32`, or `--dft-u none` for no U.
- **Starting moments.** `vasp.magmom_by_element`, one value per element; `vasp.magmom_by_id` sets
  single atoms.
- **PAW datasets.** `vasp.potcar_variants`, here `{Sr: Sr_sv, Co: Co, O: O, H: H}`, or
  `--potcar-variants Co=Co_pv` at `init`. The library itself is set per HPC system
  ([Tutorial 3](cluster.md)), or per project with `--potcar-dir`.
- **Parallelisation and tags for one stage.** `vasp.common_overrides: {NCORE: 16, KPAR: 2}` for
  every stage, `vasp.stage_overrides` for one. `init` already wrote
  `stage_overrides: {01_loose: {PREC: Accurate}}`; keep it when you add a tag:
  `{01_loose: {PREC: Accurate, NSW: 80}}`.

MechaNet sets ISTART, ICHARG, LWAVE, LCHARG and LMAXMIX itself for each stage. A change to
`project.yaml` or `inputs/` reaches the next campaign only: `generate` copied them, and `prepare`
fixed the inputs of `ref` ([DFT inputs](../user-guide/dft-inputs.md)).

:::{admonition} Check
:class: mn-check
`LDAUU = 0 3.32 0`, U on Co only, and 72 values in MAGMOM, 3 on each of the 16 Co.
:::

## What you did

- Built a perovskite slab with ASE, its lower half fixed.
- Read what MechaNet sees in it with `mechanet inspect`.
- Created a project with the `aem` scope and the Materials Project U for Co.
- Saw why sites are added or dropped in sets, and built into a new folder.
- Read the U and the starting moments of one structure with `mechanet prepare --states ref`.

Next: [Tutorial 3: Running on your HPC system](cluster.md)
