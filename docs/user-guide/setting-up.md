# Setting up a project

:::{admonition} In one paragraph
:class: mn-summary
A study starts from one slab file. `mechanet inspect` reports what MechaNet reads in it: the vacuum,
the active side, the fixed atoms, the reactive sites and the symmetry. `mechanet init` does the
same, asks a few questions and writes the project folder: `project.yaml`, the DFT inputs and a site
map. Check the site map and the values marked `[auto]`, and correct them in `project.yaml` before
you build the network. Nothing is computed yet.
:::

## The slab file

Any file that ASE reads will do; MechaNet expects vacuum along one lattice vector and the atoms of
the inactive side fixed by selective dynamics.
[Tutorial 2](../tutorials/own-slab.md#1-build-the-slab) builds such a slab; this page uses the
RuO2(110) slab of `mechanet examples RuO2_110`.

## Inspect before you commit

`mechanet inspect` writes nothing unless you ask for the full report (`--out FILE`) or the site map
(`--site-map FILE`):

```bash
mechanet inspect RuO2_110.vasp --site-map ruo2_map.html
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
  site map: ruo2_map.html
```

The proposed sites are O, OH or water on one metal (`terminal`) or two (`bridge`), and metals that
miss a ligand (`open_metal`); an O on three or more metals is reactive only if you add it. Sites
that a lattice translation maps onto each other form one class, and their intermediates are computed
once. The pairs serve the two-site mechanisms ([choosing the scope](scope.md)), the frequency region
is the partial Hessian, and the formal count is a diagnostic.
[The reference surface and its sites](../science/sites.md) gives the rules.

## Create the project

```bash
mechanet init RuO2_110.vasp ruo2
```

`init` prints the same report, then asks what the structure cannot answer. Enter accepts the
proposal, the capital letter or the choice marked `*`:

```text
  [ask] Use the 4 proposed reactive site(s)? [Y/n]
  [ask] Reaction
      1) cer: Chlorine evolution reaction
     *2) oer: Oxygen evolution reaction
        choice [2]:
  [ask] Mechanism scope
      1) aem: adsorbate evolution (*OH, *O, *OOH) on each terminal site and open metal [aem]
      2) aem+bifunctional: AEM plus proton transfer to a neighbouring acceptor site [aem, bifunctional]
     *3) core: every core family of the reaction (the curated literature set) [...]
      4) all: every registered family of the reaction, including the expensive ones [...]
        choice [3]:
  [ask] Partial-Hessian region: the 2 reactive ligand atoms and their H (every added atom is active too)? [Y/n]
```

Other questions come only where they apply: the active side of a file without fixed atoms, the
layers to fix, unbound molecules, adsorbates the slab carries
([a slab that already carries adsorbates](recipes/carried-adsorbates.md)), the Materials Project
Hubbard U ([DFT inputs](dft-inputs.md#hubbard-u)), and a cluster profile. `--yes` accepts every
proposal, as `init` also does when its input is not a terminal; options such as `--scope` or
`--dft-u` decide in advance. `--force` writes `project.yaml` and `slab/` again and keeps the
existing files in `inputs/`.

| Written by `init` | Content |
|---|---|
| `project.yaml` | Every decision of the study |
| `slab/RuO2_110.vasp`, `slab/inspection.json` | The project's copy of the slab, and the full report |
| `slab/site_map.html`, `slab/site_map.svg` | The site map |
| `inputs/INCAR_loose`, `INCAR_final`, `KPOINTS` | The [DFT inputs](dft-inputs.md) |
| `inputs/references.yaml` | The template for the molecular references |

## Read the site map

Open `ruo2/slab/site_map.html` in a browser; it needs no server.

![The site map of RuO2(110): two bridging O and two open Ru sites](../images/site-map-ruo2.png)

The top view looks down onto the active side. Rings mark the sites: blue terminal, orange bridge,
purple μ3 or framework, green open metal. Faded atoms are periodic images, the dashed outline is the
cell, and hovering an atom shows its ID. In the side view, pale atoms with a dashed outline are
fixed. The map shows what `init` wrote; it is not redrawn when you edit `project.yaml`.

## Check the marks

`[auto]` marks what `init` detected or proposed without asking (with `--yes`, every proposal),
`[confirmed]` or `[overridden]` an answer you gave, `[file]` the fixed atoms of the slab file. Every
value is used as written, and a misspelled key is refused with the closest known one.

## Correct sites, roles and regions

A site ID is an atom ID (`a0016`, the 16th atom of the slab file) or, for an open metal site, `m`
and the number of its metal (`m0038`).

| To | Edit in project.yaml |
|---|---|
| Drop a site | Delete its line under `sites:` |
| Add a site | `- {id: a0001, kind: mu3, native: O}`; kinds: `terminal`, `bridge`, `mu3`, `framework`, `open_metal` |
| Point an open metal site elsewhere | `direction: [x, y, z]` in its entry |
| Flip the active side | `slab.surface_sign: -1` |
| Read an element differently | `slab.roles`: element to `metal`, `ligand`, `spectator` or `nonmetal` |
| Choose the fixed atoms | `slab.fixed: {source: file}` or `{fixed_ids: [a0001, a0002]}` |
| Choose the vibrating atoms | `slab.frequency_atoms`, or `slab.frequency_mask: FILE` |

Add or drop together the sites that a lattice translation maps onto each other. On RuO2(110) the
lattice O `a0001` and `a0020` are such a pair; with `a0001` alone, `generate` computes every
intermediate on its own and says why:

```text
  a lattice translation of the slab (0.5, 0, 0 of its cell vectors) is not used: it does not take every reactive site onto a reactive site of the same kind in the same native state. Intermediates on the sites it relates are computed one by one
```

An added site vibrates only if its atom and its H are in `slab.frequency_atoms`; without that key
the region follows the sites. A change of `surface_sign` or `roles` proposes no new sites:
`mechanet inspect SLAB --surface-sign -1` lists those of the other face.

Then [build the network](building.md). A campaign keeps its own copy of these settings, so a later
edit needs a new build.

Related: [Tutorial 2](../tutorials/own-slab.md) · [the reference surface and its sites](../science/sites.md) · [project.yaml](../reference/project-yaml.md#slab) · [`mechanet init`](../reference/commands/init.md)
