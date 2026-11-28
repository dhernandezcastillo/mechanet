# Building the network

:::{admonition} In one paragraph
:class: mn-summary
`mechanet generate` turns `project.yaml` into a campaign folder: the network of intermediates, steps
and catalytic cycles, and the starting structures of the intermediates, ready for VASP. It runs no
DFT and submits nothing. `plan`, `cycles`, `show-cycle`, `list` and `validate` then show what was
built and what it will cost. A campaign is never overwritten, so after a change to the project you
build again into a new folder.
:::

## Generate

Run it in the project folder, or name the project (`mechanet generate ruo2`):

```bash
cd ruo2
mechanet generate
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

The candidate nodes are the {{ n_intermediates }} intermediates: the computed ones are calculations,
and the symmetry-equivalent ones are lattice-translation images of these that take their energies.
The {{ n_starts }} initial structures are the starting structures, the {{ n_steps }} edges are the
steps, and each of the {{ n_cycles }} cycles adds up to one turnover, {{ n_unique }} of them unique
by symmetry. [The network](../science/network.md) defines these terms, and
[starting structures](../science/starting-structures.md) explains the lines about the starts.

| In `campaign/` | Content |
|---|---|
| `network.json` | The intermediates, steps and cycles |
| `states/<ID>/POSCAR`, `state.json` | One folder per starting structure: `ref` for the slab, else the ID of its intermediate with `__v1`, `__v2`, ... |
| `config.json`, `inputs/` | The settings of `project.yaml` with every default filled in, and copies of the slab and the DFT inputs |
| `build_report.json` | The counts, and what the build decided about starts and symmetry |
| `rejected_placements.json` | Placements refused, with the reason |
| `sites.csv`, `states.csv` | The sites and the starting structures as tables |
| `project.snapshot.yaml` | The project file as it was built |

From here on, every command reads the campaign, not `project.yaml`.

## Lines to read

- `a lattice translation of the slab (...) is not used: ...` gives the reason, such as a site
  without its partner or starting moments that differ. The intermediates on the sites it relates are
  then computed one by one, which can double the campaign.
- `intermediates without a clash-free start: N (see rejected_placements.json)`: these intermediates
  get no structure and are not computed.
- `note: ... is not set`: the project file predates a setting and builds as before; `mechanet init`
  writes these settings into new projects.
- `WARNING: No cluster profile in project.yaml ...` is expected until you set up a
  [cluster profile](cluster.md).
- `WARNING: vasp.restart = carry will hand the magnetic moments of 01_loose on to 02_final, but not its charge density ...`
  says which `stage_overrides` line, or change of the templates, hands the density on
  ([DFT inputs](dft-inputs.md)).
- `WARNING: spglib is not installed ...`: starts that are rotations or mirror images of each other
  were not merged.

## Options

`--out DIR` builds into another folder, and `--families a,b` builds these families instead of
`scope.families`, for this campaign only. `--coverage` builds the terminations of a surface Pourbaix
diagram in `<project>/coverage`, and with it `--count` only counts them:

```bash
mechanet generate --coverage --count
```

```text
coverage: 48 surfaces on 4 sites, 27 distinct after symmetry (bridge: O, OH, empty; open_metal: H2O, O, OH, empty; up to 2 sites changed at once)
  nothing built (--count)
```

`--on SURFACE` builds the mechanism on a surface: a name of the `surfaces` block of `project.yaml`,
or an intermediate of the coverage campaign, or of another one named with `--from CAMPAIGN`
([surface first](surface-first.md)).

## Look at what was built

`mechanet plan` counts intermediates, cycles per family, starting structures and calculations, adds
node-hours once the pilot has run, and writes the method card `method_card.json`
([choosing the scope](scope.md#see-the-cost-before-any-dft)).

`mechanet cycles` lists the cycles; `--unique` keeps one of each symmetry set, `--family NAME` one
family, and `--limit N` (40; 0 for all) the length:

```bash
mechanet cycles --family aem
```

```text
id                  family  reaction  steps  symmetry_representative  all_starts_built
------------------  ------  --------  -----  -----------------------  ----------------
aem_m0038_AEM       aem     oer       4      True                     True
aem_m0038_bound_OO  aem     oer       5      True                     True
aem_m0046_AEM       aem     oer       4      False                    True
aem_m0046_bound_OO  aem     oer       5      False                    True
```

`all_starts_built` says whether every intermediate of the cycle has a starting structure.
`mechanet show-cycle ID` writes one cycle as reaction equations, with the IDs of the two
intermediates and a note under each step:

```bash
mechanet show-cycle surface_bridge_a0016_AEM
```

```text
surface_bridge_a0016_AEM: Adsorbate evolution on a bridging O (its vacancy is refilled from water)  [surface_bridge; oer]
  Proposed on this surface. Sources: Dionigi et al. 2020
  sites: 16 = a0016: O bridging Ru a0039 and Ru a0045 (native O)
  1. μ-□₁₆ + H₂O → μ-OH₁₆ + H⁺ + e⁻    electrochemical
       n_0016empty_31a3f6 -> n_0016OH_d3905d   [Refill the vacant site from water (or adsorb OH on a bare metal).]
  2. μ-OH₁₆ → μ-O₁₆ + H⁺ + e⁻          electrochemical
       n_0016OH_d3905d -> ref   [Paired proton/electron removal.]
  3. μ-O₁₆ + H₂O → μ-OOH₁₆ + H⁺ + e⁻   electrochemical
       ref -> n_0016OOH_6ccd66   [Water attack / hydroperoxo formation hypothesis.]
  4. μ-OOH₁₆ → μ-□₁₆ + O₂ + H⁺ + e⁻    electrochemical
       n_0016OOH_6ccd66 -> n_0016empty_31a3f6   [O2 release with one PCET; path unverified.]
  symmetry-equivalent: surface_bridge_a0019_AEM
```

`μ-□₁₆` is the bridge site 16 with its O removed
([reading the labels](following.md#reading-the-labels)). After `mechanet thermo` the command adds
the local magnetic moments along the cycle, and it also shows the cycles that `mechanet pathways`
finds.

`mechanet list` lists the starting structures with their atoms and frequency work (`--family`, and
`--limit`, 25 by default):

```bash
mechanet list --family aem --limit 5
```

```text
id                    family  site   atoms  frequency_dof  displacements
--------------------  ------  -----  -----  -------------  -------------
n_m0038O_d0b786__v1   aem     m0038  49     9              18
n_m0038OH_9b2a79__v1  aem     m0038  50     12             24
n_m0038OO_f306e8__v1  aem     m0038  50     12             24
n_m0038OO_f306e8__v2  aem     m0038  50     12             24
n_m0038OO_f306e8__v3  aem     m0038  50     12             24
... 6 more (--limit 0 lists all)
```

`mechanet validate` checks the bookkeeping: each structure against its intermediate and the slab,
and every step and cycle for balance. It writes `validation.json` and exits with an error code when
something is wrong:

```bash
mechanet validate
```

```text
valid: 80 states, 65 nodes, 154 edges, 106 cycles; 0 error(s), 0 warning(s)
```

## When to rebuild

Build again after any change to `project.yaml` or to the files in `inputs/`: sites, scope, geometry
or DFT settings. `generate` refuses a folder that is not empty:

```text
ERROR: Output directory is not empty: .../ruo2/campaign; a campaign is never overwritten: choose another folder (`mechanet generate --out DIR`) or move the old one away
```

Delete or move `campaign/` if nothing has run in it, or keep it and build into a new folder. The
commands find `campaign/` by themselves and take any other campaign as an argument
(`mechanet plan campaign_v2`). A build that stops partway (a mistake in a plugin family, Ctrl+C)
removes what it wrote, so it leaves no folder in the way.

Related: [Tutorial 1](../tutorials/first-network.md) · [the network](../science/network.md) · [starting structures](../science/starting-structures.md) · [`mechanet generate`](../reference/commands/generate.md)
