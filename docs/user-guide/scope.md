# Choosing the scope

:::{admonition} In one paragraph
:class: mn-summary
The scope is the list of mechanism families MechaNet builds, and it sets how many intermediates,
starting structures and calculations a study costs. By default it holds the seven core families of
oxygen evolution; O4 recombination and the four lattice-oxygen routes are built only when you ask
for them. Families of two sites pair sites within 3.3 Å of each other. `mechanet generate` and
`mechanet plan` show what a scope costs before any DFT is run.
:::

## Default families and families on request

`scope.families` in `project.yaml` lists the families to build. `mechanet init` writes it from your
answer to its question, or from `--scope`:

```bash
mechanet init RuO2_110.vasp ruo2 --scope all
```

| Scope | Families |
|---|---|
| `aem` | `aem` |
| `aem+bifunctional` | `aem`, `bifunctional` |
| `core` (the default) | `aem`, `surface_bridge`, `pair_coupling`, `terminal_bridge_coupling`, `bifunctional`, `hydrated`, `walden` |
| `all` | the core families and `oo_oo`, `lattice_vacancy`, `lattice_ring`, `lattice_pair`, `lattice_hop` |
| a list | `--scope aem,walden`, or any list in `scope.families` |

For chlorine evolution, `core` holds `cer_volmer_heyrovsky` and `cer_ocl`, and `all` adds
`cer_volmer_tafel`. `mechanet plugins` lists every family with its reaction and whether it is a core
family, and `init` names the families a scope leaves out. What each family writes, and from which
papers, is on its page under [mechanism families](../science/families/index.md).

Two families belong to no reaction. `coverage` builds the terminations of a surface Pourbaix diagram
from `scope.coverage`, as a campaign of their own (`mechanet generate --coverage`,
[surface first](surface-first.md)); `enumerated` builds every occupancy of one to three sites named
in `scope.enumerate`, with every step and balanced cycle between them. `generate` warns when such a
block configures a family that the campaign does not build.

## Which sites and pairs take part

Every entry of `sites:` takes part in each family that applies to its kind: `aem` acts on terminal
and open metal sites, `surface_bridge` on bridging O. A family of two sites uses every pair within
`scope.pair_max_distance_A` (3.3 Å). The distance is measured between the site atoms, or for an open
metal site from a point 1.75 Å out from the metal along the site's direction, across the cell
boundary where that is shorter. It is a declared search boundary, not proof that sites farther apart
cannot react. `inspect` and `init` give the number of pairs, and count those up to 0.5 Å beyond the
limit, naming the nearest; `slab/inspection.json` lists each pair with its distance (`site_pairs`).

On RuO2(110) the two bridging O are 3.105 Å apart, as are the two open Ru sites, and each bridging O
lies 3.221 Å from an open Ru site. With

```yaml
scope:
  families: [aem, surface_bridge, pair_coupling, terminal_bridge_coupling, bifunctional, hydrated,
             walden]
  pair_max_distance_A: 3.15
```

the pairs of a bridging O and an open Ru drop out: `terminal_bridge_coupling` builds nothing, and
`bifunctional`, `hydrated` and `walden` lose the cycles on such pairs. Keep the distance under
`scope`; `generate`, `pathways` and the method card read its older place,
`geometry.pair_max_distance_A`, only when the scope does not set it. To keep a site out of every family, delete it from `sites:`
([setting up a project](setting-up.md)).

## See the cost before any DFT

```bash
mechanet generate
mechanet plan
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

Each starting structure is one job through the loose and the final relaxation. For the frequencies,
`plan` assumes that up to `thermo_selection.max_variants_per_node` (2) structures of each computed
intermediate continue, and counts two single points per degree of freedom of their frequency region.
After the [pilot](cluster.md) it adds node-hours from the measured run times.

To compare scopes, build each into a folder of its own; `--families` replaces `scope.families` for
that campaign only, and `project.yaml` stays as it is:

```bash
mechanet generate --families aem,bifunctional --out campaign_aembif
mechanet plan campaign_aembif
```

For the RuO2(110) example, as `plan` counts it (the last column is its estimate of the
displacement single points of the frequencies):

```{include} ../_generated/scope_table.md
```

## Widening the scope later

A campaign is never extended: a wider scope is a new campaign, and plain `mechanet generate` copies
no calculation from another campaign. Settle the scope with `plan` before the production runs. To
make a wide scope cheaper without dropping a mechanism, [pre-screening](prescreening.md) relaxes
every start with an ML potential first and suggests the starts worth DFT.

Related: [mechanism families](../science/families/index.md) · [the network](../science/network.md) · [project.yaml](../reference/project-yaml.md#scope) · [`mechanet plan`](../reference/commands/plan.md)
