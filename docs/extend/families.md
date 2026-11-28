# Mechanism families

:::{admonition} In one paragraph
:class: mn-summary
A mechanism family is a Python function that writes intermediates, steps and cycles for the sites
of a slab. `mechanet generate` calls it with the build context of the campaign: the sites and what
they hold to begin with, and the methods that write an intermediate as what each site holds, a
step between two intermediates and a cycle of steps. The reaction completes and checks every step,
a cycle must be exactly one turnover, and an occupation written twice, by any family, is one
intermediate. A `Family` record names the function, its reaction, its literature and whether it is
built by default.
:::

## The build context

`build(ctx)` receives the build context:

| Method | Does |
|---|---|
| `ctx.sites`, `ctx.native` | site records (kind, native state, metal neighbours, position) and native occupancies |
| `ctx.node(occupancy, family, site, coupling=None)` | an intermediate (deduplicated; translation images become `computed_by` twins) |
| `ctx.step(start, end, family, note, given=None, reaction=None)` | a balanced step; the reaction completes the vector |
| `ctx.cycle(label, edge_ids, family, evidence, reaction=None)` | a cycle; refused unless it is one turnover |
| `ctx.oer_cycle(label, links, family, evidence)` | an OER cycle from `(from, to, water, oxygen, note)` links, the form the built-in OER families use |
| `ctx.site_class(site)`, `ctx.nearby_pairs()`, `ctx.shared_metals(a, b)` | site classes and pairs within `scope.pair_max_distance_A` |
| `ctx.scope`, `ctx.reaction`, `ctx.registry` | the project scope (family settings live there), the campaign reaction, the registry |
| `ctx.write_motif(id, structure, meta)` | a separate search seed (e.g. a transition-state guess), never a normal minimum |

An intermediate is written as what each site holds, by the names of registered adsorbates
(`{site: "H"}`); a site the map does not name keeps its native state (in a campaign built on a
surface, the state it has there). `ctx.step` takes the
coefficients a family gives (`given={"H2": 1}`) and lets the reaction's `balance_species` take up
the rest ([Reactions](reactions.md)); a step whose atoms do not add up stops `generate` with
`ERROR: ...: step does not balance` and the atoms left over. `ctx.cycle` joins consecutive steps;
steps that do not join end to start, or a cycle that is not exactly one turnover of its reaction,
stop `generate` as well, and a cycle with the same steps as one written before is not added again.
The text given as `evidence` is what `mechanet show-cycle` prints under the cycle's title. Every
method is in the [Python API](../reference/python-api.md#writing-steps-and-cycles).

The [hydrogen evolution example](example-her.md) writes a complete family in a dozen lines, and
[tutorial 8](../tutorials/plugin.md#5-write-the-mechanism-family) explains it line by line;
[tutorial 5](../tutorials/other-reactions.md#5-write-a-mechanism-family) writes an OER family of your
own.

## The family record

`Family(name, build, reaction, description, sources, core=False, order=100, scope_key=None,
scope_fields=())`: `reaction` names the reaction whose cycles the family writes (None for node-only
families such as `coverage`), `sources` are literature keys (add records with
`registry.add_sources`), `core` puts the family in the default scope of its reaction, and `order`
fixes the build order so node and state IDs are reproducible. A family configured from project.yaml
names its block with `scope_key` (it reads `ctx.scope[scope_key]`; the built-in `coverage` and
`enumerated` families use `scope.coverage` and `scope.enumerate`) and lists the keys the block
accepts in `scope_fields`; project validation then accepts the block and refuses typos in it, as for
every other section.

`registry.add_family` refuses a name registered twice, a block name that MechaNet keeps for itself
(`families`, `pair_max_distance_A`) or that another family owns, and `scope_fields` without a
`scope_key`. A project lists the families to build under `scope.families`; without the list, the
core families of its reaction are built ([Choosing the scope](../user-guide/scope.md)).

The literature keys are MechaNet's own, listed in [Literature](../science/literature.md), or the keys
of records a plugin adds with `registry.add_sources`, in the same form (`authors`, `year`, `title`,
`journal`, `doi`, `url`, `material`, `supported_use`: what the source supports, so that a family is
never cited for more than it shows). `mechanet show-cycle` and the status page name every source by
authors and year ("Sources: Peterson et al. 2010" for the CO₂ example), MechaNet's own and those a
plugin adds; a key without a record that gives `authors` and `year` is shown as it is.
`mechanet plugins` lists the records the plugins add.

## The families MechaNet has

[Science › Mechanism families](../science/families/index.md) gives every built-in family a page:
the steps it writes, on which sites, and its sources. The [plugin catalog](../reference/plugin-catalog.md)
lists them all with their reaction and whether they are built by default.
