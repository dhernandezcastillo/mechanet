# How plugins work

:::{admonition} In one paragraph
:class: mn-summary
Everything chemistry-specific in MechaNet is a plugin, including the built-in oxygen and chlorine
evolution. A plugin is Python code with a function `register(registry)` that hands MechaNet its
pieces: reservoir species, reactions, adsorbates, mechanism families, commands and calculators for
pre-screening. It comes as an installed package, which names its pieces as entry points and is then
available to every project, or as a local file listed under `plugins:` in project.yaml, which
MechaNet copies into the project and into every campaign built from it. Each piece is checked as it
is added, `mechanet plugins` lists what is loaded, and from then on MechaNet uses the plugin's
chemistry as it uses its own.
:::

```{raw} html
:file: ../_generated/plugin_flow.html
```

{.mn-figcap}
How a plugin reaches MechaNet. Each box opens the section or page that explains it.

## What a plugin adds

| Piece | Registry call | Entry-point group |
|---|---|---|
| [Reservoir species](species.md) (H2, N2, NH3, ...): a `Species` | `registry.add_species(species)` | (inside a `register` function) |
| [Reaction](reactions.md): a subclass of `Reaction` | `registry.add_reaction(cls)` | `mechanet.reactions` (the class) |
| [Adsorbate](adsorbates.md): an `Adsorbate` | `registry.add_adsorbate(ads)` | `mechanet.adsorbates` (`register`) |
| [Mechanism family](families.md): a `Family` | `registry.add_family(family)` | `mechanet.families` (`register`) |
| [Command](commands-calculators.md#commands): `register_command(subparsers, registry)` | `registry.add_command(name, fn)` | `mechanet.commands` |
| [Calculator](commands-calculators.md#calculators) for `prescreen`: a factory returning an ASE calculator | `registry.add_calculator(name, factory, description, relax_settings=...)` | `mechanet.calculators` (the factory) |
| Literature records: a dict, key → record | `registry.add_sources(records)` | (inside a `register` function) |

The classes come from `mechanet.reactions` (`Species`, `Reaction`, `FreeMolecule`),
`mechanet.adsorbates` (`Adsorbate`) and `mechanet.plugins` (`Family`). The
[Python API](../reference/python-api.md) gives every class and method from MechaNet's code,
and the [plugin catalog](../reference/plugin-catalog.md) lists what a plain installation
registers. Three complete plugins come with the sources, each run end to end by the tests:
[hydrogen evolution](example-her.md), [CO₂ to CO](example-co2rr.md) and
[nitrogen to ammonia](example-nrr.md).

## A local file

A local file is a Python file that defines `register(registry)`, listed in project.yaml:

```yaml
plugins: [./my_chemistry.py]
```

* `mechanet init SLAB --plugin FILE` loads the file before the questions, so `--reaction` may name a
  reaction it adds, and copies it into the project's `plugins/` folder: project.yaml then lists the
  copy (`plugins: [plugins/my_chemistry.py]`), and that copy is the one to edit. `--plugin` can be
  given more than once; two files of the same name are refused.
* `mechanet generate` copies the plugin files into the campaign (`inputs/plugins/`, listed relative
  to the campaign in `config.json`), so every later command (show-cycle, collect, thermo, pathways,
  pourbaix, ...) loads them again, also from a campaign copied to an HPC system.
* A file is executed once per process for each content: loading it again, or a copy of it, reuses
  the module, so the objects it defines are the same in every registry.

Because the file is copied, a plugin should not read data files next to itself through `__file__`
(the copies have no such neighbours): put the data in the file, or package the plugin and load it
through an entry point.

A local file can add every piece of the table except a command: the command line is built when
`mechanet` starts, before any project is read, so a new command needs an installed package
(`mechanet plugins` lists a file's command apart, as not on the command line). A
calculator in a file that the campaign does not list is loaded with
`mechanet prescreen --plugin FILE` ([Commands and calculators](commands-calculators.md#calculators)).

## An installed package

A package offers its pieces through entry points, declared for example in its `pyproject.toml`:

```toml
[project.entry-points."mechanet.families"]
her = "mechanet_her:register"
```

After `pip install`, the plugin is available to every project. The five groups:

| Group | Points at |
|---|---|
| `mechanet.reactions` | a subclass of `mechanet.reactions.Reaction` |
| `mechanet.adsorbates` | `register(registry)` |
| `mechanet.families` | `register(registry)` |
| `mechanet.commands` | `register_command(subparsers, registry)`; the entry-point name is the command's name |
| `mechanet.calculators` | a factory; the entry-point name is the calculator's name, the first line of its docstring the description, and a `relax_settings` attribute the settings it recommends |

A `register` function is called with the registry whatever its group, so one function can add a
package's species, reactions, adsorbates and families together; the example plugins say to package
them that way, with an entry point in `mechanet.families` that points at `register`. MechaNet's own
`pyproject.toml` declares the built-in chemistry in the same groups.

MechaNet loads its built-in chemistry first, then the installed packages group by group, in the
order of the table, then a project's files in the order `plugins:` lists them. A reaction offered
through `mechanet.reactions` is therefore checked before any `register` function has run. If its net
reaction uses a species of its own (H2, CO, N2, ...) that its package adds in `register`, the check
fails at first and is made again once every installed package has added its pieces; the reaction
is refused only when it fails then too. Adding the reaction in `register`, after its species, as the
examples do, keeps the package in one place.

## The registry

The registry is the list of everything MechaNet has loaded: reactions, adsorbates, mechanism
families, commands, calculators and literature records, from the built-in chemistry, installed
packages and the project's plugin files. A plugin's `register(registry)` calls its `add_*` methods,
and each checks what it is given and says what to change:

* `add_species`: a species registered before with other data is refused, and a charged species needs
  its own rule for the chemical potential. A species is known to every reaction from then on, so it
  must be added before the reaction that uses it ([Species](species.md));
* `add_reaction`: the declaration is checked (registered species, element balance of `net`, at least
  one electron, a valid turnover marker, the Walden steps, the formation species and the
  free-molecule tests), and two different classes with one name are refused
  ([Reactions](reactions.md));
* `add_adsorbate`: the adsorbate has checked its own data when it was made (geometry, composition,
  template atoms); one with the name of another and different data is refused, and so is one with
  the signature of another, since relaxed structures could not be told apart
  ([Adsorbates](adsorbates.md));
* `add_family`: a name registered twice is refused, and so is a scope block that is reserved or that
  another family owns ([Mechanism families](families.md));
* `add_calculator`: the factory must be callable, and its recommended settings are checked
  ([Calculators](commands-calculators.md#calculators));
* `add_command` and `add_sources` take what they are given; a command whose `register_command` fails
  is reported when the command line is built, and the other commands keep working.

A family reads the registry as `ctx.registry` while it builds.

## What `mechanet plugins` lists

`mechanet plugins` lists what is loaded: the reactions (name, potential scale, net reaction, title),
the reservoir species (name, charge, phase, origin), the mechanism families (name, reaction, whether
built by default, origin, description), the adsorbates (name, geometry, description), the
calculators (name, origin, the settings each recommends, description), the literature records the
plugins add (key, authors and year) next to the number of MechaNet's own, and the plugin commands.
The origin is `builtin`, the package and entry point (`mechanet-her:her`) or the plugin file's path.
Run inside a project (it looks for project.yaml in the current folder and the folders above it), it
also loads the project's plugin files, one at a time, so that it can list what loads and report
every file that does not; a command that such a file adds is listed apart, since only an installed
package adds a command. The [plugin catalog](../reference/plugin-catalog.md) shows the built-in
pieces, and [Literature](../science/literature.md) MechaNet's own records. The command reference has
[`mechanet plugins`](../reference/commands/plugins.md).

## When a plugin fails

A broken third-party plugin never breaks the core. An installed plugin that cannot be imported, or
whose declaration is refused, is left out and recorded: `mechanet plugins` reports it as
`PLUGIN ERROR: ...`, and every other command works without it. A plugin command whose
`register_command` fails is left out of the command line, and the other commands keep working.

A local file is the project's own chemistry, so `init` and `generate` stop at it with
`ERROR: Plugin file ... failed to load: ...` or with what its declaration got wrong; an error inside
`register` that is not a `ValueError` is reported as `register() failed:` with the file's path.
`mechanet plugins` loads such files one at a time and reports each one that fails next to everything
that loads. A command that works on an existing campaign (submit, status, collect, ...) and cannot
load the campaign's plugin files warns and goes on without them; those that need the plugin's
reaction or species then fail.
