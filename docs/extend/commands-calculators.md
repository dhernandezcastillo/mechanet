# Commands and calculators

:::{admonition} In one paragraph
:class: mn-summary
Two pieces of a plugin are not chemistry. A command adds a subcommand to `mechanet`, with its own
options, and gets the common `--json` and `--traceback` options, the readable or JSON output and
the error messages of every other command; it comes from an installed package. A calculator is an
engine that `mechanet prescreen` relaxes the starting structures with, usually a machine-learned
potential: a plugin registers a factory that returns an ASE calculator, and may recommend the
optimizer, force criterion and number of steps it is meant to relax with.
:::

## Commands

A command plugin adds a subcommand to `mechanet`:

```python
def register_command(subparsers, registry):
    p = subparsers.add_parser("bader", help="Bader charges of every relaxed state")
    p.add_argument("campaign", nargs="?")
    p.set_defaults(handler=run)

def run(args, registry):
    ...
    # printed readably, or as JSON with --json
    return {"states": 42, "file": "analysis/bader.csv"}
```

A package offers it through the `mechanet.commands` entry-point group, under the command's name:

```toml
[project.entry-points."mechanet.commands"]
bader = "my_package.bader:register_command"
```

`mechanet pathways`, `mechanet pourbaix`, `mechanet prescreen` and `mechanet models` are registered
this way. Every subcommand gets `--json` and `--traceback` automatically (a plugin that defines them
itself keeps its own). The handler returns a result (printed readably, or as JSON), or
`(result, text)`, or `(result, text, exit_code)`. A `ValueError` is printed as `ERROR: ...` with exit
code 2, and so are `KeyError`, `FileNotFoundError`, `FileExistsError`, `RuntimeError`, `OSError` and
`ImportError`; `--traceback` shows the Python traceback instead. When the command has a `campaign`
argument, the registry its handler receives also holds the plugin files of that campaign.

The command line is built when `mechanet` starts, before any project is read: a command comes from
an installed package, not from a project's plugin file (`mechanet plugins` lists a command that such
a file adds apart, as not on the command line). A command whose `register_command` fails is
left out, and the other commands keep working ([How plugins work](how-plugins-work.md#when-a-plugin-fails)).
`mechanet --help` lists the commands of installed packages after MechaNet's own.

## Calculators

A calculator relaxes structures inside Python for
[`mechanet prescreen`](../user-guide/prescreening.md), usually through a machine-learned potential. A
plugin registers a factory, which is called with the `--option key=value` pairs (the values read as
YAML) and returns an ASE calculator, and may recommend the settings it is meant to relax with (any of
`optimizer`, `fmax_eVA`, `steps`; `prescreen` uses them unless the user gives `--optimizer`, `--fmax`
or `--steps`):

```python
def make_mattersim(load_path="MatterSim-v1.0.0-5M.pth", device="cpu"):
    from mattersim.forcefield import MatterSimCalculator

    return MatterSimCalculator(load_path=load_path, device=device)


def register(registry):
    registry.add_calculator(
        "mattersim",
        make_mattersim,
        "MatterSim v1 (bulk materials; its authors advise caution beyond them)",
        relax_settings={"optimizer": "FIRE", "fmax_eVA": 0.03, "steps": 1500},
    )
```

(Check the potential's own documentation for its loader: interfaces change between releases.)
`registry.add_calculator` checks the recommendation: the optimizer is one of BFGS, LBFGS and FIRE,
`fmax_eVA` a positive number, `steps` a whole number. A package offers the calculator through an entry
point (the entry-point name is the calculator's name, and the first line of the factory's docstring
its description); a `relax_settings` attribute of the factory carries the recommendation there:

```toml
[project.entry-points."mechanet.calculators"]
mattersim = "my_package.calculators:make_mattersim"
```

`emt`, `mace-mp`, `mace-mh1`, `uma` and `sevennet` are registered this way. A factory can also set
`mechanet_model` (a dict: model file, SHA-256, versions) on the calculator it returns: `describe()`
then stores it with every result, and a change of it relaxes the starts again. Import the
potential's package inside the factory, so that MechaNet loads without it. The factory may also
return an object of its own with `describe()` (a dict: what was used, stored with every result) and
`relax(structure, fmax, steps)` returning a `mechanet.calculators.Relaxation`, for an engine that is
not an ASE calculator; it must keep fixed the coordinates that the structure's `mobile` flags fix.

A calculator needs no package to be tried:

* `mechanet prescreen --plugin FILE --calculator NAME` loads a file that registers it, next to the
  campaign's own plugin files;
* a file listed under `plugins:` in project.yaml is copied into the campaign by `generate`, so its
  calculators are there for every `prescreen` of that campaign;
* `--calculator module:callable` names a factory that Python can import, without any plugin
  (`mace.calculators:mace_mp`, say); its `relax_settings` attribute is read as well.

`mechanet plugins` lists every calculator with the settings it recommends, and the
[plugin catalog](../reference/plugin-catalog.md#calculators-for-pre-screening) the built-in ones.
[Pre-screening](../user-guide/prescreening.md) says how the results are judged and which starts it
may drop; the classes are in the [Python API](../reference/python-api.md#calculators-for-pre-screening).
