# Compatibility promise

:::{admonition} In one paragraph
:class: mn-summary
Nothing that a version of MechaNet offered disappears by accident. For every version, a list in the repository records what it offered: every command with its options and
their choices, the built-in reactions, mechanism families, adsorbates, plugin commands and
literature keys, and every public name of every module. A test checks at every run of the test
suite that all of it is still there. Something is removed only on purpose, by removing it from
every list that has it in the same commit, where a review sees it. The promise covers what
exists and how it is called, not what it does.
:::

## What each version records

`tests/data/public_surface_X.Y.Z.json` lists what version X.Y.Z offered:

- every command, with each of its options and positional arguments and, for an option with a
  fixed set of choices, the choices; and the options of `mechanet` itself;
- what a plain installation registers: the reactions, adsorbates, mechanism families, plugin
  commands and literature keys;
- every public name (one that does not start with `_`) that each module of the package defines:
  a function with its parameters in their order, a class with its public members and, for a
  dataclass, its fields in their order, and a constant.

A name is listed under the module that defined it in that version. The lists hold:

```{include} ../_generated/surface_table.md
```

## What the test checks

`tests/test_public_surface.py` compares the MechaNet it imports with every list:

- every command of a list still exists, with every option and argument it had; an option with
  choices keeps every choice it had;
- every option of `mechanet` itself, and every reaction, adsorbate, family, plugin command and
  literature key, is still there;
- every module of a list can still be imported, and has every name the list gives it: a
  function keeps its parameters, in their order, and may gain new ones only after them; a class
  keeps its public members; a dataclass keeps its fields, in their order, and may gain new ones
  only after them; a constant only has to exist;
- a name that moved to another module still counts as there when its old module still offers
  it under the same name;
- each list is a real one: it holds the number of commands its version had, as the test records
  it, at least 27 commands, more than 200 options and arguments, and more than 500 public names;
- the installed version has a list of its own. A new version is made with its list, written
  by `python tests/test_public_surface.py --write` ([Contributing](contributing.md)).

## What it means for you

A command line, a script or a plugin that uses commands, options, choices and public names of
a version finds all of them in every later version, and every function it calls still has the
parameters it had, under the same names and in the same order. New commands, options,
choices, parameters and names may be added; a new parameter comes after the old ones.

The test does not check what a command or a function does with them: its results, what it
prints, the files it writes, the defaults, and the settings of `project.yaml` are not part of
the lists. What changed there is described for each version in the [changelog](changelog.md).
