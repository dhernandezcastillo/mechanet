# Extend

Everything chemistry-specific in MechaNet is a plugin, the built-in oxygen and chlorine evolution
included. A plugin adds reactions, species, adsorbates, mechanism families, commands or ML
calculators, through the same entry points the built-in ones use. [Tutorial 8](../tutorials/plugin.md)
writes one step by step; these pages say what each piece can declare, and the
[Python API](../reference/python-api.md) gives every class.

::::{grid} 1 2 3 3
:gutter: 2

:::{grid-item-card} How plugins work
:link: how-plugins-work
:link-type: doc

Entry points and the registry.
:::
:::{grid-item-card} Reactions
:link: reactions
:link-type: doc

The net reaction, its scale and its species.
:::
:::{grid-item-card} Species and free molecules
:link: species
:link-type: doc

Chemical potentials, and molecules that form.
:::
:::{grid-item-card} Adsorbates
:link: adsorbates
:link-type: doc

How an adsorbate is placed and read back.
:::
:::{grid-item-card} Mechanism families
:link: families
:link-type: doc

Writing the steps and cycles of a mechanism.
:::
:::{grid-item-card} Commands and calculators
:link: commands-calculators
:link-type: doc

New commands and ML potentials.
:::
:::{grid-item-card} Example: hydrogen evolution
:link: example-her
:link-type: doc

A complete plugin, tested on Pt(111).
:::
:::{grid-item-card} Example: CO₂ to CO
:link: example-co2rr
:link-type: doc

A second reaction with its own species.
:::
:::{grid-item-card} Example: nitrogen to ammonia
:link: example-nrr
:link-type: doc

A third, with a longer chain of intermediates.
:::
::::

```{toctree}
:hidden:

how-plugins-work
reactions
species
adsorbates
families
commands-calculators
example-her
example-co2rr
example-nrr
```
