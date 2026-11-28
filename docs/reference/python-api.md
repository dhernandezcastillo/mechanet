# Python API: the plugin interface

The classes and functions a plugin uses to add a reaction, species, adsorbates, mechanism
families, commands or calculators. [Extend](../extend/index.md) shows how they fit together, with
complete examples. Everything on this page is written from the descriptions in MechaNet's code.

## Reactions and species

```{eval-rst}
.. autoclass:: mechanet.reactions.Reaction
   :members: electrons, species, marker_sign, advances, opposes, closed_walks_are_turnovers, balance, formation_vector, is_turnover, describe

.. autoclass:: mechanet.reactions.Species

.. autofunction:: mechanet.reactions.register_species

.. autoclass:: mechanet.reactions.FreeMolecule
```

## Adsorbates

```{eval-rst}
.. autoclass:: mechanet.adsorbates.Adsorbate
```

## Mechanism families and the registry

```{eval-rst}
.. autoclass:: mechanet.plugins.Family

.. autoclass:: mechanet.plugins.Registry
   :members: add_species, add_reaction, add_adsorbate, add_family, add_command, add_calculator, add_sources, reaction, adsorbate, family, ordered_families, core_families, scope_blocks, load_file
```

## Writing steps and cycles

A family's `build(ctx)` receives the builder of the campaign, and writes its intermediates, steps
and cycles with these methods.

```{eval-rst}
.. autoclass:: mechanet.builder.Builder
   :members: node, step, cycle, oer_cycle, nearby_pairs
```

## Calculators for pre-screening

```{eval-rst}
.. autoclass:: mechanet.calculators.Calculator

.. autoclass:: mechanet.calculators.CalculatorFactory

.. autoclass:: mechanet.calculators.Relaxation
```
