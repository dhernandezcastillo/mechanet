# What you can study

:::{admonition} In one paragraph
:class: mn-summary
MechaNet studies the thermodynamics of an electrochemical reaction on one surface: the
intermediates, steps and catalytic cycles that the literature proposes on its reactive sites,
and their free energies under the computational hydrogen electrode. Oxygen and chlorine
evolution are built in, each with mechanism families that are built by default or on request,
and a plugin adds another reaction. The slab can be an oxide or a hydroxide, a layered
material, a metal, or a single-atom catalyst in a 2D host. Activation barriers, rates and
constant-potential energetics are out of scope.
:::

## Reactions

```{include} ../_generated/study_table.md
```

The table is written from MechaNet's plugin registry at every build of these pages.
Potentials are given against the reversible hydrogen electrode (RHE) or the standard hydrogen
electrode (SHE), as the reaction declares. Any other reaction comes from a plugin, with its
own reservoir species, adsorbates and families: the repository has examples for hydrogen
evolution on Pt(111), which [Tutorial 8](../tutorials/plugin.md) writes part by part, CO2
reduction to CO and nitrogen reduction, and [Extend](../extend/index.md) explains how a plugin
is made. The [plugin catalog](../reference/plugin-catalog.md) lists everything a plain installation
registers.

## Mechanism families

A family writes one kind of mechanism for every site, or pair of sites, it applies to:
adsorbate evolution on one site, O–O coupling between two sites, proton transfer to a
neighbouring acceptor, and so on, each with the papers it follows. `mechanet init` proposes
the families built by default for `scope.families` in `project.yaml`; name another there, or
use the scope `all`, to build it too. [Mechanism families](../science/families/index.md)
describes each family and its literature, and [Choosing the scope](../user-guide/scope.md)
what each choice costs.

Two more families serve other purposes: `coverage` builds terminations for surface Pourbaix
diagrams, and `enumerated` builds every occupancy of one to three chosen sites, with every
elementary step and balanced cycle between them. Beyond the cycles the families write,
`mechanet pathways` finds every balanced cycle that the computed intermediates allow, mixed
routes included, and the route of lowest limiting potential
([pathway discovery](../science/pathways.md)).

## Kinds of slabs

`mechanet init` reads the slab from its structure, in any format ASE reads: oxides and
hydroxides, layered materials, metals, and single-atom catalysts in a 2D host such as Fe–N4 in
graphene, with stepped surfaces, dopants, skewed cells and slabs that already carry
adsorbates. Its sites are exposed O groups on one or two metals (O, OH, H2O) and open metal
sites; on a metal surface these are top sites ([the site model](../science/sites.md)). An O on
three or more metals, or in the lattice, is reported and becomes a site when you add it.

Three slabs come with the package, RuO2(110), IrO2(110) and Pt(111): `mechanet examples`
writes one, and the repository has a ready-made project for each
([example projects](../tutorials/index.md#example-projects)).

## Out of scope

- Activation barriers, rates and microkinetics, and constant-potential or explicit-field
  energetics: the energies are those of the computational hydrogen electrode.
- A complete search of placements, water arrangements and reconstructions (they are sampled,
  not exhausted), or of spin states and magnetic orders (one set of starting moments per
  structure).
- Bulk phase changes, dissolution and intercalant exchange.
- DFT codes other than VASP: ML potentials serve only to pre-screen the starting structures.
  MechaNet's own runner submits to SLURM; a workflow engine can drive the same stages instead
  ([jobflow, AiiDA or your own script](../user-guide/recipes/other-workflows.md)).

A favourable descriptor does not prove a mechanism. [Limits](../science/limits.md) lists what
is not included, and [The method in brief](../science/overview.md) what each number means.
