# Reactions

:::{admonition} In one paragraph
:class: mn-summary
A reaction is declared as data: a subclass of `mechanet.reactions.Reaction` whose class attributes
say what one turnover takes up and gives off, which species leaves or enters once per turnover, how
a step that a family writes is balanced, and on which potential scale the results are reported.
MechaNet works out the electrons from the charges, checks the declaration when the reaction is
registered, balances and checks every step and cycle a family writes, and runs the free energies,
pathway search and Pourbaix diagrams of the reaction, anodic or cathodic, without code of its own.
:::

## What a reaction declares

A `Reaction` declares data only:

* `name` and `title`: the name used in project.yaml (`reaction: her`) and on the command line, and
  the title the outputs print;
* `net`: the reservoir vector of one turnover; electrons follow from charge balance (positive when
  released, so anodic reactions have positive `electrons`);
* `release`: the *turnover marker*, a species of `net` with coefficient +1 (a product given off
  once per turnover: O2 for OER, Cl2 for CER, H2 for HER) or −1 (a reactant taken up once per
  turnover: O2 for ORR, N2 for NRR). Cycles are rotated to end with a released marker or to start
  with a consumed one; pathway discovery searches from the steps that move the marker in the
  reaction's direction and never uses a step that moves it back; the resting-state and Pourbaix
  analyses treat a node that gives a released marker off downhill without electron transfer as
  transient, an intermediate under turnover and not a sink. A species that appears twice per
  turnover (H2O in ORR, NH3 in NRR) cannot be the marker;
* `balance_species`: which species absorbs each element when a family gives only some
  coefficients of a step (`ctx.step(..., given={"H2": 1})`);
* `formation_species`: the species that form any termination from the reference surface (used for
  resting states and Pourbaix diagrams);
* `elementary`: the reservoir vectors that count as one elementary step for `mechanet pathways` (it
  proposes steps between intermediates only with these vectors);
* `walden` (optional): reservoir vectors of Walden steps, in which the product leaves a site as a
  reactant attaches to it, so the bare site is never formed (OER: `{"H2O": -1, "O2": 1, "H+": 1}`).
  Each must give off the turnover marker and take up another species; `pathways` proposes it only
  on one site that holds the product whole ([Walden mechanisms](../science/families/walden.md));
* `free_molecules` (optional): the reservoir species whose molecule, once it has formed, is not a
  bound intermediate, each with its test
  ([A molecule that has formed](species.md#a-molecule-that-has-formed));
* `potential_scale` (`RHE` or `SHE`), `default_potentials` (the potentials a new project gets under
  `thermodynamics.potentials_V`) and `required_references` (the molecules the references file must
  give: `init` writes an entry for each of them, and for the molecules the reaction's species name);
* `coverage_states`: the states the `coverage` family gives each site kind when project.yaml lists
  none, for example `{"open_metal": ("empty", "H")}` for HER; without it the oxide states (O, OH,
  H2O and the vacancy) are used.

For the molecules of `required_references`, `mechanet references --molecules DIR` writes VASP inputs
from the campaign's `INCAR_final` for those MechaNet has a geometry for (H2, H2O, Cl2) and names the
others (CO2, CO, N2, NH3, ...): compute them with the same settings and enter E0 and G_corr in the
references file.

## Checks and balance

`registry.add_reaction` checks the declaration (registered species, element balance of `net`, at
least one electron, a valid marker, the Walden steps, the formation species and the free-molecule
tests) and says what to change. `Reaction.balance` and `Reaction.formation_vector` solve the element
balance exactly, for any species in any order; when the species admit several solutions (H2O, H⁺ and
OH⁻ are related by water autoionization) the species listed first are used. Every step a family
writes is checked for element and charge balance, and every cycle must add up to exactly one
turnover ([Mechanism families](families.md)).

The species of a reaction must be registered before it: built-in (H2O, H⁺, O2, Cl⁻, Cl2) or added
by the same plugin first ([Species and free molecules](species.md)). An installed package therefore
adds a reaction with species of its own inside its `register` function, after them
([How plugins work](how-plugins-work.md#an-installed-package)).

## Anodic and cathodic reactions

The sign of `electrons` decides the direction of the analysis. For a cathodic reaction (HER, ORR,
CO₂ and N₂ reduction) the limiting potential of a cycle is the highest potential at which every
step runs downhill, and the thermodynamic overpotential is η_TD = U_eq − U_L; for an anodic one the
lowest, and η_TD = U_L − U_eq ([Descriptors](../science/descriptors.md)).

A step that exchanges no electron (a molecule that adsorbs or leaves) is not driven by the potential.
If such a step of a cycle is uphill, the cycle has no limiting potential, and `thermo` and
`pathways --rank` say so instead of reporting a number
([nitrogen to ammonia](example-nrr.md) has two such steps).

## An example: oxygen reduction

Associative ORR on the RHE scale:

```python
class ORR(Reaction):
    name = "orr"
    title = "Oxygen reduction reaction"
    net = {"O2": -1, "H+": -4, "H2O": 2}  # O2 + 4 (H+ + e-) -> 2 H2O (cathodic)
    release = "O2"  # consumed once per turnover: cycles start with it
    balance_species = {"H": "H+"}
    formation_species = ("H2O", "H+")
    potential_scale = "RHE"
    default_potentials = (0.9, 0.8, 0.7)
    required_references = ("H2", "H2O")
    elementary = (
        {"O2": -1, "H+": -1},
        {"H+": -1, "H2O": 1},
        {"H+": -1},
        {"O2": -1},
    )
```

The examples of this section declare three more: [hydrogen evolution](example-her.md),
[CO₂ to CO](example-co2rr.md) and [nitrogen to ammonia](example-nrr.md). The built-in oxygen and
chlorine evolution are listed in the [plugin catalog](../reference/plugin-catalog.md), and every
attribute in the [Python API](../reference/python-api.md#reactions-and-species).

## When the pathway sweep is exact

The pathway sweep is exact when a closed walk over the reaction's species that moves the marker
once is necessarily one turnover (`Reaction.closed_walks_are_turnovers`), which holds for OER, CER,
HER, ORR and NRR. If you add species that allow two independent balanced reactions (H2O2 next to H2O
in ORR), enumerated cycles are still checked one by one, but the sweep is skipped
([Pathway discovery](../science/pathways.md)).
