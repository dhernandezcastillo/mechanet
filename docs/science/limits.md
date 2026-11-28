# Limits: what is not included

:::{admonition} In one paragraph
:class: mn-summary
MechaNet computes thermodynamics under the computational hydrogen electrode, over a finite,
literature-guided set of hypotheses on one surface. It does not compute activation barriers, rates
or constant-potential energetics, and a favourable descriptor does not prove a mechanism.
:::

* Activation barriers, constant-potential or explicit-field energetics, microkinetics.
* A complete ensemble of solvent configurations, proton wires or reconstructions;
  placements and explicit-water arrangements are sampled, not exhausted.
* Spin-state or magnetic-order enumeration: one starting MAGMOM per structure ([magnetic moments](vibrations.md#magnetic-moments)).
* Bulk phase changes, dissolution, intercalant exchange, alkaline hypochlorite chemistry.
* Lattice or buried oxygen unless its atom is added as a site.
