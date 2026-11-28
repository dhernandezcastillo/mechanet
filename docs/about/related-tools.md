# Related tools, and what MechaNet borrows

:::{admonition} In one paragraph
:class: mn-summary
Other tools automate parts of a computational study of electrocatalysis. They differ from
MechaNet in scope: where the surface comes from, which reactions and mechanisms are written,
whether the energies come from DFT or from a machine-learned model, and what is done with
them. MechaNet starts from one slab you give it, writes the mechanisms that the literature
proposes on its sites, runs them with DFT and analyses them under the computational hydrogen
electrode. Its pathway search, its pre-screening, its descriptor and several of its mechanisms
come from the work below, and its code and its literature table say so. The tools are
described as of November 2026.
:::

## Tools for reaction networks and workflows

**WhereWulff** (Sanspeur, Heras-Domingo, Kitchin and Ulissi, *J. Chem. Inf. Model.* **63**,
2427 (2023), [doi:10.1021/acs.jcim.3c00142](https://doi.org/10.1021/acs.jcim.3c00142)) starts
from the bulk: a Wulff construction gives the facets, a surface Pourbaix analysis chooses the
termination of each facet among clean, OH\* and O\*, and the oxygen evolution is then computed
on single sites through OH\*, O\* and OOH\*. It runs VASP with FireWorks and continues jobs
past the wall time. MechaNet begins later, with a slab you give it, and on that slab writes
more mechanisms, among them mechanisms on two sites.

**Govind Rajan and Carter** (*J. Phys. Chem. C* **124**, 24883 (2020),
[doi:10.1021/acs.jpcc.0c08120](https://doi.org/10.1021/acs.jpcc.0c08120); the code
agrgroup/optimizeOERmechanism, GPL-3) enumerate the oxygen-evolution pathways of a fixed number
of steps that a given list of species allows, with their Gibbs energies, as a mixed-integer
linear program; they applied it to β-NiOOH and Fe-doped NiOOH. The method works on energies,
not on structures: the species and their energies are its input. MechaNet builds the
structures, computes their energies and then searches the network they form (below).

**CARE** (Morandi, Loveday, …, Aspuru-Guzik and López, *Nature Chemical Engineering* (2026),
[doi:10.1038/s44286-026-00361-8](https://doi.org/10.1038/s44286-026-00361-8); the package
`care-crn` on PyPI) builds rule-based reaction networks of CxHyOz species on metal surfaces,
takes their energies from the graph neural network GAME-Net-UQ and runs microkinetic models on
them, up to the electroreduction of CO2 to C3 products. MechaNet builds its networks on one
slab, from the mechanisms of its families, takes every energy it analyses from DFT, and has no
microkinetics.

**autocatpath** (on PyPI since July 2026) builds reaction networks on metal surfaces with ML
potentials, computes barriers with NEB, post-processes the energies with the computational
hydrogen electrode, and gives an uncertainty by comparing models. MechaNet computes no
barriers, and uses ML potentials only to choose the starting structures worth DFT.

## Structure tools that MechaNet does not replace

**CatKit** and **ACAT** build surfaces and adsorbate structures, and **AdsorbML** (Lan et al.,
*npj Comput. Mater.* **9**, 172 (2023),
[doi:10.1038/s41524-023-01121-5](https://doi.org/10.1038/s41524-023-01121-5)) computes
adsorption energies with ML potentials, discarding the relaxations in which the adsorbate
desorbed or dissociated or the surface reconstructed. A slab made with any of them can start a
MechaNet project: `mechanet init` reads a POSCAR, or any format ASE reads, when the cell is three-dimensional
(slab plus vacuum).

## Studies of the kind MechaNet automates

Studies by hand already compare many mechanisms on one surface: Dhaka and Exner,
*J. Catal.* **443**, 115970 (2025), on Co3O4(001), where several mechanisms compete; Awulachew,
Dhaka, Tayyebi and Exner, *J. Mater. Chem. A* **13**, 36104 (2025), seven mechanisms on
hematite at five coverages; and Usama, Razzaq, Hättig, Steinmann and Exner, *Nat. Commun.*
**16**, 6137 (2025), [doi:10.1038/s41467-025-61367-z](https://doi.org/10.1038/s41467-025-61367-z),
in which the Walden-type mechanisms have a lower Gmax(U) than the traditional ones on IrO2(110).
MechaNet writes such a set of mechanisms for every site and pair of sites of a slab, and runs
and reads the calculations.

## What MechaNet borrows

Each of these is credited in the code, and in its literature table
([literature](../science/literature.md)) under the key given:

- **The computational hydrogen electrode** (Nørskov et al., *J. Phys. Chem. B* **108**, 17886
  (2004), [`norskov2004`](../science/literature.md#lit-norskov2004)): every free energy of
  `mechanet thermo`, with water vapour at 0.035 bar standing for liquid water, the default of
  `thermodynamics.water_equilibrium_pressure_bar` ([thermodynamics](../science/thermodynamics.md)).
- **Gmax(U)** (Exner, *ACS Catal.* 2020 and *Mater. Horiz.* 2023; Razzaq and Exner, *ACS
  Catal.* 2023: [`exner2020`](../science/literature.md#lit-exner2020),
  [`exner2023`](../science/literature.md#lit-exner2023),
  [`razzaq2023`](../science/literature.md#lit-razzaq2023)): the largest free-energy span between
  the intermediates of a cycle, which `mechanet thermo` gives for every cycle at every potential
  ([descriptors](../science/descriptors.md)).
- **Exner's bifunctional and Walden mechanisms**: the bifunctional mechanisms I and II (BF-I,
  BF-II) as Exner 2023 defines them, after the bifunctional mechanism of Halck et al. 2014
  ([`halck2014`](../science/literature.md#lit-halck2014)), in the family
  [`bifunctional`](../science/families/bifunctional.md); and the mononuclear-Walden and
  bifunctional-Walden mechanisms of Exner, *Adv. Sci.* 2023
  ([`exner2023walden`](../science/literature.md#lit-exner2023walden)), with the comparison of
  Usama et al. 2025 ([`usama2025`](../science/literature.md#lit-usama2025)), in the family
  [`walden`](../science/families/walden.md). Exner credits the Walden inversion as a motif to
  Hess and Over, *ACS Catal.* **13**, 3433 (2023).
- **The minimum-overpotential search of Govind Rajan and Carter**
  ([`govindrajan2020`](../science/literature.md#lit-govindrajan2020)): `mechanet pathways --rank`
  finds the lowest limiting potential over every cycle of the network, of any length, in the
  form of a bottleneck path, which needs no list of cycles; the family `enumerated` builds every
  occupancy of chosen sites in the spirit of their enumeration
  ([pathway discovery](../science/pathways.md)).
- **Pre-screening as in AdsorbML**: many placements are relaxed with an ML potential and the
  best are computed with DFT, except that a relaxation in which the adsorbate left or
  dissociated, or the sites changed, is kept rather than discarded: it may be an intermediate
  the network does not list, which `mechanet review --discover` adds
  ([pre-screening](../user-guide/prescreening.md)).
- **The surface Pourbaix diagram** (Hansen, Rossmeisl and Nørskov 2008,
  [`hansen2008`](../science/literature.md#lit-hansen2008)): the most stable computed
  termination over pH and potential ([surface Pourbaix diagrams](../science/pourbaix.md)).

Every mechanism family names the papers it follows on its own page
([mechanism families](../science/families/index.md)). What MechaNet leaves out is listed in
[Limits](../science/limits.md).
