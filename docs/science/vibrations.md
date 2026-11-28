# Vibrations and magnetic moments

:::{admonition} In one paragraph
:class: mn-summary
Vibrational free energies come from a partial Hessian: the frequencies of the reactive atoms only,
with the same frozen background in every intermediate. Soft modes are raised to a floor, and small
imaginary modes are judged by the motion they describe. Local magnetic moments are recorded at
every stage and compared within a state, along a cycle and among the variants of an intermediate,
as diagnostics that never change an energy.
:::

The surface energy and the Hessian belong to the same geometry and energy surface
([how a structure is computed](stages.md#two-protocols)). The active-region harmonic contribution is

$$
F_\mathrm{vib}(T) = \sum \left[\frac{h\nu}{2} + kT \ln\left(1 - e^{-h\nu/kT}\right)\right],
$$

summed over every active mode of the state, so the reference keeps its own correction. At
298.15 K positive frequencies below 100 cm⁻¹ are raised to that floor (raw and floored values
are both reported; `--cutoff 0` gives the raw expression). Imaginary modes are classified
from the Hessian eigenvectors: H-dominated motion across an O–H bond (a libration) down to
80i cm⁻¹ is floored and listed; H motion along the bond (proton-transfer-like) invalidates
the state at any magnitude; soft modes of O or metal atoms are floored but flagged; larger
imaginary modes always invalidate the state. Partial Hessians cannot rule out instabilities
in the frozen region.


## Magnetic moments

Local magnetic moments (the projected moments VASP prints with LORBIT) are reported per atom
and stage, and used in three diagnostics; none of them changes an energy:

* within one state, the moments of 04_static and of every displacement are compared with the
  central structure's (`frequency.max_moment_change_muB`): another electronic solution there
  excludes the free energy;
* along a cycle, the moments of the structures whose energies the analysis uses (02_final
  or 04_static, the energy's own stage) are matched atom by atom through their stable IDs
  (a symmetry image's atoms are relabelled through its lattice translation). The active-site
  atoms are followed per intermediate. Between consecutive intermediates, a moment of at
  least `analysis.moment_change_muB` (0.5 μB) that changes sign anywhere, or a moment that
  changes by more than that farther than `analysis.moment_site_radius_A` (3.6 Å) from every
  metal of the cycle's sites, flags the step: its two intermediates have their spectator
  atoms in different magnetic solutions, or the oxidation went away from the site, and the
  step's free energy contains that difference;
* among the accepted 02_final variants of one intermediate, those whose moments differ in
  the same way are reported as separate magnetic solutions with their energy gap, since the
  gap is then partly a spin-state gap.

Every structure starts from the same MAGMOM (`vasp.magmom_by_element`, `magmom_by_id`);
magnetic states are not enumerated. Moments are not converted to oxidation states, a moment
change is a diagnostic rather than proof of an electronic transition, and a consistent cycle
does not prove the magnetic ground state.
