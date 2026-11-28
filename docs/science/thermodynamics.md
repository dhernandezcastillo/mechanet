# Thermodynamics: the computational hydrogen electrode

:::{admonition} In one paragraph
:class: mn-summary
Every step exchanges water, protons with electrons, and gases with the solution, and its free
energy follows from the whole-slab DFT energies of its two intermediates and from the molecular
references. Under the computational hydrogen electrode a proton with an electron counts as half an
H₂ molecule, shifted by the potential and the pH. Changing the potential, pH, temperature or
activities needs no new calculation.
:::

$$
\Delta G_{ij}(U) = G_j - G_i + \sum_s \nu_s \mu_s - n\,e\,U_\mathrm{SHE}
$$

Every edge exchanges atoms and electrons with reservoirs. It carries a **reservoir vector**
ν: the amount of each species it produces (negative when consumed), for example
`{H2O: -1, H+: 1}` for \*O + H2O → \*OOH + H⁺ + e⁻. Electrons follow from charge balance,
n = Σ ν_s z_s, positive when released to the electrode. The surface composition change of
an edge i → j must satisfy, element by element, Δn(j) − Δn(i) = −Σ ν_s n_s(element), and
every cycle must sum to exactly one turnover of its reaction (OER: `{H2O: -2, H+: 4, O2: 1}`;
CER: `{Cl-: -2, Cl2: 1}`). `mechanet validate` checks both for every edge and cycle. Every
coadsorbed configuration is one whole-slab calculation; adsorption energies are never added.

The free energy of an edge at potential U is

    ΔG_ij(U) = G_j − G_i + Σ_s ν_s μ_s − n e U_SHE

with, under the CHE,

| Species | μ |
|---|---|
| H⁺ (+ e⁻ at U) | ½ μ(H2) − kT ln10 · pH (and −eU_SHE per electron) |
| H2O | μ(H2O), liquid water through the vapour at its equilibrium pressure, + kT ln a(H2O) |
| O2 | 2 μ°(H2O) − 2 μ(H2) + ΔG(2 H2O → O2 + 2 H2), 4.92 eV at 298.15 K by convention, + kT ln a(O2) |
| Cl⁻ | ½ μ(Cl2) − e U⁰(Cl2/Cl⁻) + kT ln a(Cl⁻), U⁰ = 1.358 V vs SHE at 298.15 K |
| Cl2 | μ(Cl2) + kT ln a(Cl2) |
| plugin species without a rule | E0 + G_corr of the molecule of the same name + kT ln a |

Potentials are reported on the reaction's scale (RHE for OER, SHE for CER; `--scale`
changes it), with U_SHE = U_RHE − kT ln10 · pH. The potentials configured in project.yaml
(`thermodynamics.potentials_V`, on `thermodynamics.potential_scale`) keep their physical
meaning when `--scale` asks for the other scale: they are converted at the analysis pH and the
conversion is noted. pH and activities are analysis settings: changing them needs no new
calculation. On the RHE scale an OER step's free energy does not depend on pH; a CER step
mixing Cl⁻ and protons does.

**Activities** (`thermodynamics.activities` for every analysis; `thermo --activity NAME=VALUE`
for one run) are relative to each
species' standard state: 1 bar for gases, 1 M for ions, pure liquid water. They apply to H2O,
O2, Cl⁻, Cl2 and neutral plugin species; μ°(O2) stays fixed by the water-formation convention
from pure water. Unknown names are refused, and so is H⁺: its activity is the pH. Activities
never move the electrode scale (the CHE keeps p(H2) = 1 bar); for HER, an H2 activity applies
to the released H2 only.

## Temperature

The molecular corrections G_corr must be computed at the analysis
temperature (the references file declares it). Three constants of the scheme are 298.15 K
values: the water-formation free energy (4.92 eV), U⁰(Cl2/Cl⁻) (1.358 V, −1.25 mV/K) and the
liquid-water equilibrium pressure (0.035 bar). At another temperature the analysis warns,
with estimates (about 4.73 eV, 1.289 V and 0.47 bar at 353 K), and records the warning in its
output, unless the references declare `oxygen_reference: {delta_G_2H2O_to_O2_2H2_eV, temperature_K}`
and `chlorine_reference: {U0_V, temperature_K}` for that temperature and the water pressure is
given (`thermodynamics.water_equilibrium_pressure_bar`, or `mechanet thermo --water-pressure BAR`
for one analysis). The `--electronic-only` corrections are 298.15 K values too, and warn the same
way.

## References

μ(H2), μ(H2O) and, for CER, μ(Cl2) come from your references file, as
E0 + G_corr computed with the slab's functional, PAW datasets, cutoff, dispersion and
solvation conventions. MechaNet never substitutes literature values. Liquid water is
represented by the vapour at 0.035 bar (`thermodynamics.water_equilibrium_pressure_bar`)
[Nørskov 2004]; declare with `Gcorr_pressure_bar` the pressure at which your H2O correction
was computed and the analysis moves it by kT ln(p_eq/p) (a note, not a warning: it is the
convention). `mechanet references --collect` records with each molecule how it was computed
(`protocol`: INCAR protocol tags and PAW datasets; `Gcorr_temperature_K`) and sets the
`provenance` flags again on every collect, from the file as it then stands:
`temperature_verified` when every correction was computed there at the file's temperature,
`water_standard_state_verified` when the H2O correction was computed at 1 bar and declared
so, and `DFT_protocol_compatibility_verified` when, with the campaign at hand, the relax
and freq runs of every molecule have the slab's protocol tags (GGA, METAGGA, LHFCALC,
HFSCREEN, AEXX, IVDW, ENCUT, LASPH, LSOL, EB_K; the hybrid and solvent tags only where
switched on) and PAW datasets. The slab's are those of the stage whose energies the analysis
uses, with `vasp.common_overrides` and `stage_overrides`, which `references --molecules`
also writes into the molecule inputs. Values entered by hand are kept but not
vouched for, and an analysis refuses a correction recorded at another temperature. The
references check reports G_corr(H2O) − G_corr(H2) and the H2 stretch your correction
implies: a correction from a finite-difference run with one H held fixed (a common mistake)
shows up as a stretch near 4330/√2 cm⁻¹ instead of about 4330 cm⁻¹ with PBE.

## Same settings across intermediates

Every analysis (`thermo`, `pourbaix`,
`pathways --rank`) also compares the intermediates with each other: for each state whose
energy it uses, the protocol tags above, the PAW dataset and the DFT+U values of every
element, read from the INCAR of the energy's stage (04_static, or 02_final with
`frequency.central = final`) and from the state's `potcar_provenance.json`. A difference, such as a cutoff changed
in project.yaml while part of the campaign had already been prepared, is reported as a
warning that names the states (`protocol_check` in thermodynamics.json). It is not refused,
since a converged change can be legitimate. Starting moments, parallelisation and
convergence tags are not compared: they may differ without changing the Hamiltonian.
