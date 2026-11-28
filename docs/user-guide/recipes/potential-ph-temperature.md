# Another potential, pH or temperature

When you want the free energies, profiles or Pourbaix diagram under other conditions than those
you analysed. The energies and frequencies stay as they are: no new DFT is needed.

## Steps

1. Give the conditions to the analysis:

   ```bash
   mechanet thermo --potentials 1.40,1.50,1.60                     # on the reaction's scale (RHE for OER)
   mechanet thermo --scale SHE --pH 13 --out campaign/analysis_pH13
   mechanet thermo --activity Cl-=0.5                              # CER
   ```

   On the RHE scale an OER step does not depend on the pH; on the SHE scale each
   proton-coupled step moves by 0.059 eV per pH unit. `--out` writes the tables to another folder
   and leaves those in `campaign/analysis` as they were. `plot-profile` and `report` read such a
   folder with `--analysis`:

   ```bash
   mechanet plot-profile CYCLE --potential U --analysis campaign/analysis_pH13
   mechanet report --analysis campaign/analysis_pH13      # writes campaign/analysis_pH13/report.md
   ```

2. The Pourbaix diagram and the pathway ranking take their own scale, pH and potential options
   (`pourbaix` has no temperature or activity options):

   ```bash
   mechanet pourbaix --plot --scale RHE --pH 0:14 --potential 0:2 --at-pH 1,13
   mechanet pathways --rank --scale SHE --pH 13
   ```

3. To make new conditions the defaults of every analysis, set `thermodynamics.potentials_V`,
   `potential_scale`, `pH` and `activities` in project.yaml before `mechanet generate`.

## Variations

- **Another temperature.** The free-energy corrections of the molecules must be computed at it,
  from the frequency runs you already have:
  1. copy `inputs/references.yaml` to `inputs/references_333K.yaml` and set `temperature_K: 333.15` in the copy;
  2. `mechanet references --collect refs --out inputs/references_333K.yaml`, with `refs` the
     folder of your [molecule runs](references.md);
  3. `mechanet thermo --temperature 333.15 --water-pressure 0.2 --references inputs/references_333K.yaml --out campaign/analysis_333K`.

  The adsorbates' vibrational free energies follow from their frequencies at that temperature.
  `--water-pressure` gives the vapour pressure of water at that temperature (about 0.2 bar at
  333 K; MechaNet's warning names its estimate), at which the vapour stands for liquid water.

## If it goes wrong

| What you see | What it means | What to do |
|---|---|---|
| `note: The configured potentials [1.23, 1.43, 1.53, 1.63] V vs RHE are reported as [...] V vs SHE (pH 13); pass --potentials to choose them on the SHE scale.` | Not an error: the configured potentials were converted | Give `--potentials` on the scale you asked for |
| `references incomplete: Reference temperature must equal the requested analysis temperature` | The references file declares another `temperature_K` | Use a references file for that temperature (Variations) |
| A warning about 4.92 eV, 1.358 V or 0.035 bar | These constants are 298.15 K values | Declare `oxygen_reference` (and `chlorine_reference` for CER) for that temperature in the references file, and give the water pressure for that temperature: `mechanet thermo --water-pressure BAR`, or `thermodynamics.water_equilibrium_pressure_bar` in project.yaml before `mechanet generate` |

Related: [thermodynamics](../../science/thermodynamics.md#temperature) · [Tutorial 4](../../tutorials/analysis.md#2-compute-the-free-energies)
