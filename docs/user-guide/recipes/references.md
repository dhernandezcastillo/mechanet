# Compute the molecular references

When the free energies need H2 and H2O (and Cl2 for CER) computed with your slab's protocol:
once per project, after `mechanet generate` and before `thermo`, `pourbaix` or `pathways --rank`.

For a plugin reaction, `inputs/references.yaml` has an entry for each molecule the reaction needs:
H2 alone for HER, CO2 and CO besides H2 and H2O for CO2 reduction. `--molecules` writes inputs for
H2, H2O and Cl2 and names the others; compute those with the same settings and enter E0 and G_corr
by hand. A network without O2 needs no `oxygen_reference`.

## Steps

1. Write the inputs, in the project folder on the HPC system:

   ```bash
   mechanet references --molecules refs --potcars
   ```

   This writes `refs/H2` and `refs/H2O` (and `refs/Cl2` for CER), each with `relax/` and
   `freq/`. Their INCARs come from the campaign's INCAR_final, with the functional, cutoff,
   dispersion and solvation overrides of your project and without +U. `--potcars` adds the
   POTCARs from the slab's PAW datasets; without it, `README.txt` says how to assemble them.

2. Run each molecule with your usual VASP job script, as `README.txt` says: VASP in `relax/`,
   then `cp relax/CONTCAR freq/POSCAR`, then VASP in `freq/`. MechaNet does not submit these.

3. Read the results, again in the project folder on the HPC system:

   ```bash
   mechanet references --collect refs
   ```

   E0 and the free-energy correction of each molecule go into `inputs/references.yaml`, with
   `protocol_id` and three `provenance` flags. MechaNet compares each molecule's functional,
   cutoff, dispersion and solvation tags and PAW datasets with the slab's, and prints what
   differs or could not be compared. It never substitutes literature values, and the analysis
   refuses incomplete references.

## If it goes wrong

| What you see | What it means | What to do |
|---|---|---|
| `PAW datasets of H2, H2O not compared: ...` | The slab's PAW datasets are not readable here, or the molecule runs have no POTCAR or OUTCAR | Run `--collect` again in the project folder on the HPC system; until then `DFT_protocol_compatibility_verified` stays `false` |
| `protocol differs from the slab's: H2O ENCUT: molecule 400, slab 500` | That molecule ran with other settings than the slab | Compute it again from the inputs of step 1, then collect again |
| `H2O: E0 ... eV; G_corr not yet (run freq/)` | `freq/` has not run yet | Run it, then collect again |
| `No molecule results under refs (expected NAME/relax/OUTCAR)` | Nothing has run in `refs/` | Step 2 |
| `references incomplete: H2 needs G_eV, or both energy_e0_eV and free_energy_correction_eV` from `thermo` | A molecule has no value yet | Steps 1 to 3 |

Related: [Tutorial 3](../../tutorials/cluster.md#4-compute-the-molecular-references) · [thermodynamics](../../science/thermodynamics.md#references) · [messages](../../reference/messages.md)
