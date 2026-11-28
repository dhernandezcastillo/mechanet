# CER against OER selectivity

When you want to know whether chlorine or oxygen evolution is favoured thermodynamically on the
same surface, at the same potentials and pH.

A project computes one reaction. For a comparison, run both on the same slab with an identical
protocol, then analyse them on one scale.

## Steps

1. Make one project per reaction from the same slab file:

   ```bash
   mechanet examples RuO2_110
   mechanet init RuO2_110.vasp oer --reaction oer --yes
   mechanet init RuO2_110.vasp cer --reaction cer --yes
   diff oer/inputs/INCAR_final cer/inputs/INCAR_final
   diff oer/inputs/KPOINTS cer/inputs/KPOINTS
   ```

   Both get the same INCAR templates and KPOINTS, and `vasp:` sections that differ only by Cl.
   Whatever you change in one (a tag, U, starting moments, `vasp.common_overrides`), change in
   the other before `generate`.

2. Generate and run both campaigns as in [Tutorial 3](../../tutorials/cluster.md).

3. Compute the references once, in the CER project, which needs H2, H2O and Cl2
   ([molecular references](references.md)), and give the OER project the same file:

   ```bash
   cp cer/inputs/references.yaml oer/inputs/references.yaml
   ```

4. Analyse both at the same potentials and pH on the SHE scale:

   ```bash
   cd oer && mechanet thermo --scale SHE --pH 0 --potentials 1.36,1.46,1.56 --out campaign/analysis_she
   cd ../cer && mechanet thermo --pH 0 --potentials 1.36,1.46,1.56 --activity Cl-=1
   ```

5. At each potential, compare the lowest Gmax(U) of each reaction (`Gmax_U_eV` in
   `oer/campaign/analysis_she/cycles.csv` and `cer/campaign/analysis/cycles.csv`). The lower
   one points to the reaction that wins thermodynamically; it says nothing about barriers.

The oxygen-covered Ru is an intermediate of both networks, so the two campaigns compute it
twice. Keep the protocols identical, or the comparison means nothing.

## If it goes wrong

| What you see | What it means | What to do |
|---|---|---|
| `note: The configured potentials [1.23, 1.43, 1.53, 1.63] V vs RHE are reported as [...] V vs SHE (pH 0); ...` | `--potentials` was left out in the OER project | Give the same `--potentials` in both |
| `references incomplete: Cl2 needs G_eV, or both energy_e0_eV and free_energy_correction_eV` | The CER references lack Cl2 | Step 3 |
| `protocol differs from the slab's: ...` from `references --collect` | A molecule ran with other settings than the slab | Compute it again from the inputs of `references --molecules` |

Related: [Tutorial 5](../../tutorials/other-reactions.md#1-build-the-chlorine-evolution-network) · [thermodynamics](../../science/thermodynamics.md)
