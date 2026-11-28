# Figures for a paper

When you need the free-energy profile of a cycle or the surface Pourbaix diagram as a file for a
manuscript. Figures need matplotlib: `pip install 'mechanet[plots]'`.

## Steps

1. Analyse at the potentials you want to show, after the frequencies:

   ```bash
   mechanet thermo --potentials 1.23,1.60
   ```

   The first line of the output should begin with `CHE_with_partial_Hessian_free_energy`. A
   screening level (`--electronic-only`) is not a result to publish.

2. Draw the profile of one cycle at one of those potentials:

   ```bash
   mechanet plot-profile aem_m0038_AEM --potential 1.23
   mechanet plot-profile aem_m0038_AEM --potential 1.60 --out figures/fig3b.png --no-moments
   ```

   Each call writes a PNG (200 dpi) and an SVG of the same name, by default
   `campaign/analysis/profile_aem_m0038_AEM_1.23V.png` and `.svg`. The SVG is a vector file for
   Inkscape or Illustrator. `--no-moments` leaves out the panel of local moments under the
   profile. For tables that `thermo --out DIR` wrote (another pH, say), add `--analysis DIR`: the
   profile is drawn from them and written there.

3. Draw the Pourbaix diagram, on the scale and window you want:

   ```bash
   mechanet pourbaix --plot --scale RHE --pH 0:14 --potential 0:2
   ```

   This writes `campaign/pourbaix/pourbaix.png` and `pourbaix.svg`. `--figures` adds the line
   diagram, the hull and more ([the figures](../surface-first.md#the-figures)).

Every number of a figure is also in a table (`cycles.csv`, `pourbaix.csv`), for a plot in your
own style.

## If it goes wrong

| What you see | What it means | What to do |
|---|---|---|
| `aem_m0038_AEM was analysed at [1.23, 1.6] V; run thermo with --potentials including 1.5` | `plot-profile` draws only potentials of the last `thermo` in `campaign/analysis` (or in the `--analysis` folder) | Run `thermo` with that potential, or give `--analysis DIR` for the tables of a `thermo --out DIR` that has it |
| `This cycle has missing or rejected results; no profile is drawn from incomplete data (missing edges: ...)` | A step of the cycle has no free energy | `mechanet review`, or wait for the missing calculations |
| `Figures need matplotlib: pip install 'mechanet[plots]'` | matplotlib is not installed here | Install it, or draw on your own computer |

Related: [Tutorial 4](../../tutorials/analysis.md#3-look-at-one-cycle) · [tables in a spreadsheet](spreadsheet.md)
