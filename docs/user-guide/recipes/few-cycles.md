# Frequencies for a few cycles only

When frequencies for every intermediate would cost too much and only some cycles matter for
your question. Their cost is two single points per frequency-active Cartesian coordinate of
every selected structure.

## Steps

1. Once the relaxations are done, find the cycles that matter from the screening energies:

   ```bash
   mechanet thermo --electronic-only
   ```

   The output names the lowest Gmax(U) and eta_TD at each potential; `campaign/analysis/cycles.csv`
   has every cycle. `mechanet cycles` lists the IDs.

2. Write the cycle IDs into `cycles.txt`, one per line:

   ```text
   aem_m0038_AEM
   aem_m0038_bound_OO
   ```

3. Select the structures of those cycles:

   ```bash
   mechanet select --cycles @cycles.txt --max-per-node 1
   ```

   Only the intermediates of these cycles continue, with the reference surface, from which
   every energy is counted. `--families aem,bifunctional` takes every cycle of those families
   instead. `--max-per-node 1` keeps the lowest `02_final` variant of each intermediate; by
   default up to two within 0.1 eV continue.

4. Look at the cost, then run:

   ```bash
   mechanet submit --selected --through freq
   mechanet submit --selected --through freq --execute
   ```

   The first line of the preview counts the displacements left.

## Variations

- More cycles later: run `select` again with the longer list. States that already ran later
  stages stay selected.
- With one variant per intermediate, a slightly higher one may still be the better geometry
  once frequencies are in.

## If it goes wrong

| What you see | What it means | What to do |
|---|---|---|
| `Unknown cycle IDs: ['aem_m0038_aem']` | No cycle has that ID | Copy the IDs from `mechanet cycles` |
| `No cycles of the families ['xyz'] in this campaign; it has aem, ...` | That family was not built | Use one it lists |
| `selected 0 state(s) ...; 2 node(s) wait for 02_final results, ...` | Some variants of those intermediates are still running | Wait, or add `--include-partial` |

Related: [frequencies](../frequencies.md#fewer-structures-for-the-frequencies) · [Tutorial 4](../../tutorials/analysis.md#1-screen-before-the-frequencies)
