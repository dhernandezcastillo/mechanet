# Tables in a spreadsheet

When you want the numbers of a campaign in Excel, LibreOffice or a notebook rather than in the
terminal.

## Steps

1. Write the tables. Each analysis writes its own, and none runs DFT:

   ```bash
   mechanet collect                              # campaign/analysis/states.csv
   mechanet thermo                               # campaign/analysis/cycles.csv, cycle_moments.csv
   mechanet pathways --rank                      # campaign/pathways/pathways.csv
   mechanet pourbaix --scale RHE --window 1.0:1.8   # campaign/pourbaix/pourbaix.csv, candidates.csv, compositions.csv
   ```

2. Open the one you need:

   | File | One row per |
   |---|---|
   | `analysis/states.csv` | calculation: energies, residual forces, whether it is valid at each level and why not |
   | `analysis/cycles.csv` | cycle and potential: U_L, eta_TD, Gmax(U), largest step, resting state, spin check, missing steps |
   | `analysis/cycle_moments.csv` | cycle, intermediate and active-site atom: its local moment |
   | `pathways/pathways.csv` | cycle of the network, curated or discovered: length, families, intermediates |
   | `pourbaix/pourbaix.csv` | termination: formation free energy A + B·U + C·pH, whether it is stable, its share of the diagram |
   | `pourbaix/candidates.csv` | candidate surface of the `--window`: where it is stable or how far above |
   | `pourbaix/compositions.csv` | composition: its surfaces, the lowest, how far from stable |

   The same folders hold more: `nodes.csv`, `edges.csv`, `resting_states.csv`,
   `frequencies.csv`, `magnetic_moments.csv`.

3. Keep a copy before you change the conditions: `collect` and `thermo` rewrite their tables
   each time. `mechanet thermo --scale SHE --pH 13 --out campaign/analysis_pH13` writes to another folder.

Columns are separated by commas, decimals use a point, and a cell that holds a list (missing
steps, spin flags) holds it as JSON text. A spreadsheet set to decimal commas needs the import
dialog (in Excel: Data › From Text/CSV) with comma and point.

For scripts, every command prints its result as JSON with `--json`:
`mechanet status --json > status.json`.

## If it goes wrong

| What you see | What it means | What to do |
|---|---|---|
| `campaign/states.csv` has no energies | That file is written by `generate`: one row per starting structure | Open `campaign/analysis/states.csv` |
| `cycles with every energy: 0 of N` from `thermo` | No cycle has all its energies yet | See [messages](../../reference/messages.md) |

Related: [Tutorial 4](../../tutorials/analysis.md#4-read-the-tables) · [files and folders](../../reference/files.md)
