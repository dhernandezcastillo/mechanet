# Frequencies

:::{admonition} In one paragraph
:class: mn-summary
Free energies need the vibrations of the reactive atoms. MechaNet computes them only for the
structures you select after the relaxations are checked: `mechanet select` keeps, for each
intermediate, the variants worth it (by default up to two within 0.1 eV of the lowest), and
`mechanet submit --selected --through freq` runs the single point and the finite displacements of
each, one state per job. Every displacement is a single point of its own that continues after a
time limit, so a long Hessian never has to fit into one job.
:::

## Run them

```bash
mechanet select
mechanet submit --selected --through freq --execute
```

`select` writes `thermo_selection.json`, and `--selected` restricts `prepare`, `submit` and
`cleanup` to the states in it. Before `05_freq` starts, `04_static` is checked
([the check before the frequencies](../science/stages.md#the-check-before-the-frequencies)): a
state that fails gets `05_freq/BLOCKED.json` with the measured values and is skipped by `submit`
(`skipped_blocked`). The thresholds are read again at every run, so raising one releases a block.

## Fewer structures for the frequencies

The cost of frequencies is the number of displacement single points:
twice the number of frequency-active Cartesian coordinates per state. `mechanet plan`
reports it, and node-hours once the pilot has run. To reduce it before queuing:

* `mechanet select` merges variants that relaxed into the same minimum (energies within
  `thermo_selection.duplicate_energy_eV`, 5 meV; every atom within
  `thermo_selection.duplicate_max_shift_A`, 0.1 Å, of a partner of its element, labels
  ignored; local moments within `analysis.moment_change_muB`), keeping the lowest;
  `--keep-duplicates` keeps them all;
* `mechanet select --max-per-node 1` keeps only the lowest 02_final variant of each node;
* `mechanet select --cycles @cycles.txt` or `--families aem,bifunctional` restricts the
  selection to the nodes of those cycles plus the reference surface.

## How the displacements run

`05_freq/POSCAR` is the `04_static` central geometry with the frequency selective-dynamics
mask. For every active Cartesian coordinate two single points are run with the atom
displaced by +h and −h, h = `frequency.potim` (0.015 Å):

```
05_freq/units/u001_atom061_x_plus/   05_freq/units/u001_atom061_x_minus/   ...
```

Each unit has its own INCAR (the `04_static` settings with ISTART 1, ICHARG 0,
LWAVE .FALSE., LCHARG .FALSE.), KPOINTS, POTCAR link, displaced POSCAR, a **copied**
WAVECAR from `04_static`, `input_hashes.json`, `attempt.json` and the VASP outputs. Every
displaced POSCAR is read back and must differ from the central geometry by exactly ±h on its
intended coordinate. With `frequency.delete_wavecar_after_use` (default) the unit's WAVECAR
copy is deleted once the unit is accepted, and with `frequency.prune_unit_outputs` (default)
the files in `frequency.unit_prune_files` (PROCAR, DOSCAR, vasprun.xml, EIGENVAL, CHG, PCDAT,
XDATCAR, REPORT, WAVECAR) are removed from accepted units; units are judged from OUTCAR and
CONTCAR only.

Units run one after the other inside the state's single job (they are never separate SLURM
jobs). An interrupted unit reruns automatically; a failed unit needs `--retry`; other units
still run, up to `frequency.max_unit_failures_per_job` (3) new failures per job. When all
2·N units are accepted:

```
H_ij = -(F_i(+h_j) - F_i(-h_j)) / (2h)      (eV/Å², active coordinates only)
H    = (H + Hᵀ)/2
D_ij = H_ij / sqrt(m_i m_j)                 (m from POTCAR POMASS, amu)
ν    = 521.4709 · sqrt(λ) cm⁻¹ for each eigenvalue λ of D (negative ν for λ < 0)
```

Results go to `05_freq/frequencies.json`. `frequency.method: vasp_ibrion5` uses a single
IBRION=5 run instead, which cannot resume individual displacements.
