# Stage settings and records

The exact settings MechaNet writes into each VASP stage, the overrides it refuses, and what each
stage folder records. [How a structure is computed](../science/stages.md) explains the stages and
why they are so; this page is for looking up a tag or a file.

## The INCAR of each stage

`mechanet submit --through loose|final|refine|static|freq` selects the last stage (`refine` exists only in
the refine protocol); earlier accepted stages are verified and skipped.

| Stage | Base INCAR | Changes from the base | Geometry from | Electronic start |
|---|---|---|---|---|
| `01_loose` | INCAR_loose | ISTART 0, ICHARG 2 | `POSCAR` | atomic densities |
| `02_final` | INCAR_final | ISTART 0, ICHARG 2, LWAVE .FALSE., LCHARG .TRUE., LMAXMIX 4 (6 with f elements) | `01_loose/CONTCAR` | atomic densities |
| `03_refine` (refine only) | INCAR_final | ISTART 0, ICHARG 1, PREC Accurate, LREAL .FALSE., ISYM 0, EDIFF `refine.ediff` (1e-6), EDIFFG `refine.ediffg` (-0.015), IBRION `refine.ibrion` (2), NSW `refine.nsw` (60), LWAVE .FALSE., LCHARG .TRUE. | `02_final/CONTCAR` | copy of `02_final/CHGCAR` |
| `04_static`, refine | INCAR_final | ISTART 0, ICHARG 1, EDIFF `frequency.ediff`, NELM `frequency.nelm`, PREC Accurate, LREAL .FALSE., ISYM 0, IBRION -1, NSW 0, LWAVE .TRUE., LCHARG .FALSE. | `03_refine/CONTCAR` | copy of `03_refine/CHGCAR` |
| `04_static`, final | INCAR_final | ISTART 0, ICHARG 1, EDIFF `frequency.ediff`, NELM `frequency.nelm`, ISYM 0, IBRION -1, NSW 0, LWAVE .TRUE., LCHARG .FALSE.; PREC, LREAL and every other tag as in `02_final` | `02_final/CONTCAR` | copy of `02_final/CHGCAR` |
| `05_freq` | INCAR_final | `frequency.method`: `displacements` (default) or `vasp_ibrion5`; the `04_static` settings with ISTART 1, ICHARG 0 | `04_static/POSCAR` | copies of `04_static/WAVECAR` |

Per stage, MechaNet also writes MAGMOM from `vasp.magmom_by_element` / `vasp.magmom_by_id`
and the LDAU arrays from `vasp.dft_u` (or reorders the template's arrays for the species
present), so the INCAR templates stay species-independent. `vasp.common_overrides` apply to
every stage (parallelization tags such as NCORE and KPAR belong there).

## Overrides that are refused

`stage_settings` rejects overrides that would break the chain: ISYM other than 0 in
static/freq, a non-self-consistent ALGO in static/freq, no CHGCAR from final/refine, no
WAVECAR from static, NFREE other than 2 for the displacement method, or, in the refine
protocol, LREAL Auto in refine/static/freq. In the final protocol `04_static` and `05_freq`
may differ from `02_final` only in restart, SCF tolerance and algorithm, symmetry,
ionic-step, output and parallelization tags; a `vasp.stage_overrides` entry that changes any
other tag for one of these stages, or for `02_final` alone, is refused, because the Hessian
would then belong to another energy surface. An override for a stage the protocol does not
run is refused as well.

## Records in a stage folder

| File | Content |
|---|---|
| `INCAR`, `KPOINTS`, `POTCAR`, `stage.json` | Prepared inputs (refused if edited later) |
| `input_hashes.json` | Hashes of INCAR, POSCAR, KPOINTS, POTCAR; source, size and hash of copied CHGCAR/WAVECAR; geometry source and continuation; with `vasp.restart: carry`, `carried_state`: the run the electronic state came from, its moments by atom ID, the density used or why none was, and the INCAR tags that differ from the prepared ones (null for a fresh start); with `vasp.first_loop_nelm`, `first_loop`: what was done about the first electronic loop of the run (below) |
| `attempt.json` | `status` (`running`, `complete`, `interrupted`, `failed`, `launcher_error`), command, host, SLURM job, return code, wall time, parsed result, warnings; for accepted runs the hashes of OUTCAR, vasprun.xml and CONTCAR; with `vasp.restart: carry`, `restart_check`: whether the run went on in the state it was given; with `vasp.first_loop_nelm`, `first_loop_check`: whether the relaxation went on in the state its first loop had reached when that ran alone |
| `first_loop/` | With `vasp.first_loop_nelm`, for an attempt whose first electronic loop ran alone: the VASP run of that loop (INCAR, POSCAR, KPOINTS, OUTCAR, vasprun.xml, its own `input_hashes.json`). Its CHGCAR is moved into the stage folder, where the relaxation reads it; it goes back when the attempt is archived and the relaxation wrote none of its own. The folder is archived with its attempt |
| `previous_attempts/NNN/` | Archived attempts with `archive.json` (`interrupted`, `failed` or `launcher_error`) |
| `continuation.json` | Present only between archiving an attempt and recording the next one |
| `PENDING.json`, `BLOCKED.json` | Not started yet / blocked by the static force gate |

The entry `first_loop` of `input_hashes.json` (only for a state prepared with
`vasp.first_loop_nelm`, and for its relaxation stages):

| Key | Content |
|---|---|
| `alone` | Whether the first electronic loop of this run ran alone before the relaxation |
| `because` | Where it did not: the charge density the run starts from (that of `01_loose`, of a stopped attempt, or of `02_final` for `03_refine`) |
| `nelm`, `incar` | Where it did: its step limit, and the INCAR tags in which its run differs from the start of the relaxation |
| `status` | `converged`; `not_converged` (it stopped at its limit); `failed` (it did not end normally); `interrupted`; `launcher_error`; `running` |
| `iterations`, `elapsed_s`, `returncode` | The electronic steps it took, its wall time and the return code of VASP |
| `energy_e0_eV`, `moments_muB` | What it ended with: E0 and the local moments by atom ID (the relaxation is compared with these) |
| `density` | The CHGCAR the relaxation was started from: size, hash and the run that wrote it |
| `reason` | Where the attempt ended with its loop: why |
| `reused_from` | The loop is the one an earlier attempt had run for the same start: its folder, relative to the stage folder |

`<state>/run.json` records each run: `status` is `complete`, `incomplete_time_limit`
(stopped cleanly, exit code 0) or `failed` (exit code 2), with the stage reached, signals
received, `vasp_launches` and, for a failure, `failure_kind` (`stage`, `launcher` or
`other`). Restart files are never part of the output hashes, so deleting a WAVECAR or CHGCAR
after the stage that needs it has been accepted affects nothing.

## Locks

A run holds `flock` on `<state>/.run.lock` and the ledger on `<campaign>/.submission.lock`.
On file systems without `flock` an atomic directory lock with host, PID, SLURM job and start
time is used instead; it counts as stale only when its SLURM job is no longer active, or
when it belongs to a dead process on the same host.
