# How a structure is computed

:::{admonition} In one paragraph
:class: mn-summary
Each starting structure becomes a state that runs through a fixed sequence of VASP stages: a loose
relaxation, a final relaxation, then a single point and the frequencies by finite displacements,
with an extra tighter re-relaxation in the refine protocol. Every stage records its inputs and
results. A run cut short by the time limit continues where it stopped; a run that failed waits for
you to retry it, with the same settings.
:::

```{raw} html
:file: ../_generated/stages.svg
```

## Two protocols

`frequency.central` in project.yaml chooses the sequence of stages before `prepare`; a prepared
state keeps its protocol.

* `final`, the default that `mechanet init` writes: `01_loose` → `02_final` → `04_static` →
  `05_freq`. `04_static` is a single point at the `02_final` geometry with the `02_final` settings
  and a tighter EDIFF; it seeds the displacements and is checked against `02_final`. The energy is
  that of `02_final`, so the energy and the frequencies belong to the same geometry and settings.
* `refine`: `01_loose` → `02_final` → `03_refine` → `04_static` → `05_freq`, where `03_refine` is a
  tighter re-relaxation. The energy is that of `04_static`, at the `03_refine` geometry.

`mechanet submit --through STAGE` names the last stage to run; stages already accepted are checked
and skipped. `05_freq` starts only after `04_static` passes the static check: in the final protocol
the largest force on a frequency-active atom at most `frequency.max_force_eVA` (0.035 eV/Å), and
the same E0 and local moments as `02_final`.

## The electrons at a restart

The [stage settings](../reference/stages.md#the-incar-of-each-stage) show `fresh`, the protocol every campaign ran before the setting existed and the one a project file
without the line still runs: every run of the two stages starts from atomic densities and the
configured MAGMOM, also `02_final` after `01_loose` and every continuation. A relaxation can
so leave the magnetic state it had reached each time its job is continued. With
`vasp.restart: carry` (written by `mechanet init`) a run starts from the state of the run its
geometry comes from:

* its last local moments become MAGMOM, atom by atom. These are the moments inside the atomic
  spheres (LORBIT), smaller than the full moments: a starting guess that points VASP at that
  solution, not a constraint;
* where no charge density is handed on (next point), these moments are multiplied by
  `vasp.carried_moment_factor` (1.2, written by `mechanet init`; a project file without the
  key multiplies by nothing). The moments inside the spheres add up to less than the moment of
  the cell, and VASP's documentation advises starting slightly above the expected moments, 1.2
  to 1.5 times; 1.2 is the lower end. The factor can be given per element. `input_hashes.json`
  records it (`carried_state.moment_factor`) next to the moments as they were printed, and the
  comparison after the restart uses the printed ones. Whether a factor keeps the state more
  often than none is not measured yet: the counts of `collect` (below) say it for a campaign;
* its charge density is read (ICHARG = 1) where it can be relied on: the CHGCAR that a stopped
  attempt left in the stage folder, and for `02_final` that of `01_loose` when both stages use
  the same grids (ENCUT, PREC and the other grid tags) and `01_loose` wrote one. VASP then takes
  the moments from the density and uses MAGMOM only for the symmetry. The density of a failed
  attempt is not handed on. No second copy is made: the continuation reads the file and
  overwrites it with its own. A job that is killed writes none, so the file in the folder is
  then the one its attempt was started from, the density of an earlier step than its last
  moments: it is not handed on either, and the moments alone start the next attempt. For the
  same reason `03_refine` and `04_static` refuse a `02_final/CHGCAR` that `02_final` was
  started from and did not write;
* `01_loose` gets LMAXMIX as `02_final` has it, and its first run is a fresh start, from the
  moments of project.yaml if any;
* whether `02_final` will get the density of `01_loose` is known before any job runs, from the
  INCAR tags of the two stages, and `mechanet generate` says it. The INCAR presets use PREC
  Normal for `01_loose` and Accurate for `02_final`: the grids differ. `mechanet init` therefore
  writes the setting that hands the density on, `vasp.stage_overrides: {01_loose: {PREC:
  Accurate}}` (read from the two templates: every grid tag in which they differ, and `LCHARG:
  .TRUE.` where the loose template switches the file off; no line where the stages differ in
  ISPIN, which is a choice of method); the loose stage then costs per step what the final one
  costs. Without that line `02_final` gets the moments alone and starts its
  electrons anew with them as the first guess. It can then end in another magnetic state than
  `01_loose` reached, and `generate` warns, naming the tags that differ and the line that
  hands the density on. Without spin (ISPIN = 2 not set) there are no moments to carry, and the
  warning says that `02_final` then starts from scratch. Which of the two is right for a system is a matter of cost and of how
  easily its magnetic state changes; `mechanet collect` gives the numbers to decide on (below);
* after its first converged ionic step the run is compared with the step the state was carried
  from: a local moment that changed sign, or by more than `analysis.moment_change_muB`
  (0.5 μB), is another magnetic state. That is recorded in `attempt.json` (`restart_check`) and
  listed by `collect` as a warning of the state. It never stops the relaxation: the energy is
  that of the state it ended in. A runner that was killed with its job, or that died after
  VASP ended, compared nothing; the next `run-state` makes the comparison for that attempt
  from its files before it archives or accepts it, so no restart goes without one.

## The first electronic loop

VASP relaxes by
alternating an electronic loop and a move of the atoms. NELM caps the steps of each loop and
nothing more: when a loop stops at NELM without reaching EDIFF, VASP computes the forces and
moves the atoms all the same, and it has no tag that stops the run instead. The first loop of
a run that starts from atomic densities is the one that needs most steps, so a relaxation can
begin with a move on forces that mean nothing. A project file without the key runs that way,
as every campaign did. With the key (200, written by `mechanet init`):

* a run of `01_loose` or `02_final` that starts without a charge density runs its first
  electronic loop alone first. That is a VASP run of its own in `<stage>/first_loop/`, with
  the INCAR the relaxation would start with (the same Hamiltonian, grids and MAGMOM), no ionic
  step (IBRION = -1, NSW = 0), NELM set to the value of the key, and the charge density
  written (LCHARG = .TRUE., LWAVE = .FALSE.);
* when that loop converged, the relaxation starts from its charge density (ICHARG = 1). MAGMOM
  stays as the loop had it: at a restart VASP reads it for the symmetry. The orbitals of the
  relaxation start from scratch in that density, which VASP keeps fixed for the first NELMDL
  steps;
* when it did not converge within its limit, no atom is moved. The attempt of the stage fails
  with that reason, and the state waits for a decision like any failed stage (`--retry`, [continue or retry](../user-guide/when-runs-stop.md#continue-or-retry)).
  The number of steps is a budget of the run, read from `config.json` when the run starts: it
  can be raised there for the retry, and the plan of the state stays as it is. A loop that
  does not converge with more steps needs other electronic settings (starting moments, ALGO,
  mixing), which means other INCAR templates and a new campaign. A loop that used every step
  of its limit counts as not converged;
* which runs start without a charge density depends on `vasp.restart`. With `fresh`: every
  run of the two stages. With `carry`: the first run of `01_loose`, `02_final` where it gets
  the moments of `01_loose` alone, the continuation of a job that was killed, and the retry of
  a failed attempt. A run that reads a density needs no such loop: the continuation of a job
  stopped at its time limit, and `02_final` on the grids of `01_loose`. The loop starts from
  what the run would have started from: the configured MAGMOM, or the carried moments times
  `vasp.carried_moment_factor`;
* the relaxation's own first loop is judged as well, in all three relaxation stages. A
  relaxation that went on from a first loop that did not converge is a failed attempt, also
  when it was stopped at the time limit, and the attempt after it starts from the geometry it
  started from, not from where it ended. Such a relaxation started from a converged density,
  so this should be rare; `collect` counts it;
* a loop that converged is not run twice for the same start. When the job ends between the
  loop and the relaxation (at the time limit a loop is left to finish, and nothing is started
  after it), or the relaxation is killed before it completed an ionic step and so wrote no
  density of its own, the next attempt takes the loop over (`reused_from` in its record);
* after its first ionic step with a converged loop, the relaxation is compared with the loop
  that ran alone, at the same geometry: energy and local moments, by the rule of the restart
  check above. A relaxation that left the state of its loop is reported (`first_loop_check` in
  `attempt.json`, a warning of the state in `collect`), never stopped. If VASP did not read
  the density of the loop, the relaxation started from scratch: that is recorded, and its own
  first loop decides.

`01_loose` gets LMAXMIX as `02_final` has it (as with `carry`), so that the density of the loop
keeps the d/f on-site density. The loop needs the time of a single point ([time limits](../user-guide/when-runs-stop.md#time-limits)). Whether the
rule is on is part of a state's plan: a prepared state keeps it, and `prepare` refuses a
change with the reason. What it costs is one more start of VASP and the steps in which the
relaxation rebuilds its orbitals in the density it is given; the loop itself is the first
loop the relaxation would have run. Whether the wavefunctions should be handed on as well is
open ([pending](../pending.md), `first-loop-wavefunctions`).

## What collect says about the electrons

Counts that no single state
shows are taken over the whole campaign and printed as notes:

* with `vasp.restart: carry`, how many runs started from the state of the run before them, how
  many of these from its charge density and how many from its moments alone (with the reasons
  the runner recorded), and at how many of each the magnetic state changed, counted over the
  runs that have a comparison (a run that is still going has none yet). A density that was
  handed on and that VASP did not read counts as moments alone. The note also says how many
  of the runs with moments alone had them multiplied by `vasp.carried_moment_factor`;
* in how many relaxation runs the first electronic loop did not converge. VASP goes on to the
  forces and moves the atoms also when a loop stopped at NELM, and a relaxation is accepted on
  its last loop, so an unconverged loop on the way passed without a word. The first loop is
  the likeliest one: it starts from atomic densities, or from carried moments alone. A larger
  NELM in the INCAR template lets it finish. The loop a job was cut in (killed at its time
  limit, or crashed) is not counted: VASP did not stop it and moved no atoms on it;
* with `vasp.first_loop_nelm`, in how many attempts of the relaxation stages the first loop
  ran alone and how many started from a charge density that was handed on (an attempt whose
  loop did not converge ran no relaxation); how many of these attempts took over the loop
  that the attempt before them had run; of the loops that ran, each counted once, how many
  converged, with the smallest and the largest number of steps, how many stopped at their
  limit and how many did not end; how many relaxations went on in another magnetic state than
  their loop had reached; and how many runs were not accepted because the first loop of the
  relaxation itself did not converge.

A state with such a loop carries a warning that names the stage and the attempt, the number of
ionic steps whose loop did not converge and whether the first was among them. A loop that ran
alone and did not converge gives a warning too: no atom was moved, and the relaxation was not
started. `collect` prints how many states have warnings; the warnings themselves are in
`states.csv` (column `warnings`) and `states.json`.

## The INCAR at each attempt

The runner sets ISTART, ICHARG and MAGMOM in the INCAR of the two stages before every attempt,
under the lock of the state, and records them (`carried_state` in `input_hashes.json`).
`prepare`, which `submit` and every refill call while jobs run, accepts an INCAR that differs
from the prepared one in those three tags and never writes one back; any other change to it is
refused as before. With `vasp.first_loop_nelm` and fresh restarts the one such tag is ICHARG.

Without spin polarisation, or without LORBIT, VASP prints no moments: the density alone is
carried, and the comparison says that it had only the energy. If VASP cannot read a carried
density (a job killed while writing it), it starts from the carried moments; the attempt
records that and is not rejected. The setting is part of `plan.json`: a prepared state keeps
its protocol (changing the line in `config.json` is refused with the reason), and `thermo`
warns when energies of states prepared under both protocols meet in one analysis.

## When a run is accepted

Acceptance of a finished VASP run:

* every stage: normal OUTCAR footer, no fatal VASP error, inputs unchanged
  (`input_hashes.json`), and no reported restart fallback;
* relaxations (`01`–`03`): the last ionic step's SCF converged and CONTCAR is valid; a run
  stopped through STOPCAR is never accepted unless it reached its criterion. With
  `vasp.first_loop_nelm` the SCF of the first ionic step must have converged as well;
* `02_final` and `03_refine`: "reached required accuracy" and the largest force on a
  relaxation-mobile atom at most |EDIFFG|;
* `04_static` and frequency single points: every SCF reached EDIFF.

## The check before the frequencies

Before `05_freq` starts, `04_static` is checked; a state that fails gets
`05_freq/BLOCKED.json` with the measured values and is skipped by `submit`
(`skipped_blocked`). The thresholds are read again at every run, so raising one releases a
block.

* Every protocol: the largest `04_static` force on a frequency-active atom must not exceed
  `frequency.max_force_eVA`; above `frequency.warn_force_eVA` a warning is recorded.
  Defaults: 0.035 and 0.03 eV/Å in the final protocol, 0.03 and 0.02 eV/Å in the refine
  protocol.
* Final protocol only: `04_static` must reproduce the `02_final` electronic solution,
  because the node energy comes from `02_final` and the displacements continue the
  `04_static` wavefunction: |E0(04_static) − E0(02_final)| at most
  `frequency.max_static_e0_shift_eV` (0.01 eV) and no local moment changing by more than
  `frequency.max_moment_change_muB` (0.5 μB). A failure means another SCF solution or a
  loosely converged `02_final`. `collect` applies the same rules.

## How a restart is verified

Restart evidence comes from the VASP startup text. A CHGCAR read is recognised by
"charge-density read from file"; "charge density of overlapping atoms calculated" without
that line, or an explicit read error, is a fallback and rejects the run. For WAVECAR, "the
WAVECAR file was read successfully" is the success line; "WAVECAR not read" or a changed
k-point count is a fallback. When neither appears, the attempt carries an "unverified
restart" warning.

## When a run stops

Every unsuccessful attempt is classified, and kept in `previous_attempts/`, never erased:

* **interrupted**: cut short by the time limit, a stop signal or `scancel`. The next run continues
  it automatically, without `--retry`, up to `vasp.max_continuations` (8) times per stage or
  displacement unit: a relaxation goes on from its last geometry, a single point runs again.
* **failed**: VASP finished but the result is unusable (not converged, the force criterion missed,
  a fatal error). It runs again only when you ask with `mechanet submit --retry`, at most
  `vasp.max_attempts` (2) attempts per stage, and settings are never changed by themselves.
* **launcher_error**: VASP never started. Once the environment is fixed the next run launches it
  again, without `--retry` and without using either budget.

## Frequencies by displacements

The vibrational corrections come from a partial Hessian: the reactive atoms and those an adsorbate
adds, with the same frozen background in every intermediate. `05_freq` moves each active coordinate
by +0.015 and −0.015 Å (`frequency.potim`) in two single points, each a restartable unit, all run
one after the other in the state's own job, so N active coordinates cost 2N single points.
[Frequencies](../user-guide/frequencies.md#how-the-displacements-run) gives the folders and
the formula; [vibrations and magnetic moments](vibrations.md) says how the frequencies become
free energies.

[Stage settings and records](../reference/stages.md) gives the INCAR tags of each stage and what each
stage folder records; [running on an HPC system](../user-guide/cluster.md) and
[when runs stop](../user-guide/when-runs-stop.md) cover the jobs, their time limits and the
submission ledger. [Files and folders](../reference/files.md) lists the files of a stage.
