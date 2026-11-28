# When runs stop

:::{admonition} In one paragraph
:class: mn-summary
A VASP run can end before its stage is done: at the time limit, when the job is cancelled, when
VASP fails, or when VASP never starts. MechaNet tells these apart. A run cut short continues by
itself the next time you submit; a run that failed waits until you have looked at it and retry it
with `--retry`, with the same settings; a run whose launcher failed starts again once the
environment is fixed. Repeating the same `mechanet submit` command is always safe.
:::

```{raw} html
:file: ../_generated/decision-stopped.svg
```

{.mn-figcap}
What to do when a run stopped. [Continue or retry](#continue-or-retry) gives the rules, and [retry a failed structure](recipes/retry-failed.md) the steps.

## Continue or retry

Every unsuccessful attempt is classified:

* **interrupted**: cut short (no OUTCAR footer and no fatal error, a STOPCAR stop of a
  relaxation, or a SIGUSR1/SIGTERM recorded by the runner). The next run continues
  automatically, **without `--retry`**, up to `vasp.max_continuations` (8) per stage or
  unit. A relaxation continues from the archived CONTCAR when at least one ionic step was
  completed; each continuation receives the stage's full NSW. Single points run again. With
  `vasp.restart: carry` the continuation of `01_loose` or `02_final` also starts from the
  electronic state of the stopped run
  ([the electrons at a restart](../science/stages.md#the-electrons-at-a-restart)); without it, from scratch. With
  `vasp.first_loop_nelm` a job that is cut while a first loop runs alone is continued the same
  way: the loop runs again, or is taken over when it had converged.
* **failed**: VASP finished but the result is unacceptable (unconverged, force criterion
  missed, restart fallback, fatal error, nonzero launcher code). These need **`--retry`**
  and count toward `vasp.max_attempts` (2 attempts in total). Settings are never changed
  automatically. With `vasp.first_loop_nelm` two more cases are failures: a first loop that
  ran alone and did not converge within its limit (no atom was moved; the retry runs the loop
  again, with more steps if `vasp.first_loop_nelm` was raised in `config.json`), and a
  relaxation that went on from a first loop of its own that did not converge, however it
  ended (the retry starts from the geometry that relaxation started from).
* **launcher_error**: VASP never started (the launcher could not be executed, or returned
  nonzero without creating an OUTCAR). Fix the environment; the next run re-launches without
  `--retry` and without using either budget.

An attempt left `running` by a process that died is classified from its outputs when the
state lock is free; the verdict is written into `attempt.json` so that `submit` does not
queue the state again.

## Time limits

Generated job scripts contain `#SBATCH --signal=B:USR1@<stop_signal_lead_s>` (set in the
cluster profile; by default 1800 s, or a quarter of the walltime for jobs shorter than 2 h)
and `exec` the runner, so the runner receives the signal:

* during a relaxation it writes `STOPCAR` (`LSTOP = .TRUE.`): VASP finishes the current
  ionic step, writes CONTCAR and stops; the attempt is recorded as interrupted;
* a single point or displacement unit in progress is allowed to finish;
* SIGTERM (hard time limit or `scancel`) is recorded immediately as an interruption, with the
  seconds left in the allocation at that moment (`seconds_to_allocation_end` in `run.json`);
* the run then ends with `run.json` status `incomplete_time_limit` and exit code 0.

Before every stage and every displacement unit the runner compares the remaining
allocation time with `min_remaining_s` (`relaxation` 1800 s, `single_point` 5400 s,
`displacement` 2700 s; settable in the cluster profile) and with measured durations of
earlier attempts (×1.25). A requirement larger than 90% of the allocation is capped at 90%,
so such a stage still starts at the beginning of a fresh job, one per job; a single point
then has to finish within one job. A first electronic loop that runs alone
([the first electronic loop](../science/stages.md#the-first-electronic-loop)) is a single point for this rule: it starts only with
`min_remaining_s.single_point` left (durations of earlier loops are not used), is allowed to
finish when the stop signal comes, and the relaxation after it starts in the next job, which
takes the loop over. A loop that is cut off starts again from nothing, so it has to fit into
one job: the [refill](cluster.md#refill) leaves a state whose loop was cut off twice to you, and
`vasp.first_loop_nelm` caps how long a loop can take. The allocation end is read from
`SLURM_JOB_END_TIME`, else from `squeue`, and its start from `SLURM_JOB_START_TIME`, else from
the moment the runner started; outside SLURM there is no limit.

`mechanet cluster show`, `cluster import` and `submit` check the walltime against these
numbers: a stop signal that would come at the start of every job is an error, and
walltimes shorter than a stage's `min_remaining_s` give a warning. `submit` also flags a
state whose last job ended without starting VASP, and the refill leaves such a state to
you instead of resubmitting it.

To continue, repeat the same command:

```bash
mechanet submit --families aem --through freq --execute
```

Completed stages are skipped, interrupted ones continue, and states whose requested stage
is complete are not submitted again.

Messages that name a stopped or failed run, and what to do about each, are in
[messages and what to do](../reference/messages.md).
