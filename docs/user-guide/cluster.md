# Running on an HPC system

:::{admonition} In one paragraph
:class: mn-summary
On an HPC system with SLURM, `mechanet submit` sends each structure of a campaign to the queue as a job of
its own, which runs its VASP stages one after the other. A cluster profile, written once from a
job script of yours, says how jobs are submitted, and the campaign keeps a copy. Nothing is
submitted until you add `--execute`, the same command can be repeated at any time, and a cap with
a refill keeps a set number of jobs in the queue.
:::

## Before the first submission

[Tutorial 3](../tutorials/cluster.md) goes through these steps once, on the RuO2(110) example:

1. Describe the HPC system from a job script of yours: `mechanet cluster import JOB_SCRIPT --name
   NAME`, then `mechanet cluster use NAME`, and `cluster: NAME` in project.yaml.
   `mechanet cluster show NAME` prints the job script a profile produces.
2. Compute the molecular references: `mechanet references --molecules refs`, run them, then
   `mechanet references --collect refs`.
3. Run the pilot, `mechanet submit --pilot --execute`: the reference surface, one start per
   adsorbate type and the most crowded start. It checks the protocol and measures the timings
   that `mechanet plan` turns into node-hours.

## What submit does

`submit` records every sbatch in `<campaign>/submissions.json`. Without `--execute` it submits
nothing: it prepares the states and writes their job scripts, and lists what it would submit.
For each selected state, in this order:

1. `skipped_complete`: the requested stage is accepted;
2. `skipped_submission_unknown`: the outcome of an earlier sbatch is unknown (a lost
   connection, a timeout). Look for a job named `mn_<state>` with `squeue`/`sacct`, then
   record what you found:
   ```bash
   mechanet resolve-submission <state_id> [campaign] --job-id 1234567   # the job exists
   mechanet resolve-submission <state_id> [campaign] --not-submitted    # no job was created
   ```
3. `skipped_active`: the state's last job is still pending or running (checked with
   `--execute` only). Any SLURM state other than a final one counts as active. If the job
   listing fails, nothing is submitted;
4. `skipped_needs_retry`, `skipped_exhausted`, `skipped_blocked`: a job could not make
   progress (a failed attempt waits for `--retry`, a budget is used up, or the static force
   gate blocks `05_freq`);
5. otherwise the state is a candidate. Candidates furthest along the stage sequence go
   first. With a job cap or `--limit N`, only as many as allowed are submitted and the rest
   are `deferred`. A submission writes `run_job.sh` from the campaign's cluster profile,
   records `submitting`, calls `sbatch --parsable` and records the job ID.

States in items 2 and 4 are listed under `attention`: they wait for a decision. Everything
else resolves itself when the same command is repeated.

`--selected` restricts `prepare`, `submit` and `cleanup` to the states in
`thermo_selection.json` (written by `mechanet select`); `--pilot` selects the reference, one
start per adsorbate type and the most crowded start.

## The job script

The job script is rebuilt from `config.json` at every submission. To change walltime,
modules or the VASP command for an existing campaign, edit the profile and run
`mechanet cluster use NAME`. `mechanet cluster show NAME` prints the exact job script a
profile produces.

What a job script contains, in order: the profile's `shell` (default `/bin/bash`), its
`#SBATCH` options and MechaNet's own (`--job-name mn_<state>`, `--signal`, `--chdir`,
`--output`, `--error`); `OMP_NUM_THREADS=1` and `OPENBLAS_NUM_THREADS=1` unless the profile
sets them; the `setup` lines verbatim (so `export`, `module`, `source`, `conda` lines work as
in your own script); the `environment` entries (double-quoted, so `$VARIABLES` expand); and
`exec python -m mechanet run-state ...`. The runner launches `vasp_command` itself, without a
shell: `$VAR`, `${VAR}` and `${VAR:-default}` of the job's exported environment are expanded,
and command substitution, pipes and redirections are refused when the profile is checked.

## One job per state

A job runs one state's stages in order; in `05_freq` all 2·N
displacement units of that state run inside the same job. The number of jobs a campaign
queues is the number of states submitted, not the number of displacements.

## Job cap

`--max-active N` (default: `max_active_jobs` of the cluster profile, unset
means no cap) keeps at most N of the campaign's jobs pending or running. It counts the
active jobs recorded in this campaign's `submissions.json`, any other job running in one of
its state folders, and one per submission whose outcome is unknown.

```bash
mechanet submit --selected --through freq --max-active 10 --execute
```

## Refill

With `--refill` the selected states are added to `<campaign>/refill.json`.
Whenever `run-state` ends inside a job this campaign submitted, it submits the next states
up to the cap, from the compute node, with the rules of [what submit does](#what-submit-does).

```bash
mechanet submit --selected --through freq --max-active 10 --refill --execute
mechanet refill                    # status: cap, states, recent decisions
mechanet refill --max-active 15    # change the cap
mechanet refill --off              # pause (running jobs continue)
mechanet refill --on               # resume
mechanet refill --clear            # remove the refill
mechanet refill --tick             # submit up to the cap now, with the refill's rules
```

A job that ends with SIGTERM gets no replacement when it was cancelled or preempted (so that
`scancel` on all your jobs does not set off new ones), but it does when SLURM killed it at its
hard time limit, which happens when a stage overran the stop signal: the SIGTERM came at most
120 s before the allocation end (or after it, with `OverTimeLimit`), and SLURM does not show the
job requeued. When the runner could not read the allocation end, SLURM's job state `TIMEOUT` or
reason `TimeLimit` decides. Such a job continues like one that stopped cleanly.

Each job's decision is logged in `refill.json` and as one line `mechanet refill: ...` in the
job's `slurm-<jobid>.err`. The refill pauses itself when a problem would repeat in every job:
a launcher error, a walltime too short for any stage, `sbatch` unavailable inside jobs, three
sbatch errors in a row, or `refill_max_consecutive_failures` (3) jobs in a row whose state
failed without progress. A first electronic loop that ran alone and did not converge
(`vasp.first_loop_nelm`) is such a failure: three in a row point to its step limit or to the
electronic settings, not to one structure. States whose last job made no progress are listed as
`skipped_stalled` instead of being resubmitted, and so is a state whose next step is a single
point, or a first loop that runs alone, that was cut off twice without finishing: it has to
fit into one job. `--retry` is never passed on.

## HPC systems that refuse sbatch from compute nodes

Let a login node submit instead: in
`--submit-from login` mode the jobs only record their end, and each `--tick` submits up to
the cap with all the rules above. Run the ticks in `tmux`/`screen`, from `cron`, or with
`scrontab`:

```bash
mechanet refill --submit-from login --on
while true; do mechanet refill --tick; sleep 1800; done
```
