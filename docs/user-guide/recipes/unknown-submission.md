# A submission whose outcome is unknown

When `submit` lists a state as `skipped_submission_unknown`, or `status` puts it under *Needs
you* with "the outcome of an earlier sbatch is unknown".

`sbatch` did not answer clearly: it timed out, failed in a way that may still have queued the
job, returned a job ID it could not read, or the connection was lost before its answer was
recorded. MechaNet cannot tell whether the job exists, so it submits nothing more for that state
until you say, rather than queue the same structure twice.

## Steps

1. Look for the job. Every job of MechaNet is named `mn_` and the state ID:

   ```bash
   squeue -u $USER --name mn_n_m0038OH_9b2a79__v1
   sacct -X --name mn_n_m0038OH_9b2a79__v1 --starttime 2026-11-20   # also jobs that ended; the day you submitted
   ```

2. Record what you found, in the project folder:

   ```bash
   mechanet resolve-submission n_m0038OH_9b2a79__v1 --job-id 1234567   # the job exists
   mechanet resolve-submission n_m0038OH_9b2a79__v1 --not-submitted    # no job was created
   ```

   Outside the project folder, give the campaign after the state ID.

3. Go on as usual. With `--job-id`, MechaNet follows that job like any other; with
   `--not-submitted`, the next `mechanet submit --execute` submits the state again.

Until it is settled, each such state counts as one active job toward the job cap.

## If it goes wrong

| What you see | What it means | What to do |
|---|---|---|
| `ERROR: sbatch did not answer within 180 s for STATE; the job may exist: check SLURM, then run ...` | The submission that left the outcome open; the states after it in that call were not submitted (`deferred`) | Steps 1 to 3, then submit again |
| `The last submission of STATE is 'submitted'; nothing to resolve` | That submission is known already | Nothing |
| `No submission is recorded for STATE` | Another state ID, or another campaign | Check the ID, or give the campaign folder |
| `A SLURM job ID consists of digits` | `--job-id` got more than the number | Give the number alone |

Related: [running on an HPC system](../cluster.md#what-submit-does) · [following a campaign](../following.md#six-groups)
