# HPC systems that refuse sbatch from compute nodes

When your HPC system does not let a job submit other jobs, so the refill cannot work from the
compute nodes; the refill then pauses itself and says so.

Normally each job that ends submits the next states. In login mode the jobs only record that
they ended, and a command you run on a login node, a *tick*, does the submitting, with the same
cap and rules.

## Steps

1. Set up the cap and the refill as usual:

   ```bash
   mechanet submit --max-active 20 --refill --execute
   ```

2. Switch the refill to the login node:

   ```bash
   mechanet refill --submit-from login --on
   ```

3. Tick from a login node, in the project folder, now and then:

   ```bash
   mechanet refill --tick
   ```

   Keep it going in a `tmux` or `screen` session, in the environment you submit from:

   ```bash
   source ~/venvs/mechanet/bin/activate
   while true; do mechanet refill --tick; sleep 1800; done
   ```

   or from `cron`, where the login nodes allow it (`crontab -e`, one tick every 30 minutes):

   ```text
   */30 * * * * cd /path/to/project && $HOME/venvs/mechanet/bin/mechanet refill --tick >> refill_tick.log 2>&1
   ```

   SLURM's `scrontab` runs each tick as a job of its own, so it helps only where such jobs may
   call `sbatch`.

4. `mechanet refill` shows the mode, the cap and the latest decisions;
   `mechanet refill --submit-from jobs` switches back.

## If it goes wrong

| What you see | What it means | What to do |
|---|---|---|
| `disabled_reason: sbatch failed in 3 refills in a row (...); if SLURM refuses jobs submitted from compute nodes, use ...` or `sbatch cannot be run here (...)` in `mechanet refill` | Jobs could not submit | Steps 2 and 3 |
| `decision: paused` from `--tick` | The refill is paused; `why` gives the reason | Fix it, then `mechanet refill --on` |
| `No refill is set up for ...; set one up with ...` | There is no refill yet | Step 1 |
| `mechanet refill: recorded: submissions come from ...` in a job's `slurm-<jobid>.err` | Expected in login mode | Nothing |

Related: [running on an HPC system](../cluster.md#hpc-systems-that-refuse-sbatch-from-compute-nodes) · [limit the jobs at once](limit-jobs.md)
