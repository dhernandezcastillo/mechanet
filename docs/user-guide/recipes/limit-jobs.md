# Limit the jobs at once

When a campaign should not put all its structures in the queue at once: a limit on queued jobs,
a fair-share policy, or colleagues who share the partition.

## Steps

1. Choose the cap. `max_active_jobs: 20` in the cluster profile sets a default, which a
   campaign takes at `generate`; `--max-active N` on the command line wins over it.

2. Submit with the cap:

   ```bash
   mechanet submit --max-active 20 --execute
   ```

   At most 20 of this campaign's jobs are then pending or running. The cap counts the active
   jobs recorded in `submissions.json`, any other job running in one of its state folders, and
   one for each submission whose outcome is unknown; your other jobs do not count. The states
   left over are `deferred`: repeat the command later, or let the refill do it.

3. Let every job that ends submit the next ones, up to the cap:

   ```bash
   mechanet submit --max-active 20 --refill --execute
   ```

4. Follow and steer the refill:

   ```bash
   mechanet refill                    # cap, states, recent decisions
   mechanet refill --max-active 30    # another cap
   mechanet refill --off              # pause (running jobs go on)
   mechanet refill --on               # resume
   mechanet refill --clear            # remove the refill
   ```

## Variations

- `--limit N` submits at most N jobs in this one call, whatever is running.
- The same works for the frequencies: `mechanet submit --selected --through freq --max-active 10 --refill --execute`.
- An HPC system that refuses `sbatch` inside jobs: [login-node refill](login-node-refill.md).

## If it goes wrong

| What you see | What it means | What to do |
|---|---|---|
| `--refill needs a job cap: --max-active N or scheduler.max_active_jobs` | No cap was given and the profile has none | Add `--max-active N` |
| `refill: not enabled by a preview; repeat with --execute` | A preview changes nothing | Add `--execute` |
| `mechanet refill` shows `enabled: False` and a `disabled_reason` | The refill paused itself: the problem would repeat in every job (a launcher error, a walltime too short, three `sbatch` errors or three failed states in a row) | Fix the cause it names, then `mechanet refill --on` |
| States under `attention` in the events of `mechanet refill` | They wait for you: a failed attempt, a used-up budget, an unknown outcome, or a last job that made no progress | `mechanet status` says which; submit them yourself |

Related: [running on an HPC system](../cluster.md#job-cap) · [when runs stop](../when-runs-stop.md)
