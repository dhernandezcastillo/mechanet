# Change the cluster settings of a campaign

When the jobs of a campaign need another walltime, other modules or another VASP command.

A campaign keeps its own copy of the cluster profile in its `config.json`, and every `submit`
writes the job scripts from that copy. So change the profile, then apply it to the campaign.

## Steps

1. Edit the profile, `~/.config/mechanet/clusters/NAME.yaml` (`mechanet cluster list` lists
   them):

   ```yaml
   sbatch:
     time: '12:00:00'          # quoted
   setup:
     - module load vasp/6.4.3
   vasp_command: [srun, vasp_std]
   ```

2. Check it and read the job script it produces:

   ```bash
   mechanet cluster show NAME
   ```

3. Apply it to the campaign, in the project folder:

   ```bash
   mechanet cluster use NAME
   ```

   ```text
   campaign/config.json now uses cluster profile NAME (new job scripts are written at submit)
   ```

4. Submit as usual: new jobs get the new script. Jobs already in the queue keep the `#SBATCH`
   and setup lines they were submitted with, and read the VASP command from `config.json` when
   they start.

## If it goes wrong

| What you see | What it means | What to do |
|---|---|---|
| `Invalid cluster profile ...: sbatch.time must be a quoted string such as '23:59:00' (YAML reads an unquoted 23:59:00 as a number of seconds)` | YAML read the walltime as a number | Put it in quotes |
| `warning: with a walltime of 1.5 h, single_point stages (min_remaining_s: 5400 s) start only at the beginning of a job, one per job; a single point must finish within one job` | The walltime is short for those stages | A longer walltime, or a lower `min_remaining_s` in the profile |
| `vasp.command changed from 'srun vasp_gam' to 'srun vasp_std'` | The campaign had its own command (`vasp.command` in project.yaml), and the profile's replaced it | Put that command in the profile you apply |
| `WARNING: 72 MPI ranks / KPAR=2 is not divisible by NCORE=16` from `submit` | The MPI ranks of the new profile, divided by KPAR, are not a multiple of NCORE | Nothing stops: the plans of the structures do not depend on it. Choose nodes and tasks that divide, or other `vasp.common_overrides` in a new campaign |

Related: [running on an HPC system](../cluster.md#the-job-script) · [Tutorial 3](../../tutorials/cluster.md#2-describe-the-hpc-system-once) · [when runs stop](../when-runs-stop.md#time-limits)
