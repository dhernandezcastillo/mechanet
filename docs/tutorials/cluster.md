# Tutorial 3: Running on your HPC system

You run the RuO2(110) campaign of Tutorial 1 on an HPC system with SLURM, from your own VASP job script to
a pilot, all {{ n_starts }} starting structures and the frequencies, and follow every job on one
status page.

:::{container} mn-chips
{bdg-success}`Needs: an HPC system with SLURM, VASP and your PAW library` {bdg-info}`You learn: cluster import · references · submit · status · select · cleanup` {bdg-light}`Result: relaxed structures and frequencies, ready for tutorial 4`
:::

You need four things on the HPC system: MechaNet in a Python environment that the compute nodes can
see, a job script that already runs VASP there, your licensed PAW library, and the project of
[Tutorial 1](first-network.md). The output shown is what MechaNet printed for that project.
Wherever a step needs VASP or SLURM, the output comes from the documentation's demo instead, in
which stand-ins for VASP and SLURM run the jobs: job numbers, job states and energies there are
made up, and the step says so. Repeating a command is always safe.

## 1. Install MechaNet on the HPC system

Install it in a virtual environment on a file system that the compute nodes see:

```bash
$ python3 -m venv ~/venvs/mechanet
$ source ~/venvs/mechanet/bin/activate
$ pip install mechanet
$ mechanet --version
```

```text
mechanet 0.2.0a2
```

Until the first release is on PyPI, install it from the repository, as
[Install](../get-started/install.md#with-pip) shows. Each job runs MechaNet with the Python
that ran `mechanet submit`, by its absolute path, unless the cluster profile sets `python:` (and
`MECHANET_PYTHON` in the job's environment overrides both), so submit from this environment. Copy
the project folder `ruo2` of Tutorial 1 over, or build it again on the HPC system.

To pre-screen with an ML potential on the HPC system, put its model file in MechaNet's models folder
first, so that jobs need no internet: `mechanet models NAME --download` on the login node does it
(UMA with your Hugging Face token), and [Model files without internet](../user-guide/recipes/model-files.md)
gives the other ways.

:::{admonition} Check
:class: mn-check
`mechanet --version` answers on the login node, with the environment activated.
:::

## 2. Describe the HPC system once

MechaNet writes one job script per structure from a *cluster profile*. You make the profile once,
from a job script that already runs VASP on this HPC system, here `vasp_job.sh`:

```bash
#!/bin/bash -l
#SBATCH --job-name=vasp
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=64
#SBATCH --time=24:00:00
#SBATCH --partition=standard
#SBATCH --account=my_project
#SBATCH --mail-user=me@uni.example
#SBATCH --mail-type=END

module purge
module load intel/2023 intel-mpi vasp/6.4.2
export OMP_NUM_THREADS=1

srun vasp_std > vasp.out 2>&1
```

```bash
$ mechanet cluster import vasp_job.sh --name hpc
```

```text
wrote .../.config/mechanet/clusters/hpc.yaml
  vasp:   srun vasp_std
  sbatch: nodes=1, ntasks-per-node=64, time=24:00:00, partition=standard, account=my_project
  setup:  3 line(s)
  note: line 15: left out '> vasp.out', '2>&1' of the VASP launch line (the runner writes VASP's output to stdout.log and stderr.log itself, runs no shell, and the job's time limit bounds VASP)
  note: 3 line(s) were not copied (ignored_lines in the profile): #SBATCH --job-name  (set by mechanet for each job); #SBATCH --mail-user  (personal); #SBATCH --mail-type  (personal)
  note: Jobs run mechanet with the Python that runs `mechanet submit` (by its absolute path) unless the profile sets `python:`; it must be reachable from the compute nodes.
next: `mechanet cluster show hpc` prints the job script this profile produces
```

The profile is a small YAML file in `~/.config/mechanet/clusters/` (`MECHANET_CONFIG_DIR` moves
the folder). The import keeps what describes the HPC system and leaves out what belongs to one
person or one submission:

| In your script | In the profile |
|---|---|
| `#SBATCH` resources (nodes, tasks, time, partition, account, ...) | Kept |
| Job name, output files, mail, `--begin`, `--dependency` | Left out: MechaNet sets its own, or they belong to one submission |
| `module`, `source`, `export`, `conda` lines, plain assignments | Kept verbatim and in order |
| The VASP launch line | Becomes `vasp_command`, without redirections or a trailing `&` |
| The shell (`#!/bin/bash -l`) | Kept |

Now look at exactly what MechaNet will submit:

```bash
$ mechanet cluster show hpc
```

```text
.../.config/mechanet/clusters/hpc.yaml: valid
VASP is launched by the runner inside the job as: srun vasp_std

Job script for one state (STATE stands for the state folder):
  #!/bin/bash -l
  #SBATCH --job-name=mn_STATE
  #SBATCH --nodes=1
  #SBATCH --ntasks-per-node=64
  #SBATCH --time=24:00:00
  #SBATCH --partition=standard
  #SBATCH --account=my_project
  #SBATCH --signal=B:USR1@1800
  #SBATCH --mail-type=NONE
  ...
  module purge
  module load intel/2023 intel-mpi vasp/6.4.2
  export OMP_NUM_THREADS=1
  ...
  exec "$MECHANET_PY" -m mechanet run-state ... --through final --execute
```

Your resources and module lines are there, with MechaNet's own lines added. `--signal=B:USR1@1800`
means that 30 minutes before the time limit MechaNet tells VASP to stop cleanly, and the next job
continues the structure ([time limits](../user-guide/when-runs-stop.md#time-limits)). A walltime
too short for a stage would be reported here. Then open the profile and add two keys:

```yaml
potcar_dir: /path/to/potpaw_PBE     # your licensed PAW library
max_active_jobs: 20                 # never more than 20 of this campaign's jobs at once
```

:::{admonition} Check
:class: mn-check
`cluster show hpc` says `valid`, and its job script holds your `#SBATCH` resources and your
`module` lines. [Running on an HPC system](../user-guide/cluster.md#the-job-script) lists every line
of the job script.
:::

## 3. Connect the project

Tutorial 1 built the campaign without a cluster profile, and `generate` warned about it. Write
`cluster: hpc` into `ruo2/project.yaml`, so that the next `generate` takes the profile (a new
project gets it at `init`, with `--cluster hpc`). The campaign that exists already takes it with
`cluster use`:

```bash
$ cd ruo2
$ mechanet cluster use hpc
```

```text
campaign/config.json now uses cluster profile hpc (new job scripts are written at submit)
```

Then assemble the POTCAR of every structure from your library, with the datasets that
`vasp.potcar_variants` in `project.yaml` names for each element (Ru_pv, O and H here):

```bash
$ mechanet prepare --potcars
```

```text
prepared 80 state(s); nothing was submitted.
state_id                          potcar_ready
--------------------------------  ------------
n_0016empty_0019empty_4d1879__v1  True
n_0016empty_31a3f6__v1            True
...
... 70 more
```

:::{admonition} Check
:class: mn-check
`potcar_ready` is `True` for every state. A message `Licensed PAW dataset unavailable here` names
the file it looked for: check `potcar_dir` in the profile and the folder names of your library.
:::

## 4. Compute the molecular references

The free energies need H2 and H2O (and Cl2 for chlorine evolution) computed with your slab's
functional, PAW datasets, cutoff and dispersion. MechaNet writes their inputs:

```bash
$ mechanet references --molecules refs --potcars
```

```text
wrote refs/H2, refs/H2O
run relax/, copy CONTCAR to freq/POSCAR, run freq/, then `mechanet references --collect refs`
```

Each molecule gets a `relax/` and a `freq/` folder, with inputs derived from your INCAR_final and
the functional, cutoff, dispersion and solvation overrides of `vasp:` in your project. For each
molecule, run VASP in `relax/`, copy `relax/CONTCAR` to `freq/POSCAR`, and run VASP in `freq/`
with your usual job script; MechaNet does not submit these. Then read the results, in the project
folder on the HPC system, where the slab's PAW datasets are readable:

```bash
$ mechanet references --collect refs
```

```text
updated .../ruo2/inputs/references.yaml
  H2: E0 -100.003000 eV; G_corr -0.3306 eV
  H2O: E0 -100.003000 eV; G_corr -0.5303 eV
  protocol_id: molecules: GGA=PE IVDW=12 ENCUT=500 LASPH=.TRUE.; PAW PAW_PBE H 01Jan2000, PAW_PBE O 01Jan2000 (mechanet references --collect)
  verified: temperature_verified, water_standard_state_verified, DFT_protocol_compatibility_verified
  note: G_corr is the ideal-gas value at 1 bar; for H2O the analysis moves it to the liquid-water pressure (thermodynamics.water_equilibrium_pressure_bar).
```

This output was made with the demo's stand-ins for VASP and the PAW files, so the energies and
the PAW labels are made up (illustrative numbers). E0 and the ideal-gas free-energy correction of each molecule go into
`inputs/references.yaml`, with `protocol_id`, a description of how the molecules were computed,
and the checks MechaNet could make itself: every correction was computed at the analysis
temperature, the water pressure is declared, and every molecule's functional, cutoff, dispersion
and solvation tags and PAW datasets match your slab's. A mismatch, or anything it could not
compare, is printed as a warning and leaves that check unconfirmed. MechaNet never substitutes
literature values, and the analysis refuses incomplete references
([Compute the molecular references](../user-guide/recipes/references.md)).

:::{admonition} Check
:class: mn-check
`verified:` names all three checks, and no `WARNING` line follows.
:::

## 5. Run the pilot

Before the whole campaign, run a few structures that test your protocol on the HPC system and
measure the timings. Without `--execute`, `submit` only shows what it would do:

```bash
$ mechanet submit --pilot
```

```text
preview: 8 state(s): 8 dry_run; job cap 20
state                           status   next stage  through
------------------------------  -------  ----------  -------
n_0016empty_31a3f6__v1          dry_run  01_loose    final
n_0016H2O_882d11__v1            dry_run  01_loose    final
n_0016OH_d3905d__v1             dry_run  01_loose    final
n_0016OO_67c095__v1             dry_run  01_loose    final
n_0016OOH_6ccd66__v1            dry_run  01_loose    final
n_m0038H2O_m0046OOH_ad2d51__v4  dry_run  01_loose    final
n_m0038O_d0b786__v1             dry_run  01_loose    final
ref                             dry_run  01_loose    final
note: Preview: SLURM was not queried, so the cap assumes no active jobs.
Preview only: add --execute to submit.
```

The pilot is the reference surface (`ref`), one start per adsorbate type (here H2O, OH, OO, OOH,
O and the empty bridge site) and the start with the most added atoms. The job cap comes from
`max_active_jobs` in the profile. Each structure is one job, which runs `01_loose` and then
`02_final`. Submit them:

```bash
$ mechanet submit --pilot --execute
```

```text
submit: 8 state(s): 8 submitted; job cap 20 (8 active)
state                           status     next stage  through  job
------------------------------  ---------  ----------  -------  -----
n_0016empty_31a3f6__v1          submitted  01_loose    final    48211
n_0016H2O_882d11__v1            submitted  01_loose    final    48212
...
ref                             submitted  01_loose    final    48218
```

The job numbers come from the demo's stand-in for `sbatch`. Jobs are named `mn_<state>`; each
state folder holds `run.json`, one folder per stage and the job's `slurm-<id>.out`. When the
pilot has run, look at a few OUTCARs, then count what finished (here the demo's stand-in for VASP
ran the pilot):

```bash
$ mechanet status
```

```text
RuO2_110: 80 states, target 02_final (as last submitted; 02_final where never submitted)
SLURM: 0 job(s) of this campaign (0 running, 0 queued)

  ✓ finished 8   ▶ running 0   ◷ queued 0
  ↻ to continue 0   ! needs you 0   ⋅ not started 72
...
```

`mechanet plan` now ends with a node-hour estimate for the whole campaign, from the timings of the
pilot.

:::{admonition} Check
:class: mn-check
Every state of the pilot is finished, none needs you, and `mechanet plan` gives node-hours
instead of `node-hours: unknown`.
:::

## 6. Run everything

Without a selection, `submit` takes every structure of the campaign. Nothing reaches SLURM
without `--execute`: without it, `submit` prepares the states, writes their job scripts and lists
what it would do, as in step 5. The job numbers below come from the demo's stand-in for `sbatch`.

```bash
$ mechanet submit --execute
```

```text
submit: 80 state(s): 52 deferred, 20 submitted, 8 skipped_complete; job cap 20 (20 active)
state                             status     next stage  through  job
--------------------------------  ---------  ----------  -------  -----
n_0016empty_0019empty_4d1879__v1  submitted  01_loose    final    48301
n_0016empty_m0046O_d4c3bd__v1     submitted  01_loose    final    48302
...
n_0016OH_m0046OOH_4825b2__v1      submitted  01_loose    final    48320
n_0016OH_m0046OOH_4825b2__v2      deferred   01_loose    final
n_0016OH_m0046OOH_4825b2__v3      deferred   01_loose    final
...
... 47 more (--json shows all)
8 state(s) already complete through the requested stage.
NOTE: 52 state(s) wait for a free slot under the job cap (20); repeat this command later, or add --refill.
```

The structures of the pilot are complete and skipped. As many jobs go to the queue as the cap
allows, and the rest wait as `deferred`. Repeat the command later, or let every job that ends
submit the next ones:

```bash
$ mechanet submit --refill --execute
```

The refill keeps the campaign at the cap until every structure has run; `mechanet refill` shows
it, and [Limit the jobs at once](../user-guide/recipes/limit-jobs.md) explains how to pause or
change it. Repeat `mechanet submit --execute` whenever you like: finished states are skipped,
states with a live job are skipped, and states stopped by the walltime continue where they
stopped. The summary table names what needs you:

| Status | Meaning | What to do |
|---|---|---|
| `submitted`, `dry_run` | Queued now, or would be | Nothing |
| `skipped_complete`, `skipped_active` | Done, or a job is pending or running | Nothing |
| `deferred` | Waits for a free slot under the job cap | Repeat later, or use `--refill` |
| `skipped_needs_retry` | VASP finished but the result failed a check | Look at the stage's `attempt.json` and OUTCAR, then `--retry` ([Retry a failed structure](../user-guide/recipes/retry-failed.md)) |
| `skipped_exhausted`, `skipped_stalled` | The retry budget is used up, or the last job made no progress | Inspect the state folder ([When runs stop](../user-guide/when-runs-stop.md)) |
| `skipped_blocked` | The single point before the frequencies failed its check (`05_freq/BLOCKED.json`) | Read `BLOCKED.json` ([Frequencies](../user-guide/frequencies.md#run-them)) |
| `skipped_submission_unknown` | sbatch did not answer clearly | Run the `mechanet resolve-submission ...` command it prints |

:::{admonition} Check
:class: mn-check
The first line adds up to all {{ n_starts }} states, `submitted` never exceeds the cap, and no
state is listed under `NOTE: ... need a decision`.
:::

## 7. Follow the campaign

```bash
$ mechanet status
```

`status` sorts every structure into one of six groups, measured against the stage it was last
submitted for: finished, running, queued, to continue (stopped part way; the next submit continues
it), needs you, or not started. It reads the run records, the submission ledger and one `squeue`
listing, and changes nothing except writing `campaign/status.html`. The output below comes from
the documentation's demo: a RuO2(110) campaign with the aem and bifunctional families only, caught
mid-run, with made-up job states.

```text
RuO2_110: 38 states, target 02_final (as last submitted; 02_final where never submitted)
SLURM: 10 job(s) of this campaign (5 running, 5 queued)

  ✓ finished 11   ▶ running 5   ◷ queued 5
  ↻ to continue 3   ! needs you 2   ⋅ not started 12

Intermediates: 10 of 16 have a finished structure
Cycles (12 symmetry-unique): 5 with every intermediate finished, 7 partly, 0 not yet
  3 of the 5 complete held up: an intermediate has no structure the last collect accepted (mechanet review)
  aem                          2 cycles: 2 complete, 0 partly, 0 not yet
  bifunctional                10 cycles: 3 complete, 7 partly, 0 not yet

Needs you:
  n_0016OH_m0046OOH_4825b2__v2  02_final failed: Final geometry did not reach its ionic convergence criterion; use --retry
  n_m0038OH_m0046OOH_a3e122__v2  01_loose failed: The first electronic loop, run alone, did not end normally (VASP launcher returned 1): no atom was moved and the relaxation was not started; use --retry

Finished, but not accepted at the last collect (mechanet review shows why and what to do):
  n_m0038OH_9b2a79__v1  *OH₃₈: relaxed into *O₃₈ · μ-OH₁₉, image of *O₄₆ · μ-OH₁₆

Jobs:
       48214  RUNNING        9:41:07  n_0016OH_m0046OO_55b6d7__v1  *OO₄₆ · μ-OH₁₆
       48215  RUNNING        6:15:52  n_0016OH_m0046OO_55b6d7__v2  *OO₄₆ · μ-OH₁₆
       48234  RUNNING        0:22:10  n_m0038OOH_5560a2__v3  *OOH₃₈
       ...

Page with every cycle, its steps and its structures: campaign/status.html
...
```

Two structures need you: a final relaxation that did not converge, and a first electronic loop
that ended with an error before any atom moved. After a look at their OUTCAR, `--retry` runs them
again ([Retry a failed structure](../user-guide/recipes/retry-failed.md)). One structure finished
but was not accepted: its H moved from the O on Ru 38 to the bridging O 19, so it relaxed into
another intermediate ([Checking results](../user-guide/checking-results.md)). Copy
`campaign/status.html` to your computer and open it in a browser:

```{figure} ../images/status-page.png
:alt: The status page of a RuO2(110) campaign: six boxes with the counts per group, a table of the two structures that need you, a table of the structure the last collect did not accept, the legend of the squares, and the grid of the aem family.

The status page of the demo campaign, caught mid-run with made-up job states.
```

Each row of a grid is a site or a pair of sites, each column a route of the family, and each cell
a cycle: one column of squares per intermediate, in the order of the cycle, with one square per
starting structure. Select a cell for the cycle's steps and the status of each structure.
`--cycles` prints the same marks in the terminal, and `--list todo` prints the IDs of the states
a submit would start, for `--states @FILE`. [Following a campaign](../user-guide/following.md)
explains the page in detail, and <a href="../status-example.html">the example page</a> lets you
try it.

:::{admonition} Check
:class: mn-check
The six counts add up to the number of states on the first line, here 11 + 5 + 5 + 3 + 2 + 12 =
38, and `campaign/status.html` opens in a browser without a server or internet.
:::

## 8. Collect, select, frequencies

Once the relaxations have finished, `collect` reads them. The output from here on comes from the
demo campaign of [Tutorial 4](analysis.md): RuO2(110) with the aem family only
({{ n_aem_starts }} starting structures), all relaxed by the stand-in for VASP.

```bash
$ mechanet collect
```

```text
collected 11 states into .../ruo2/campaign/analysis
  valid: 11 02_final relaxations, 11 electronic energies, 0 free energies (05_freq)
  not run yet: 0; relaxed into another intermediate: 0
  energies: 02_final E0 at the 02_final geometry; 05_freq at the same geometry with the 02_final Hamiltonian (frequency.central = final)
  note: vasp.first_loop_nelm: in 22 of 22 attempts of the relaxation stages the first electronic loop ran alone before any atom moved. ...
  note: vasp.restart = carry: 11 runs started from the electronic state of the run before them, ...
  limits: Partial Hessians do not prove stability in frozen degrees of freedom. ...
  files: states.csv (each state, and why it is not valid), states.json, magnetic_moments.csv, frequencies.csv, qc.json
```

`collect` decides, structure by structure, whether an energy may be used: the files are unchanged
since the run, the relaxation converged, and the relaxed structure is still the intermediate it
was built for. It also reads the forces and the magnetic moments, and the two notes say how the
electrons of the runs started ([how a structure is computed](../science/stages.md)).
`mechanet review` lists the finished structures that `collect` did not accept, with what changed
and what to do ([Checking results](../user-guide/checking-results.md)); here there are none:

```bash
$ mechanet review
```

```text
11 finished structures: 11 accepted for their intermediate, 0 not

Cycles (2 symmetry-unique): 2 with an accepted structure for every intermediate
```

Frequencies are expensive, so they run only for the structures that matter. `select` keeps, for
each intermediate, the variants within 0.10 eV of its lowest, at most two:

```bash
$ mechanet select
```

```text
selected 7 state(s) for the later stages (thermo_selection.json); 0 node(s) wait for 02_final results, 0 have no accepted variant
```

Variants that relaxed into the same minimum are counted once. `--max-per-node 1` keeps one per
intermediate and cuts the frequency work (5 states here), and `--families aem` selects only for
the cycles of the families you name. Then run the single point and the finite-displacement
Hessian of the selected states:

```bash
$ mechanet submit --selected --through freq --execute
```

```text
submit: 7 state(s): 7 submitted; 162 displacements left
state                  status     next stage  through  job
---------------------  ---------  ----------  -------  -----
n_m0038O_d0b786__v1    submitted  04_static   freq     48211
n_m0038OH_9b2a79__v1   submitted  04_static   freq     48212
...
ref                    submitted  04_static   freq     48217
```

Each selected structure is one job, which runs `04_static` and then every displacement of
`05_freq`, two single points per frequency-active coordinate. Displacements are restartable
units, so a job stopped by the walltime loses nothing ([Frequencies](../user-guide/frequencies.md)).
[Frequencies for a few cycles only](../user-guide/recipes/few-cycles.md) shows how to choose the
cycles first.

:::{admonition} Check
:class: mn-check
The first line of `submit` counts the displacements left. When the jobs have ended, `collect`
reports one free energy per selected structure, `7 free energies (05_freq)` in the demo
([Tutorial 4, step 2](analysis.md#2-compute-the-free-energies)).
:::

## 9. Clean up

WAVECAR and CHGCAR files fill the disk, and most are needed only until the next stage has run.
`cleanup` lists those that no pending stage needs, and deletes nothing:

```bash
$ mechanet cleanup
```

```text
execute: False
skipped_running: []
total_bytes: 17664
n_files: 32
note: Dry run: nothing deleted; repeat with --execute to delete the listed files.
```

The output comes from the demo campaign of step 8, whose files are tiny stand-ins; in a real
campaign these are the largest files. `--json` lists each file with the reason it is no longer
needed, for example `05_freq is complete` for a `04_static/WAVECAR`. States with a running job
are left alone and named under `skipped_running`. Delete the files with:

```bash
$ mechanet cleanup --execute
```

:::{admonition} Check
:class: mn-check
A second dry run counts `n_files: 0`. [Cleaning up](../user-guide/cleaning-up.md) says which
files are kept and why.
:::

## What you did

- Installed MechaNet in an environment that the compute nodes see.
- Made the cluster profile `hpc` from your own job script, and read the job script it writes.
- Connected the project to the profile and assembled the POTCARs.
- Computed H2 and H2O with the slab's settings and collected them into `inputs/references.yaml`.
- Ran the pilot, then every starting structure, 20 jobs at a time.
- Followed the campaign with `mechanet status` and its page.
- Collected the relaxations, selected the variants, and ran their frequencies.
- Listed the restart files that no stage needs, and deleted them.

Next: [Tutorial 4: From energies to answers](analysis.md)
