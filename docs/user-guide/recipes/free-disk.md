# Free disk space

When a campaign fills your quota: its WAVECAR and CHGCAR files are its largest files, and
most are needed only until the next stage has run.

## Steps

1. See what can go, without deleting anything:

   ```bash
   mechanet cleanup
   mechanet cleanup --json > cleanup.json    # every file, its size and why it can go
   ```

   ```text
   execute: False
   skipped_running: []
   total_bytes: ...
   n_files: ...
   note: Dry run: nothing deleted; repeat with --execute to delete the listed files.
   ```

   A file is listed only when no pending stage needs it: for example `02_final/CHGCAR` once
   `04_static` is accepted, `04_static/WAVECAR` once `05_freq` is complete. States with a
   running job are left alone and named under `skipped_running`.

2. Delete them:

   ```bash
   mechanet cleanup --execute
   ```

   Restart files are not part of the records that make a result acceptable, so deleting one
   after the stage that reads it was accepted changes no result.

3. Repeat after each wave of jobs. `--states`, `--families` and `--selected` restrict it to part
   of the campaign: `mechanet cleanup --selected --execute`.

## Variations

- The frequencies clean up after themselves: each accepted displacement loses its WAVECAR copy
  (`frequency.delete_wavecar_after_use`) and the files of `frequency.unit_prune_files` (PROCAR,
  DOSCAR, vasprun.xml, EIGENVAL, CHG, PCDAT, XDATCAR, REPORT, WAVECAR) at once
  (`frequency.prune_unit_outputs`). Both are on by default. To keep, say, vasprun.xml,
  give a shorter list in project.yaml before `generate`. `cleanup` lists any such file that was
  left behind.

## If it goes wrong

| What you see | What it means | What to do |
|---|---|---|
| A state under `skipped_running` | A job holds its lock | Run `cleanup` again once the job has ended |
| `frequency.unit_prune_files may not name ['OUTCAR']: units are verified from OUTCAR, CONTCAR, POSCAR and their records` | The list names a file the checks need | Take it out of the list |

Related: [cleaning up](../cleaning-up.md) · [frequencies](../frequencies.md#how-the-displacements-run) · [stage settings and records](../../reference/stages.md#records-in-a-stage-folder)
