# Retry a failed structure

When `mechanet status` lists a structure under *Needs you* with "use --retry", or `submit`
reports it as `skipped_needs_retry`.

*Failed* means that VASP finished but its result cannot be used: the electronic loop did not
converge, a relaxation missed its force criterion, VASP stopped on a fatal error, a restart file
was not read, or the launcher returned an error. MechaNet never retries such a run by itself.

## Steps

1. Find the reason:

   ```bash
   mechanet status
   ```

   ```text
   Needs you:
     n_m0038OH_9b2a79__v2  02_final failed: Final geometry did not reach its ionic convergence criterion; use --retry
   ```

2. Look at the stage folder, here `campaign/states/n_m0038OH_9b2a79__v2/02_final/`: the end of
   `OUTCAR` for VASP's warnings and errors, `OSZICAR` for the energy of each ionic step and the
   electronic steps each took. A relaxation still going down when NSW ran out can finish in a
   retry; an electronic loop that oscillates fails again.

3. Retry it:

   ```bash
   mechanet submit --states n_m0038OH_9b2a79__v2 --retry --execute
   ```

   The failed attempt moves to `02_final/previous_attempts/`. A relaxation goes on from its last
   geometry when its last electronic loop converged, else from where it started. Settings never
   change, and `vasp.max_attempts` (2: the first run and one retry) limits the attempts per
   stage. The refill never retries: you do.

## Variations

- **The first electronic loop**, with `vasp.first_loop_nelm`: `The first electronic loop, run
  alone at the starting geometry, did not converge in 200 steps (vasp.first_loop_nelm)`. No atom
  was moved. Look at `<stage>/first_loop/OSZICAR`. If the energy was still settling, raise
  `"first_loop_nelm"` in the `vasp` section of `campaign/config.json`, for example to 400, and
  retry as in step 3. If it oscillates, more steps will not help: other starting moments, ALGO
  or mixing need new INCAR templates and a new campaign.
- A failed displacement of `05_freq` is retried the same way, with `--through freq`; the other
  displacements go on.

## If it goes wrong

| What you see | What it means | What to do |
|---|---|---|
| `02_final: all vasp.max_attempts=2 attempts used` (`skipped_exhausted`) | Both attempts failed | Another try needs another protocol: new INCAR templates, a new campaign |
| `VASP did not start (launcher returned 1, no OUTCAR); inspect stderr.log` in `attempt.json` | Not a failure: VASP never ran | Fix the modules or the VASP command; the next `submit` starts it without `--retry` |

Related: [when runs stop](../when-runs-stop.md#continue-or-retry) · [the first electronic loop](../../science/stages.md#the-first-electronic-loop) · [messages](../../reference/messages.md)
