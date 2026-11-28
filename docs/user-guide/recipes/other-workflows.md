# jobflow, AiiDA or your own script

When a workflow engine, not `mechanet submit`, should run the calculations.

MechaNet's own runner submits and continues SLURM jobs, and it is the path the documentation
follows. A workflow engine (jobflow, AiiDA, a script of your own) can drive the same stages
instead, because every step is a Python function that is safe to call again:

```python
from mechanet.runner import prepare, run_state, submission_check
from mechanet.analysis import collect

prepare("campaign")                                    # stage plans and inputs; no job is submitted
state = "campaign/states/n_m0038OOH_5560a2__v1"
run_state(state, through="loose", execute=True)        # 01_loose only
run_state(state, through="final", execute=True)        # then 02_final
run_state(state, through="freq", execute=True)         # the rest: refine/static and the displacements
collect("campaign")                                    # parse and check everything that has run
```

`run_state` runs, inside the allocation it is called in, the stages up to `through` that are
not finished yet, in order, and nothing twice: calling it again after it completed starts no
calculation. A stage interrupted by the time limit continues from its last ionic step at the
next call, and a failed one is retried only with `retry=True`
([continue or retry](../when-runs-stop.md#continue-or-retry)). It returns the state's
record (`status`: `complete`, `incomplete_time_limit`, ...), which it also writes to `run.json`.
`submission_check(state, through)` says, without running anything, whether a run of the state
would make progress (`action`: `submit`, `skip` or `complete`, with the reason). The
[locks](../../reference/stages.md#locks) keep two callers from running the same state at once.
Checks, hashes and the files in a stage folder are the same as with `mechanet submit`.

Related: [how a structure is computed](../../science/stages.md) · [stage settings and records](../../reference/stages.md)
