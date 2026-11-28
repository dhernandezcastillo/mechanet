# Following a campaign

:::{admonition} In one paragraph
:class: mn-summary
`mechanet status` tells you at any moment what is finished, what is running and what needs you,
for every structure and every mechanism of a campaign. It reads the run records, the submission
ledger and one listing of your SLURM jobs, changes nothing, and writes `status.html`, a page you
can open in any browser.
:::

A campaign is dozens to hundreds of structures, each going through its own stages and SLURM
jobs. `mechanet status` tells you at any moment what is finished, what is running and what
needs you, for every structure and every mechanism:

```bash
mechanet status
```

It reads the run records of the campaign, the submission ledger and one `squeue` listing of
your jobs, and changes nothing. Besides a summary in the terminal, it writes
`campaign/status.html`: one self-contained file that loads nothing from the internet. Copy it
to your computer (with `scp`, for example) and open it in any browser.

![The status page of a RuO2(110) campaign: counts per group, what needs you, and a grid of sites by mechanism](../images/status-page.png)

:::{admonition} Try it
:class: tip

<a href="../status-example.html">Open an example status page</a>: a RuO2(110) campaign with
the aem and bifunctional families, caught mid-run, with made-up job states. Hover a square,
select a cell, and filter the states at the bottom.
:::

## Six groups

Each *state*, one starting structure of one intermediate with its stages, lands in exactly one
group. The group is measured against the stage the state was last submitted for
(`--through STAGE` sets another target), so a state that finished its relaxation but was
submitted for frequencies is still running or to continue.

| | Group | Meaning | What to do |
|:-:|---|---|---|
| <span class="mn-sq mn-finished" role="img" aria-label="finished">✓</span> | finished | The target stage is complete | Nothing |
| <span class="mn-sq mn-running" role="img" aria-label="running">▶</span> | running | A job is running it | Wait |
| <span class="mn-sq mn-queued" role="img" aria-label="queued">◷</span> | queued | A job waits in the queue | Wait |
| <span class="mn-sq mn-continue" role="img" aria-label="to continue">↻</span> | to&nbsp;continue | It ran part of the way: stopped at the time limit, interrupted, or only its earlier stages are done | `mechanet submit --execute` continues it |
| <span class="mn-sq mn-attention" role="img" aria-label="needs you">!</span> | needs&nbsp;you | A failed attempt, a used-up retry budget, frequencies held back by the checks of the single point, or a submission whose outcome is unknown | Read the reason under *Needs you*. After a look at its OUTCAR, `--retry` reruns a failed attempt |
| <span class="mn-sq mn-not_started" role="img" aria-label="not started"></span> | not&nbsp;started | Nothing has run yet | `mechanet submit --execute` |

A dashed square <span class="mn-sq mn-no_structure" role="img" aria-label="no structure">×</span>
marks an intermediate without a starting structure: no placement passed the clash checks
(`campaign/rejected_placements.json` says why).

Finished is not yet accepted. Once you have run `mechanet collect` (or `review` or `thermo`,
which collect too), a finished structure that `collect` did not accept for its intermediate,
because its bonds changed during the relaxation, carries a question mark
<span class="mn-sq mn-finished mn-flag" role="img" aria-label="finished, not accepted">?</span>,
and a table lists it. [Checking results](checking-results.md) explains why that happens and
what to do.

## The grid of mechanisms

Below the counts, every mechanism family of the campaign has a grid:

![The grid of the bifunctional family on the RuO2(110) example campaign: four rows of site pairs, five columns of routes, one square per structure](../images/status-grid.png)

- Each **row** is a site or a pair of sites, named in the [notation below](#reading-the-labels):
  `*₄₆ · μ₁₆` is the open Ru site m0046 with the bridging site a0016, and `*₃₈ · *₄₆` the two
  open Ru sites m0038 and m0046.
- Each **column** is one route of the family, here the direct water attack, the concerted and
  stepwise \*OOH routes, and Exner's BF-I and BF-II.
- Each **cell** is one catalytic cycle. It has one column of squares per intermediate, in the
  order of the cycle (the step that releases O₂ comes last), and one square per starting
  structure of that intermediate.
- The **fraction** counts the intermediates with at least one finished structure. A cycle
  whose fraction is full and in bold has every energy it needs; a full fraction in plain type
  is held up by a finished structure that the last collect did not accept.
- An **empty cell** means the family has no such route for these sites.

In the first row, `*₄₆ · μ₁₆`, the direct water attack is complete: each of its four
intermediates has one structure, and all four are finished (4/4, in bold). The stepwise \*OOH
route has six intermediates. Its fourth has four structures: one finished, one that needs you
and two not started, and the finished one is enough for that intermediate to count. Its sixth
has two structures running, one queued and one not started, so five of six intermediates are
done (5/6). In the second row, `*₃₈ · μ₁₉`, BF-II has a finished structure for each of its five
intermediates, but its 5/5 is not in bold: the only structure of the second intermediate
carries a question mark, because the last collect did not accept it, so the cycle is held up
([checking results](checking-results.md#on-the-status-page)).

Hover a square to see its intermediate, its state ID and its status, with the job ID and the
time left for a running job.

## One cycle

Select a cell, and the cycle opens below the grids: its title and literature, the sites, the
steps as reaction equations, and every structure of every intermediate with its status.

![An opened cycle: five steps as equations, each marked electrochemical or chemical, and the structures of each intermediate with their status](../images/status-cycle.png)

A step is *electrochemical* when an electron crosses the interface and *chemical* when none
does. `mechanet show-cycle ID` prints the same steps in the terminal. At the bottom of the
page, *Jobs* lists the campaign's SLURM jobs and *States* every state with its intermediate,
group and stage; the buttons above it show one group at a time.

## In the terminal

The summary counts the groups, the intermediates and the cycles that are complete, per family,
and lists what needs you, the finished structures that the last collect did not accept, and
the jobs of the campaign:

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

`--cycles` adds one line per symmetry-unique cycle, with one mark per intermediate (the best
status among its structures, or `?` when the last collect accepted none of them):

```text
$ mechanet status --cycles
...
Cycles (one mark per intermediate, release step last):
  aem
    *₃₈        AEM                  ✓?✓✓    4/4  aem_m0038_AEM
    *₃₈        AEM, bound O₂        ✓?✓✓✓   5/5  aem_m0038_bound_OO
  bifunctional
    *₄₆ · μ₁₆  direct water attack  ✓✓✓✓    4/4  bifunctional_m0046_a0016_direct_water_attack
    *₄₆ · μ₁₆  concerted *OOH       ✓✓✓✓✓   5/5  bifunctional_m0046_a0016_concerted
    *₄₆ · μ₁₆  stepwise *OOH        ✓✓✓✓✓▶  5/6  bifunctional_m0046_a0016_resolved
    *₃₈ · μ₁₉  BF-I                 ✓?✓▶    3/4  bifunctional_m0038_a0019_BF1
    *₃₈ · μ₁₉  BF-II                ✓?✓✓✓   5/5  bifunctional_m0038_a0019_BF2
    ...
```

`--list GROUP` prints the state IDs of one group, one per line, ready for `--states @FILE`:

```bash
mechanet status --list todo > todo.txt          # to continue and not started
mechanet submit --states @todo.txt --execute
```

The groups are `finished`, `running`, `queued`, `continue`, `attention` (needs you) and
`not-started`, and two combinations: `active` (running and queued) and `todo` (to continue and
not started).

| Option | Use |
|---|---|
| `--through STAGE` | Measure every state against this stage, also those never submitted for it: with `--through freq` every relaxed structure counts as to continue, and the summary says how many were never sent that far. Without it, each state is measured against the stage it was submitted for |
| `--cycles` | Every symmetry-unique cycle, one mark per intermediate |
| `--list GROUP` | The state IDs of one group |
| `--no-slurm` | Do not call `squeue`, on a machine without SLURM; submitted jobs then count as queued |
| `--no-html` | Do not write `status.html` |

Terminals that cannot show the marks and subscripts get an ASCII form (`#` finished, `>`
running, `q` queued, `~` to continue, `!` needs you, `.` not started).

## Reading the labels

Intermediates, sites and steps are written the same way in `status`, `show-cycle`, the
report and the free-energy profiles:

| Label | Meaning |
|---|---|
| `*₃₈` | The bare metal of site m0038: `*` marks a terminal site (a terminal ligand or an open metal site), the subscript is the site number |
| `*OH₃₈`, `*O₃₈`, `*OOH₃₈` | OH, O or OOH on that metal |
| `*(H₂O)₃₈` | Water bound to it; formulas with digits are bracketed |
| `μ-O₁₆` | The bridging O of site a0016: `μ-` marks a bridging site |
| `μ-OH₁₆` | That bridge protonated |
| `μ-□₁₆` | The bridge with its O removed: a vacancy |
| `μ₃-O₇₀` | The O of site a0070, shared by three metals |
| `*O₄₆ · μ-OH₁₆` | One intermediate with two sites changed; `·` separates the sites |
| `μ-O₁₆–μ-O₁₉` | Two O coupled into an O–O bond |
| `*₄₆ · μ₁₆` | In a grid row: the sites themselves, without their occupants |

The site number is the number of the site's atom (a0016 → 16) or, for an open metal site, of
its metal (m0038 → 38). Steps are equations such as `*O₃₈ + H₂O → *OOH₃₈ + H⁺ + e⁻`, and every
cycle is listed with the step that releases the product (O₂, or Cl₂ for CER) last. In ASCII,
`*OOH₄₆ · μ-O₁₆` becomes `*OOH46 & mu-O16`.

## How status decides

`mechanet status` reads every state's `attempt.json` and `run.json`, `submissions.json`, and
one `squeue --user` listing (with `%Z`, the job's working directory: a job running in a state
folder counts even when the ledger does not know it, as for jobs submitted by hand). It
changes nothing in the campaign except writing `status.html`.

A state's target stage is `--through STAGE` when given, else the target of a running refill,
else the stage its last submission asked for, else 02_final. A job counts for a state when the
ledger records it or when it runs in the state's folder, so jobs you submitted by hand count
too. Without SLURM
(`--no-slurm`, or `squeue` not found), a submission in the ledger with nothing run yet counts
as queued, and an attempt recorded as running counts as running.

When the campaign has been collected (`analysis/states.json`), `status` also reads that
collect's verdicts: a finished structure that was not accepted for its own node is listed and
marked (`?`), and a complete cycle with an intermediate that has no accepted structure is
counted as held up. A structure whose run or `review.json` changed after that collect is not
judged until the next one. `mechanet review` gives the details and records decisions.
