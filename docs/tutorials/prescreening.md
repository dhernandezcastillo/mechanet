# Tutorial 7: Pre-screening with an ML potential

You relax the eight starting structures of a small Pt(111) campaign with a fast potential, read what `mechanet prescreen` checked and which starts it suggests for DFT, and hand that list to `mechanet submit`.

:::{container} mn-chips
{bdg-success}`Needs: any computer, no model download` {bdg-info}`You learn: prescreen · --window · submit --states @FILE` {bdg-light}`Result: a list of starts for DFT, with a reason for each`
:::

## 1. Build a small campaign

The prescreen works on the starting structures of a campaign. Oxygen evolution on Pt(111) with the adsorbate-evolution scope alone (`aem`) gives a small one.

```bash
$ mkdir prescreen-tutorial && cd prescreen-tutorial
$ mechanet examples Pt_111
$ mechanet init Pt_111.vasp pt --scope aem --yes
$ cd pt
$ mechanet generate
```

```text
campaign: .../prescreen-tutorial/pt/campaign
  candidate nodes: 37
  computed nodes: 5
  symmetry equivalent nodes: 32
  unique initial structures: 8
  proposed edges: 54
  complete stoichiometric cycles: 18
  symmetry unique cycles: 2
  WARNING: No cluster profile in project.yaml: set `cluster:` and run ...
```

`init` first reports what it found in the slab ([tutorial 1](first-network.md) explains it). The nine top sites of Pt(111) are equivalent, so only five intermediates are computed: the bare surface, and \*OH, \*O, \*OO and \*OOH on one Pt.

:::{admonition} Check
:class: mn-check
`unique initial structures: 8`. The warning is expected: this tutorial submits nothing.
:::

## 2. Look at the starts

```bash
$ mechanet list
```

```text
id                     family     site           atoms  frequency_dof  displacements
---------------------  ---------  -------------  -----  -------------  -------------
n_m0010O_e133e1__v1    aem        m0010          37     3              6
n_m0010OH_275b44__v1   aem        m0010          38     6              12
n_m0010OO_8ac6d0__v1   aem        m0010          38     6              12
n_m0010OO_8ac6d0__v2   aem        m0010          38     6              12
n_m0010OO_8ac6d0__v3   aem        m0010          38     6              12
n_m0010OOH_7cefdf__v1  aem        m0010          39     9              18
n_m0010OOH_7cefdf__v2  aem        m0010          39     9              18
ref                    reference  whole_surface  36     0              0
```

Each row is one starting structure, a *state*. Its ID names the intermediate and, after `__v`, the start: \*OO has three (two end-on, one side-on) and \*OOH two orientations. Without a prescreen, DFT relaxes all eight.

:::{admonition} Check
:class: mn-check
Eight rows; `ref` is the bare slab.
:::

## 3. Choose a calculator

Near its end, `mechanet plugins` lists the calculators that `prescreen` can use.

```bash
$ mechanet plugins
```

```text
...
Calculators (mechanet prescreen --calculator NAME; relaxes: the settings it recommends):
name      origin   relaxes                              description
--------  -------  -----------------------------------  ----------------------------------------...
emt       builtin  -                                    ASE's effective-medium toy potential (Al Cu Ag Au Ni Pd Pt with H C N O): for tests, not for chemistry
mace-mp   builtin  -                                    MACE-MP foundation potential (needs mace-torch); ...
mace-mh1  builtin  FIRE, 0.03 eV/A, at most 1500 steps  MACE-MH-1, head omat_pbe, float64 (needs mace-torch>=0.3.15); ...
uma       builtin  FIRE, 0.03 eV/A, at most 1500 steps  UMA through fairchem (needs fairchem-core>=2.24 and access to the gated weights): ...
sevennet  builtin  FIRE, 0.03 eV/A, at most 1500 steps  SevenNet-Omni (needs sevenn>=0.13), modal oc22 (oxide slabs with adsorbates); ...
...
```

`mace-mh1`, `uma` and `sevennet` are machine-learned potentials trained on surfaces with adsorbates. Each needs its own Python package and a model file of 59 MB to 2.3 GB. `emt` is ASE's effective-medium potential. It comes with ASE, which MechaNet installs, needs no model file, and knows Pt, O and H.

EMT is a toy potential: ASE's own description says that H, C, N and O are not well described by it. It is fine for learning the commands, as here. Real work uses one of the ML potentials: [Pre-screening the starts](../user-guide/prescreening.md#calculators) compares them, and [Model files without internet](../user-guide/recipes/model-files.md) gets their files in place.

:::{admonition} Check
:class: mn-check
`emt` is listed with `-` under `relaxes`: it recommends no settings, so MechaNet's defaults apply (BFGS, 0.05 eV/Å, at most 300 steps).
:::

## 4. Run the prescreen

```bash
$ mechanet prescreen --calculator emt
```

```text
[1/8] n_m0010OH_275b44__v1: kept its intermediate 5.9323 eV, 12 steps
[2/8] n_m0010OOH_7cefdf__v1: changed bonds (would need review) 5.5945 eV, 75 steps
[3/8] n_m0010OOH_7cefdf__v2: changed bonds (would need review) 5.5100 eV, 86 steps
[4/8] n_m0010OO_8ac6d0__v1: changed bonds (would need review) 5.5065 eV, 63 steps
[5/8] n_m0010OO_8ac6d0__v2: changed bonds (would need review) 5.5065 eV, 63 steps
[6/8] n_m0010OO_8ac6d0__v3: changed bonds (would need review) 5.5366 eV, 23 steps
[7/8] n_m0010O_e133e1__v1: kept its intermediate 5.7384 eV, 10 steps
[8/8] ref: kept its intermediate 5.6960 eV, 3 steps
prescreen of 8 starts with emt (ase.calculators.emt.EMT, ase 3.29.0): BFGS to 0.05 eV/A, at most 300 steps
  kept its intermediate              3
  changed bonds (would need review)  5
suggested for DFT: 8 of 8 starts: 3 kept their intermediate, 5 changed by the calculator (DFT decides)
  to compute only these: mechanet submit --states @campaign/prescreen/suggested_states.txt
changed by the calculator, kept for DFT:
  n_m0010OOH_7cefdf__v1 (*OOH₁₀): changed bonds (would need review): H p_m0010 is no longer bonded to O d_m0010; the O d_m0010–O m0010 bond broke; O d_m0010 is now bound to Pt a0011; a bond between the metal and an adsorbate or ligand changed
  n_m0010OOH_7cefdf__v2 (*OOH₁₀): changed bonds (would need review): H p_m0010 is no longer bonded to O d_m0010; the O d_m0010–O m0010 bond broke; outside the site model: p_m0010 is not bonded to any oxygen
  n_m0010OO_8ac6d0__v1 (*OO₁₀): changed bonds (would need review): the O d_m0010–O m0010 bond broke; outside the site model: adsorbate atom d_m0010 is not bonded to a reactive site (released or migrated)
  ...
intermediates no start kept with the calculator (all their starts are suggested):
  *OOH₁₀: 2 changed bonds (would need review)
  *OO₁₀: 3 changed bonds (would need review)
warning: EMT is a toy potential: use it to test the workflow, not to choose structures
details: campaign/prescreen/prescreen.json
```

Each start is relaxed at fixed cell, moving only the atoms that its DFT relaxation will move. The relaxed structure then goes through the bond checks that `mechanet collect` applies to a DFT result. One progress line per start gives its outcome, its energy and the optimizer steps; the summary follows. Its first line records the settings. With an ML preset, it would end with `(optimizer, force criterion and step limit as the calculator recommends)`.

Three starts kept their intermediate: the bare slab, \*O and \*OH. The five \*OO and \*OOH starts changed: EMT broke every O–O bond, and the O–H bond of \*OOH. The atom names come from the site: `m0010` is the O bound to the Pt of site m0010, `d_m0010` the O bonded to it, and `p_m0010` the H on that O.

A change is the potential's view, not a result. Every changed start therefore stays in the list: the potential can be wrong either way, and a change that DFT confirms is how MechaNet finds intermediates the network did not list ([a new intermediate](../user-guide/checking-results.md#a-new-intermediate)). An intermediate that no start kept, here \*OO and \*OOH, keeps all its starts: dropping them would remove every mechanism through it.

:::{admonition} Check
:class: mn-check
3 kept, 5 changed, and a new folder `campaign/prescreen/`: one subfolder per start, with its relaxed `CONTCAR` and its `result.json`, and the files `prescreen.json`, `prescreen.csv` and `suggested_states.txt`.
:::

## 5. Read the suggestion

```bash
$ cat campaign/prescreen/suggested_states.txt
```

```text
n_m0010OH_275b44__v1
n_m0010OOH_7cefdf__v1
n_m0010OOH_7cefdf__v2
n_m0010OO_8ac6d0__v1
n_m0010OO_8ac6d0__v2
n_m0010OO_8ac6d0__v3
n_m0010O_e133e1__v1
ref
```

The prescreen only removes redundancy, and only among the starts that kept their intermediate. It ranks them by energy and leaves a start out when

- it relaxed into the same structure as a lower start, directly or after a rotation or mirror of the slab;
- it lies more than `--window` (0.20 eV) above the lowest;
- it is beyond the `--max-per-node` (3) lowest.

A start of a kind that no suggested start has, such as one bound side-on or one whose H is free of hydrogen bonds, stays whatever its energy. Each start left out appears in the summary under `left out as redundant:`, with its reason. Here every intermediate that held had a single start, so nothing is left out: 8 of 8. The savings come from copies and higher-energy starts of intermediates that held, never from what the potential changed.

The energies only rank starts of one intermediate, which have the same atoms: they never enter reaction energies. `prescreen.csv` has one row per start, with its `outcome`, `energy_eV`, `relative_eV`, `suggested` and `why_not`, and opens in any spreadsheet. [What it suggests](../user-guide/prescreening.md#what-it-suggests) gives every rule.

:::{admonition} Check
:class: mn-check
Eight state IDs, one per line. Nothing in the campaign changed: the starts, the network and the DFT inputs are as `generate` wrote them.
:::

## 6. Change the rules without relaxing again

```bash
$ mechanet prescreen --calculator emt --window 0.1 --max-per-node 1
```

```text
[1/8] n_m0010OH_275b44__v1: kept its intermediate 5.9323 eV, 12 steps (reused)
...
[8/8] ref: kept its intermediate 5.6960 eV, 3 steps (reused)
prescreen of 8 starts with emt (ase.calculators.emt.EMT, ase 3.29.0): BFGS to 0.05 eV/A, at most 300 steps
  kept its intermediate              3
  changed bonds (would need review)  5
  (8 reused from an earlier run with the same calculator; --redo relaxes again)
suggested for DFT: 8 of 8 starts: 3 kept their intermediate, 5 changed by the calculator (DFT decides)
...
```

A start whose POSCAR, calculator and relaxation settings are unchanged is not relaxed again, so a new window or cap only recomputes the suggestion. Another calculator, option, force criterion or step limit relaxes the starts again, and `--redo` forces it.

:::{admonition} Check
:class: mn-check
Every progress line ends with `(reused)`. The suggestion is the same, since no intermediate had a second start to drop.
:::

## 7. Hand the list to submit

```bash
$ mechanet submit --states @campaign/prescreen/suggested_states.txt
```

```text
ERROR: This campaign has no cluster profile (scheduler.sbatch in config.json): import a working VASP job script with `mechanet cluster import JOB_SCRIPT --name NAME`, then apply it to this campaign with `mechanet cluster use NAME` (and set `cluster: NAME` in project.yaml for future campaigns)
```

The `@` tells `--states` to read the state IDs from a file. `submit` needs a cluster profile, which this campaign does not have. With the profile `hpc` of [tutorial 3](cluster.md), applied with `mechanet cluster use hpc`, the same command previews the jobs:

```text
preview: 8 state(s): 8 dry_run
state                  status   next stage  through
---------------------  -------  ----------  -------
n_m0010O_e133e1__v1    dry_run  01_loose    final
n_m0010OH_275b44__v1   dry_run  01_loose    final
...
ref                    dry_run  01_loose    final
Preview only: add --execute to submit.
```

Without `--states`, `submit` runs every start, as before: the prescreen is advice, and the decision stays yours.

:::{admonition} Check
:class: mn-check
Without a profile, the error above. With a profile, `Preview only: add --execute to submit.` Nothing is submitted without `--execute`.
:::

## What you did

- Built a Pt(111) campaign of eight starts with the `aem` scope.
- Listed the starts and saw which intermediate each belongs to.
- Chose EMT, a toy potential that needs no model file.
- Relaxed every start and read its outcome: three kept their intermediate, five changed.
- Read the suggestion, and the rules by which a start is left out.
- Changed the window and the cap without relaxing again.
- Handed the suggestion to `submit`, as a preview.

For your own campaigns, replace `emt` by one of the ML potentials, each installed in its own environment with its model file. `mechanet models mace-mh1` says whether the file is in place, and `mechanet prescreen --calculator mace-mh1` then relaxes with FIRE to 0.03 eV/Å in at most 1500 steps. [Pre-screening the starts](../user-guide/prescreening.md) helps you choose a potential; [Model files without internet](../user-guide/recipes/model-files.md) puts its file on an HPC system.

Next: [Tutorial 8: Write a reaction plugin](plugin.md)
