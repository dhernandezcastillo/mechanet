# Tutorial 6: Surface first

You compute twelve terminations of RuO2(110), read from their surface Pourbaix diagram which of them may be the surface during oxygen evolution, and build the mechanism on the most stable one.

:::{container} mn-chips
{bdg-success}`Needs: an HPC system with SLURM and VASP, as in tutorial 3` {bdg-info}`You learn: generate --coverage · pourbaix --window · select --candidates · generate --on` {bdg-light}`Result: candidate surfaces, and a mechanism campaign on one of them`
:::

The energies on this page are illustrative numbers. The output was made by MechaNet with a stand-in for VASP that returns energies chosen for the example: the commands, files and formats are real, the numbers are not chemistry, and your own run gives other potentials. [Surface first](../user-guide/surface-first.md) in the user guide explains every option, and [Coverage and candidate surfaces](../science/coverage.md) explains the method.

## 1. Start a project with a small mechanism

The mechanism comes last, but you name it now. The adsorbate evolution alone (`aem`) keeps it small. `hpc` is the cluster profile you made in [tutorial 3](cluster.md).

```bash
$ mkdir surface-tutorial && cd surface-tutorial
$ mechanet examples RuO2_110
$ mechanet init RuO2_110.vasp ruo2 --scope aem --cluster hpc --yes
$ cd ruo2
```

```text
RuO2_110.vasp: O32 Ru16 (48 atoms)
  ...
  proposed reactive sites (4): 2x bridge O, 2x open_metal empty
       a0016  bridge     native O
       a0019  bridge     native O
       m0038  open_metal native empty on a0038
       m0046  open_metal native empty on a0046
  ...
wrote ruo2/project.yaml (4 sites; families: aem; protocol: preset pbe-d3 (review inputs/INCAR_*); cluster: hpc)
...
```

:::{admonition} Check
:class: mn-check
Four sites: the two bridging O, a0016 and a0019, and the two open Ru sites, m0038 and m0046, which start empty. Run every command from here on in the folder `ruo2`.
:::

## 2. Choose the adsorbates to try, and count the surfaces

Open `project.yaml` and add a `coverage` block under `scope`:

```yaml
scope:
  families: [aem]
  pair_max_distance_A: 3.3
  coverage:
    states:
      bridge: [O, OH]              # each bridging O as it is, or with an H
      open_metal: [empty, O, OH]   # each open Ru empty, with an O, or with an OH
```

Each site is tried in the states listed for its kind. Without a `max_changed_sites` line, MechaNet builds the surfaces that differ from the slab file at one or two sites; `max_changed_sites: null` builds every combination. Count before you build:

```bash
$ mechanet generate --coverage --count
```

```text
coverage: 20 surfaces on 4 sites, 12 distinct after symmetry (bridge: O, OH; open_metal: O, OH, empty; up to 2 sites changed at once)
  nothing built (--count)
```

The first number counts every combination, the slab as given included. The second leaves out the surfaces that a shift of the slab by a lattice vector turns into another one: they are the same calculation, so only one of them is built.

:::{admonition} Check
:class: mn-check
20 surfaces, 12 distinct. If `mechanet` reports an error in `project.yaml` instead, compare the indentation of your block with the one above.
:::

## 3. Build the coverage campaign

```bash
$ mechanet generate --coverage
```

```text
coverage: 20 surfaces on 4 sites, 12 distinct after symmetry (bridge: O, OH; open_metal: O, OH, empty; up to 2 sites changed at once)
campaign: .../ruo2/coverage
  coverage: 20 surfaces on 4 sites, 12 distinct after symmetry (bridge: O, OH; open_metal: O, OH, empty; up to 2 sites changed at once)
  candidate nodes: 20
  computed nodes: 12
  symmetry equivalent nodes: 8
  unique initial structures: 13
  proposed edges: 0
  complete stoichiometric cycles: 0
  symmetry unique cycles: 0
```

The coverage campaign goes to `ruo2/coverage`, next to `ruo2/campaign`, where `mechanet generate` puts the mechanism. It holds surfaces only, with no steps and no cycles. The twelve surfaces have thirteen starting structures: the surface with O on one Ru and OH on the other gets two, with the H of the OH turned two ways.

:::{admonition} Check
:class: mn-check
A new folder `coverage`, with 13 starting structures in `coverage/states`, and `proposed edges: 0`.
:::

## 4. Relax the surfaces

The coverage campaign runs like any other campaign: give its folder to `submit`.

```bash
$ mechanet submit coverage --execute
```

```text
submit: 13 state(s): 13 submitted
state                         status     next stage  through  job
----------------------------  ---------  ----------  -------  -----
n_0016OH_0019OH_0ba001__v1    submitted  01_loose    final    48237
n_0016OH_d3905d__v1           submitted  01_loose    final    48238
...
ref                           submitted  01_loose    final    48249
```

Each surface is relaxed in two stages, 01_loose and 02_final; no frequencies yet. Follow the jobs with `mechanet status coverage`. When every job has ended, check what the relaxations gave:

```bash
$ mechanet status coverage
```

```text
RuO2_110: 13 states, target 02_final (as last submitted)
SLURM: 0 job(s) of this campaign (0 running, 0 queued)

  ✓ finished 13   ▶ running 0   ◷ queued 0
  ↻ to continue 0   ! needs you 0   ⋅ not started 0
...
```

```bash
$ mechanet review coverage
```

```text
13 finished structures: 13 accepted for their intermediate, 0 not
...
```

With adsorbates next to each other, an H can move to a neighbouring O, or a water can form, during the relaxation. The structure is then another surface, and `review` names it: [structures that change during relaxation](../user-guide/surface-first.md#structures-that-change-during-relaxation) says how MechaNet counts it.

:::{admonition} Check
:class: mn-check
`finished 13` and `13 accepted for their intermediate, 0 not`.
:::

## 5. Read the diagram and list the candidates

Ask for the surface Pourbaix diagram, and for the candidates between 1.0 and 1.8 V, the potentials of oxygen evolution:

```bash
$ mechanet pourbaix coverage --screening --scale RHE --window 1.0:1.8 --figures
```

```text
surface Pourbaix diagram (CHE_screening_final_E0_plus_tabulated_adsorbate_ZPE_TS): pH 0 to 14, U -0.5 to 2.5 V vs RHE
  most stable terminations, share of the window:
    m0038:O m0046:O           35.0%
    a0016:OH a0019:OH         31.7%
    m0038:OH m0046:OH         17.5%
    native                     7.5%
    m0038:O m0046:OH           5.0%
    a0016:OH                   3.3%
  at pH 0: a0016:OH a0019:OH up to 0.45 V, a0016:OH up to 0.55 V, native up to 0.78 V, m0038:OH m0046:OH up to 1.30 V, m0038:O m0046:OH up to 1.45 V, m0038:O m0046:O above 1.45 V
  ...
  candidates between 1 and 1.8 V vs RHE at pH 0 (stable there, or within 0.2 eV of the stable surface):
     1  terminal 2 OH | bridge 2 O       n_m0038OH_m0046OH_69d918  stable 0.78 to 1.30 V, ahead by at most 0.28 eV  [no free energy yet]
     2  terminal 1 O, 1 OH | bridge 2 O  n_m0038O_m0046OH_b61ae9   stable 1.30 to 1.45 V, ahead by at most 0.07 eV  [no free energy yet]
     3  terminal 2 O | bridge 2 O        n_m0038O_m0046O_45a0e8    stable above 1.45 V, ahead by at most 0.35 eV  [no free energy yet]
    (candidates.csv; `mechanet select --candidates` sends them to the frequency stage, `mechanet generate --on ID` builds the mechanism on one)
  files in .../ruo2/coverage/pourbaix: pourbaix.json, pourbaix.csv, pourbaix_1d.csv, candidates.csv, compositions.csv, pourbaix_lines.png, pourbaix_hull.png, pourbaix_margins.png, pourbaix_isomers.png, pourbaix_levels.png (each figure also as .svg)
```

- `--screening` uses the energy of each relaxed surface plus a tabulated zero-point and entropy term for every atom it has more than the slab file: 0.30 eV per H and 0.05 eV per O. It needs no frequencies, so it is available as soon as the surfaces are relaxed.
- `--scale RHE` gives potentials against the reversible hydrogen electrode. These surfaces differ only by protons and electrons, so on that scale they change at the same potential at every pH, and the lines for pH 0, 7 and 14 are the same.
- The line `at pH 0` reads from low to high potential: both bridging O carry an H up to 0.45 V and one of them up to 0.55 V; the slab as given (`native`) is the most stable surface up to 0.78 V; then each open Ru holds an OH, and the two OH become O at 1.30 and 1.45 V.
- A candidate is a surface that is the most stable one somewhere in the window, or comes within the margin (0.2 eV) of the most stable one. *Ahead by at most* says by how much it beats its closest competitor. Candidate 2 leads by 0.07 eV only: a difference this method cannot resolve, which is why the candidates are a list and not a single surface.

`--figures` draws five figures next to the tables. The first one shows the same results along the potential:

```{figure} ../images/surface-lines.png
:alt: Three parts over the potential, from 0.6 to 2.2 V vs RHE. Top, a band coloured by the most stable surface, changing at 0.78, 1.30 and 1.45 V. Middle, the formation free energy of every surface as a straight line. Bottom, how far each surface lies above the most stable one, with the margin of 0.2 eV as a line; the window from 1.0 to 1.8 V is shaded.

The most stable surface along the potential (top), the formation free energy of every surface (middle) and how far each lies above the most stable one (bottom), at pH 0 (illustrative numbers).
```

A surface is the most stable where its curve in the bottom panel touches zero; [the figures](../user-guide/surface-first.md#the-figures) explains the other four.

:::{admonition} Check
:class: mn-check
Three candidates, and `candidates.csv` in `coverage/pourbaix`.
:::

## 6. Send the candidates to the frequencies

The screening level ranks surfaces that lie far apart correctly, and can swap two that lie close. Frequencies settle it, for the candidates only:

```bash
$ mechanet select coverage --candidates
```

```text
selected 5 state(s) for the later stages (thermo_selection.json); 0 node(s) wait for 02_final results, 0 have no accepted variant
  with the reference surface (ref): every formation energy is counted from it, so its free energy is needed too
```

The five are the four starting structures of the three candidates, and the slab as given (`ref`). Every formation energy is counted from the slab as given, so it needs a free energy too, although it is no candidate. Then run the frequencies and draw the diagram again, now with free energies (leave out `--screening`):

```bash
$ mechanet submit coverage --selected --through freq --execute
$ mechanet pourbaix coverage --scale RHE --window 1.0:1.8 --figures
```

[Two levels, and frequencies for the candidates only](../user-guide/surface-first.md#two-levels-and-frequencies-for-the-candidates-only) explains both levels. This tutorial goes on without waiting for the frequencies.

:::{admonition} Check
:class: mn-check
`selected 5 state(s)`, and the line that adds the reference surface.
:::

## 7. Build the mechanism on a candidate

Take the ID of candidate 1, the surface with an OH on each open Ru:

```bash
$ mechanet generate --on n_m0038OH_m0046OH_69d918
```

```text
campaign: .../ruo2/on_n_m0038OH_m0046OH_69d918
  on the surface n_m0038OH_m0046OH_69d918: terminal 2 OH | bridge 2 O (n_m0038OH_m0046OH_69d918)
  5 finished calculations of 4 intermediates copied from .../ruo2/coverage; 2 new intermediates start from the relaxed surface (n_m0038OH_m0046OH_69d918__v1)
  candidate nodes: 10
  computed nodes: 6
  symmetry equivalent nodes: 4
  unique initial structures: 13
  proposed edges: 12
  complete stoichiometric cycles: 4
  symmetry unique cycles: 2
  2 starts point at a neighbour that no other start of the intermediate donates a hydrogen bond to (hbond_acceptor_variants: 2); 3 neighbours within reach got no start of their own (build_report.json: start_kinds)
```

The mechanism campaign goes to `ruo2/on_n_m0038OH_m0046OH_69d918`. The adsorbate evolution is written on the surface you picked: on one Ru the cycle runs through empty, OH, O, OOH and OO, while the other Ru keeps its OH.

- **Nothing is computed twice.** Four intermediates of the cycle are surfaces of the coverage campaign: the picked surface itself, the slab as given, OH on one Ru only, and O next to OH (with its two starts). Their five finished calculations are copied, and the coverage campaign is only read.
- **The new intermediates start from the relaxed surface.** \*OOH and \*OO next to the OH are built on the relaxed structure of the picked surface, so every other atom sits where it relaxed.
- **One zero of energy.** The slab as given stays the reference, so the formation energies of this campaign and of the coverage campaign are on one scale.

:::{admonition} Check
:class: mn-check
A new folder `on_n_m0038OH_m0046OH_69d918`, `5 finished calculations of 4 intermediates copied`, and `complete stoichiometric cycles: 4`.
:::

This campaign runs and is analysed like any other ([tutorial 3](cluster.md), [tutorial 4](analysis.md)): `mechanet submit on_n_m0038OH_m0046OH_69d918 --execute`, then `thermo` and `pathways` on that folder. Repeat `--on` for the other candidates: each gets a campaign of its own, and since all count from the same slab, their limiting potentials can be compared.

## What you did

- Started a project whose mechanism is the adsorbate evolution alone.
- Listed the states to try on each kind of site, and counted the surfaces before building them.
- Built the coverage campaign: 12 distinct surfaces with 13 starting structures.
- Relaxed them on the HPC system, and checked that every structure kept its surface.
- Drew the surface Pourbaix diagram and read the three candidates between 1.0 and 1.8 V.
- Sent the candidates, and the slab they are counted from, on to the frequencies.
- Built the mechanism on the most stable candidate, reusing five finished calculations.

Next: [Tutorial 7: Pre-screening with an ML potential](prescreening.md)
