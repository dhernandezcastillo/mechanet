# Tutorial 4: From energies to answers

You turn a finished RuO2(110) campaign into free energies, the limiting potential of every cycle,
a free-energy profile with local magnetic moments, a ranking of every pathway, a surface Pourbaix
diagram and a report.

:::{container} mn-chips
{bdg-success}`Needs: a finished campaign, or this page's demo` {bdg-info}`You learn: thermo · show-cycle · plot-profile · pathways --rank · pourbaix · report` {bdg-light}`Result: limiting potentials, two figures and a report`
:::

The energies on this page are illustrative numbers. The output comes from the documentation's
demo: the RuO2(110) example with the adsorbate-evolution family alone (`--scope aem`:
{{ n_aem_intermediates }} intermediates and {{ n_aem_starts }} starting structures), run by a
stand-in for VASP that returns energies, vibrations and magnetic moments chosen for the example.
The commands, files and formats are real; the numbers are not chemistry, and your own campaign
gives other ones. Run each command in the project folder, once the relaxations of
[Tutorial 3](cluster.md) have finished.

## 1. Screen before the frequencies

Frequencies are expensive, so look first at what the relaxations alone say:

```bash
$ mechanet thermo --electronic-only
```

```text
CHE_screening_final_E0_plus_tabulated_adsorbate_ZPE_TS; potentials vs RHE, pH 0.0
  intermediates with an energy: 9 of 9; cycles with every energy: 4 of 4
  1.23 V (oer): lowest Gmax aem_m0038_AEM 0.540 eV; lowest eta_TD aem_m0038_AEM 0.370 V
  1.43 V (oer): lowest Gmax aem_m0038_AEM 0.170 eV; lowest eta_TD aem_m0038_AEM 0.370 V
  1.53 V (oer): lowest Gmax aem_m0038_AEM 0.070 eV; lowest eta_TD aem_m0038_AEM 0.370 V
  1.63 V (oer): lowest Gmax aem_m0038_AEM -0.030 eV; lowest eta_TD aem_m0038_AEM 0.370 V
  spin check (02_final moments): 0 of 4 cycles with moments need review; `mechanet show-cycle ID` lists the moments
  tables in campaign/analysis
```

Without frequencies, each free energy is the 02_final electronic energy plus tabulated zero-point
and entropy corrections for the atoms an intermediate adds: 0.30 eV per H and 0.05 eV per O, set
in `thermodynamics.electronic_mode_corrections`. That is enough to see which cycles matter and
which structures deserve frequencies; it is not a result to publish. The first line names the
analysis level, and `thermodynamics.json` and the report record it. The CSV tables and the profile
figure do not, so draw figures for a paper from a run with frequencies.

| Quantity | What it tells you |
|---|---|
| Limiting potential, U_L | The lowest potential at which every step of the cycle runs downhill. A chemical step does not change with the potential, so a cycle with an uphill chemical step has no U_L; `thermo` lists such cycles apart, with `largest_uphill_chemical_step_eV` in `cycles.csv` |
| eta_TD | The thermodynamic overpotential: U_L − 1.23 V for OER |
| Gmax(U) | The largest free-energy climb along the cycle at potential U, from an intermediate to any later one, so two uphill steps in a row add up. Zero or less means downhill all the way |
| Resting state | The most stable intermediate of the network at U. A cycle that never visits it starts higher; `cycles.csv` gives the difference as `resting_state_penalty_eV` |

In the demo (illustrative numbers), the hardest single step of the AEM cycle needs 0.37 eV at
1.23 V, but Gmax is 0.54 eV, because the next step climbs another 0.17 eV. At 1.63 V everything
runs downhill. [Descriptors](../science/descriptors.md) explains the four quantities.

On your own campaign, fewer intermediates may have an energy than have finished structures: an
intermediate only gets an energy from a structure that `collect` accepted for it, and on a real
surface some structures change during the relaxation (a proton moves to a neighbour, an adsorbate
leaves the metal). The output then says how many, and `mechanet review` lists them with what
changed and what to do
([Checking results](../user-guide/checking-results.md)). On a slab that holds protons shared
between two O, as some hydroxides do, a further line counts the cycles whose intermediates hold
such a proton on different O without each position having been computed for every intermediate
([shared protons](../user-guide/checking-results.md#shared-protons-tautomers)); RuO2(110) has
none.

No `WARNING` line appears, because the demo's references name their protocol (`protocol_id`). A
references file without one, or with a `provenance` flag set to `false`, adds a warning to every
analysis. `mechanet references --collect refs` writes both ([Tutorial 3, step 4](cluster.md#4-compute-the-molecular-references));
in a file you fill in yourself, describe the protocol as `protocol_id` (for example
`"PBE-D3(BJ), 500 eV, PAW PBE 54"`) and set each `provenance` flag to `true` once you have
checked it.

:::{admonition} Check
:class: mn-check
The first line names the screening level, `CHE_screening_...`; every intermediate has an energy
(`9 of 9`), every cycle is complete (`4 of 4`), and no `WARNING` line appears.
:::

## 2. Compute the free energies

Once the frequency jobs of [Tutorial 3](cluster.md#8-collect-select-frequencies) have finished,
collect them and run `thermo` again:

```bash
$ mechanet collect
```

```text
collected 11 states into .../ruo2/campaign/analysis
  valid: 11 02_final relaxations, 11 electronic energies, 7 free energies (05_freq)
  ...
```

```bash
$ mechanet thermo
```

```text
CHE_with_partial_Hessian_free_energy; potentials vs RHE, pH 0.0
  intermediates with an energy: 9 of 9; cycles with every energy: 4 of 4
  1.23 V (oer): lowest Gmax aem_m0038_AEM 0.555 eV; lowest eta_TD aem_m0038_AEM 0.363 V
  1.43 V (oer): lowest Gmax aem_m0038_AEM 0.163 eV; lowest eta_TD aem_m0038_AEM 0.363 V
  1.53 V (oer): lowest Gmax aem_m0038_AEM 0.063 eV; lowest eta_TD aem_m0038_AEM 0.363 V
  1.63 V (oer): lowest Gmax aem_m0038_AEM -0.037 eV; lowest eta_TD aem_m0038_AEM 0.363 V
  spin check (02_final moments): 0 of 4 cycles with moments need review; `mechanet show-cycle ID` lists the moments
  tables in campaign/analysis
```

The level becomes `CHE_with_partial_Hessian_free_energy`: the zero-point energy and vibrational
free energy come from your finite-displacement Hessian of the reactive region (the site atoms and
every adsorbate atom; the rest of the slab is frozen). In the demo the steps move by 0.01 to
0.02 eV (illustrative numbers): eta_TD goes from 0.370 to 0.363 V, and Gmax at 1.23 V from 0.540
to 0.555 eV. The options change the conditions, not the calculations, so try as many as you like:

| Option | Use |
|---|---|
| `--potentials 1.23,1.50,1.80` | Potentials to analyse (default: `thermodynamics.potentials_V`) |
| `--scale SHE --pH 13` | Scale and pH (default: RHE at pH 0). On the SHE scale each proton-coupled step moves by 0.059 eV per pH unit |
| `--activity Cl-=0.5` | Activity of a dissolved species, for CER |
| `--cutoff`, `--imaginary-tolerance` | Floor for soft modes (cm⁻¹); imaginary modes up to the tolerance (80 cm⁻¹) are raised to the floor and flagged, larger ones exclude the state |
| `--temperature`, `--references FILE` | Another temperature (K), or another references file to compare protocols |

Each run replaces the tables in `campaign/analysis`, which `plot-profile` and `report` read: end
with the run you want to show, or write a trial elsewhere with `--out DIR`
([Another potential, pH or temperature](../user-guide/recipes/potential-ph-temperature.md)).

:::{admonition} Check
:class: mn-check
The first line now begins with `CHE_with_partial_Hessian_free_energy`, and `collect` counts one
free energy per structure you selected for the frequencies.
:::

## 3. Look at one cycle

```bash
$ mechanet show-cycle aem_m0038_AEM
```

```text
aem_m0038_AEM: Adsorbate evolution (AEM)  [aem; oer]
  Proposed on this surface. Sources: Rossmeisl et al. 2005, 2007; Man et al. 2011; Dionigi et al. 2020; Shi et al. 2025
  sites: 38 = m0038: open site on Ru a0038 (bare)
  1. *₃₈ + H₂O → *OH₃₈ + H⁺ + e⁻     electrochemical
       ref -> n_m0038OH_9b2a79   [Refill the vacant site from water (or adsorb OH on a bare metal).]
  2. *OH₃₈ → *O₃₈ + H⁺ + e⁻          electrochemical
       n_m0038OH_9b2a79 -> n_m0038O_d0b786   [Paired proton/electron removal.]
  3. *O₃₈ + H₂O → *OOH₃₈ + H⁺ + e⁻   electrochemical
       n_m0038O_d0b786 -> n_m0038OOH_5560a2   [Water attack / hydroperoxo formation hypothesis.]
  4. *OOH₃₈ → *₃₈ + O₂ + H⁺ + e⁻     electrochemical
       n_m0038OOH_5560a2 -> ref   [O2 release with one PCET; path unverified.]
  symmetry-equivalent: aem_m0046_AEM
  local moments (muB, 02_final); spin check: consistent
                                *₃₈     *OH₃₈      *O₃₈    *OOH₃₈
    Ru a0038 (site metal)     +0.00     +0.42     +0.61     +0.28
    O m0038 (bound)               -     +0.12     +0.68     +0.06
    O d_m0038 (outer)             -         -         -     +0.03
```

A cycle ID reads family, site, route: `aem_m0038_AEM` is the adsorbate-evolution mechanism on
site m0038, and `aem_m0038_bound_OO` the same route with O₂ bound before it leaves. `show-cycle`
writes the steps as reaction equations, each marked electrochemical or chemical, and the local
moments of the structures the energies come from. `plot-profile` draws the cycle at one potential
of the last `thermo` run:

```bash
$ mechanet plot-profile aem_m0038_AEM --potential 1.23 --no-moments
```

```text
wrote .../ruo2/campaign/analysis/profile_aem_m0038_AEM_1.23V.png and .../ruo2/campaign/analysis/profile_aem_m0038_AEM_1.23V.svg
```

```{figure} ../images/profile-ruo2.png
:alt: Free-energy profile of the AEM cycle on site m0038 at 1.23 V vs RHE: five bars from the bare site to the bare site with O2 released, the lowest at *OH (−0.41 eV), the highest at *OOH (+0.15 eV), joined by dotted lines, and a vertical arrow of Gmax(U), 0.56 eV, beside *OOH. Illustrative numbers.

The AEM cycle on site m0038 at 1.23 V vs RHE, from the demo campaign (illustrative numbers).
```

Each bar is an intermediate, from the native surface back to the native surface with O₂
released. The dotted connectors only join neighbours: they are not barriers. The arrow is
Gmax(U): it spans the largest climb from one intermediate to a later one, and stands beside the
later one, here from \*OH₃₈ to \*OOH₃₈. The title repeats the potential, the largest step and
eta_TD.

Once the stages have written local moments (ISPIN = 2 with LORBIT, as in the presets),
`plot-profile` adds a panel under the profile; `--no-moments` above left it out:

```bash
$ mechanet plot-profile aem_m0038_AEM --potential 1.23
```

```text
wrote .../ruo2/campaign/analysis/profile_aem_m0038_AEM_1.23V.png and .../ruo2/campaign/analysis/profile_aem_m0038_AEM_1.23V.svg
  lower panel: local moments of the active-site atoms; spin check: consistent
```

```{figure} ../images/profile-moments-ruo2.png
:alt: The same profile with a second panel underneath: the local moments of Ru a0038, the O bound to it and the outer O of OOH at each intermediate. The Ru moment rises from 0 to 0.61 muB at *O and falls to 0.28 at *OOH; the bound O carries 0.68 muB at *O. No step is shaded. Illustrative numbers.

The AEM cycle on site m0038 at 1.23 V vs RHE with the local moments of the active-site atoms,
from the demo campaign: synthetic moments and illustrative numbers.
```

The panel follows atoms by their IDs from one intermediate to the next: the site metal, the atoms
bound at the site, and up to two other atoms whose moments change by 0.25 μB or more along the
cycle (none in the demo). In the demo's synthetic moments (illustrative numbers), the site Ru
carries 0.61 μB at \*O₃₈ and the O bound to it 0.68 μB, an oxyl-like O. The spin check shades
every step it flags; here it flags none, and the last line under the figure says why. A flagged
step compares two different magnetic solutions, so its ΔG contains that difference.

| Check | Flagged when | Shown in |
|---|---|---|
| Spin check of a cycle | Between consecutive intermediates, a moment of at least 0.5 μB changes sign, or a moment farther than 3.6 Å from every site metal changes by more than 0.5 μB | `cycles.csv` (`spin_check`), `show-cycle`, the profile, the pathway ranking, the report |
| Magnetic solutions of variants | Two accepted 02_final variants of one intermediate differ in that way | `select`, `nodes.csv` (`magnetic_solutions`), the report |

`analysis.moment_change_muB` and `analysis.moment_site_radius_A` in `project.yaml` set the two
thresholds. Every structure starts from the same MAGMOM: MechaNet reports different magnetic
solutions but does not search for them, and moments are not oxidation states
([vibrations and magnetic moments](../science/vibrations.md#magnetic-moments)).

:::{admonition} Check
:class: mn-check
`show-cycle` says `spin check: consistent` above its table of moments, and `campaign/analysis`
holds the profile as `profile_aem_m0038_AEM_1.23V.png` and `.svg`, with the moments panel under
it.
:::

## 4. Read the tables

| File in campaign/analysis | Contents |
|---|---|
| `cycles.csv` | One row per cycle and potential: U_L, eta_TD, Gmax(U), the largest step, the resting state and its penalty, the spin check, missing steps |
| `edges.csv` | One row per step and potential: the reaction, electrons transferred and ΔG |
| `nodes.csv` | One row per intermediate: the state whose energy was used and how many variants were accepted |
| `resting_states.csv` | Intermediates ranked by stability at each potential |
| `states.csv` | Every calculation: energies, residual forces, whether it is valid at each level and why not |
| `frequencies.csv`, `magnetic_moments.csv`, `cycle_moments.csv` | Every mode, with imaginary ones flagged; local moments per atom and stage; the moments that `show-cycle` and the profile show |
| `qc.json`, `network_validation.json` | Counts of valid, failed and reassigned states; checks of the network itself |
| `thermodynamics.json` | Everything above in one file, with the references, settings and warnings |

[Tables in a spreadsheet](../user-guide/recipes/spreadsheet.md) opens them in Excel or
LibreOffice.

:::{admonition} Check
:class: mn-check
`cycles.csv` has one row per cycle and potential: 16 rows in the demo, its 4 cycles at 4
potentials.
:::

## 5. Rank every pathway, not only the written ones

```bash
$ mechanet pathways --rank
```

```text
6 cycles of up to 6 steps on 2 sites: 4 of 4 curated cycles recovered, 2 discovered (1 symmetry-unique), 2 steps proposed
ranking: CHE_with_partial_Hessian_free_energy; potentials vs RHE
  oer: lowest limiting potential 1.593 V (eta_TD 0.363 V), aem_m0038_AEM, 4 steps, curated; exact over the 14 of 14 steps with energies
    lowest Gmax at 1.23 V: aem_m0038_AEM 0.555 eV; aem_m0038_bound_OO 0.555 eV; discovered_6649cbbbc3 0.555 eV
    lowest Gmax at 1.43 V: aem_m0038_AEM 0.163 eV; aem_m0038_bound_OO 0.163 eV; discovered_6649cbbbc3 0.163 eV
    lowest Gmax at 1.53 V: aem_m0038_AEM 0.063 eV; aem_m0038_bound_OO 0.063 eV; discovered_6649cbbbc3 0.063 eV
    lowest Gmax at 1.63 V: aem_m0038_AEM -0.037 eV; aem_m0038_bound_OO -0.037 eV; discovered_6649cbbbc3 -0.037 eV
files: campaign/pathways/pathways.json, campaign/pathways/pathways.csv, campaign/pathways/ranking.json
```

`pathways` treats the network as a graph, proposes the steps no family wrote, and finds the route
of lowest limiting potential over every cycle of any length that the computed steps form, not
only the cycles the families list. Here it proposed two steps and found two cycles no family
wrote, one of them unique by symmetry: `discovered_6649cbbbc3` never returns to the bare site.
Its last step, proposed by MechaNet, gives off O₂ from \*OO₃₈ while water refills the site as
\*OH₃₈; `mechanet show-cycle discovered_6649cbbbc3` prints its steps. In the demo it ties with the
AEM cycle in Gmax at every potential, and the curated AEM cycle keeps the lowest limiting
potential, 1.593 V (illustrative numbers). On a campaign with more families a discovered cycle
can win, and the line then says `discovered`. To carry a winner that no family wrote into
`thermo`, `plot-profile` and the report:

```bash
$ mechanet pathways --rank --adopt best
```

Here it prints `adopted into network.json: nothing new`, because the best cycle is a curated one.
`--electronic-only` ranks the screening energies; `--max-length` and `--max-sites` lengthen the
list of cycles (the lowest limiting potential is searched over every cycle anyway);
`--references FILE` ranks with other references ([pathway discovery](../science/pathways.md)).

:::{admonition} Check
:class: mn-check
`4 of 4 curated cycles recovered`, and the line per reaction names the cycle of lowest limiting
potential, `curated` or `discovered`.
:::

## 6. Draw the surface Pourbaix diagram

```bash
$ mechanet pourbaix --plot
```

```text
surface Pourbaix diagram (CHE_with_partial_Hessian_free_energy): pH 0 to 14, U -0.5 to 2.5 V vs SHE
  most stable terminations, share of the window:
    m0038:OOH                 46.9% (gives the product off downhill)
    native                    30.3%
    m0038:OH                  22.9%
  at pH 0: native up to 0.82 V, m0038:OH up to 1.51 V, m0038:OOH above 1.51 V (gives the product off downhill)
  at pH 7: native up to 0.41 V, m0038:OH up to 1.09 V, m0038:OOH above 1.09 V (gives the product off downhill)
  at pH 14: native up to -0.01 V, m0038:OH up to 0.68 V, m0038:OOH above 0.68 V (gives the product off downhill)
  left out: m0038:OO: bound O2 is given off downhill without electron transfer (e_91ed43e2e420, -0.111 eV at every U and pH)
    (--keep-transient shows them)
  files in .../ruo2/campaign/pourbaix: pourbaix.json, pourbaix.csv, pourbaix_1d.csv, pourbaix.png (each figure also as .svg)
```

```{figure} ../images/pourbaix-ruo2.png
:alt: Surface Pourbaix diagram from pH 0 to 14 and −0.5 to 2.5 V vs SHE with three regions separated by two parallel lines: native at the bottom, m0038:OH in the middle and m0038:OOH with a dagger at the top; dashed lines mark the O2/H2O and H+/H2 equilibria. Illustrative numbers.

The most stable computed termination of the demo campaign over pH and potential (illustrative
numbers).
```

Each region shows the most stable computed termination at that pH and potential (SHE). In the
demo the native surface holds up to 0.82 V at pH 0, OH on m0038 up to 1.51 V, and OOH above
(illustrative numbers). A dagger marks a termination that gives the product off downhill in its
region: an intermediate under turnover rather than a resting surface. Terminations that release a
bound product without any electron transfer, here bound O₂, are left out and named under the
plot; `--keep-transient` shows them. The exact transitions at pH 0, 7 and 14 go to
`pourbaix_1d.csv` (`--at-pH` changes them), the rest to `campaign/pourbaix`.

`--window 1.0:1.8` adds the candidates for a mechanism (the surfaces that are stable in that
range of potential or close to the stable one) and `--figures` draws them;
[surface first](../user-guide/surface-first.md) explains both. The diagram can only compare
terminations you computed, here the intermediates of one mechanism family. To compare other
coverages of the sites, compute them first: [Tutorial 6](surface-first.md) builds a coverage
campaign and its diagram ([surface Pourbaix diagrams](../science/pourbaix.md)).

:::{admonition} Check
:class: mn-check
`campaign/pourbaix/pourbaix.png` shows three regions, and `m0038:OO` is named under the plot as
left out.
:::

## 7. Write the report

```bash
$ mechanet report
```

```text
# RuO2_110: OER campaign

Generated by mechanet 0.2.0a1; report written 2026-11-28T11:07:04 UTC.

## Network

- 9 intermediates (5 computed, 4 symmetry images), 12 steps, 4 cycles (2 symmetry-unique)
- families: aem
- 11 starting structures
...
## Thermodynamics

Level: CHE_with_partial_Hessian_free_energy; potentials on the RHE scale; pH 0.0.

4 of 4 cycles have every energy they need.
- 1.23 V, oer: lowest Gmax aem_m0038_AEM (Adsorbate evolution (AEM), *₃₈): 0.56 eV; lowest eta_TD aem_m0038_AEM (Adsorbate evolution (AEM), *₃₈): 0.36 V
...
```

`mechanet report` prints the report and writes it to `campaign/report.md`: the network and its
cycles, the progress of the calculations, the thermodynamics, the local moments with the spin
check, the best pathways and the Pourbaix phases, with the analysis level and every warning. It
computes nothing: run it last, and again whenever more calculations finish
([writing it up](../user-guide/writing-it-up.md)).

:::{admonition} Check
:class: mn-check
`campaign/report.md` exists, and its Thermodynamics section names the level
`CHE_with_partial_Hessian_free_energy`.
:::

## 8. Check before you trust the numbers

- The level says `CHE_with_partial_Hessian_free_energy`, and no warning is left.
- `mechanet review` lists no finished structure you have not looked at: each one either gives its
  energy to its own intermediate, relaxed into another intermediate, or carries your decision and
  reason in its `review.json`. `states.csv` has the details of every state.
- `frequencies.csv` has no flagged imaginary modes on the intermediates of the limiting step.
- The cycles you report pass the spin check (`spin_check` in `cycles.csv`; `show-cycle` lists the
  moments), and no intermediate that decides the answer has variants in different magnetic
  solutions: a change of spin state can pose as a better catalyst.
- If you used `select --max-per-node 1`, a slightly higher variant may still be the better
  geometry once frequencies are in; widen `--window` for the intermediates that decide the answer.
- The computational hydrogen electrode is thermodynamics only: no kinetic barriers, and solvation
  or field effects only as far as your DFT protocol includes them
  ([limits](../science/limits.md)).

:::{admonition} Check
:class: mn-check
Every line of the list holds for the cycles you report. The demo passes them all, and its numbers
still prove nothing: they are illustrative.
:::

## What you did

- Screened the cycles with `thermo --electronic-only`, before any frequency.
- Computed free energies from your partial Hessians with `thermo`.
- Read one cycle as equations, as a free-energy profile and as local moments.
- Found the tables in `campaign/analysis`.
- Ranked every cycle that the computed steps form with `pathways --rank`.
- Drew the surface Pourbaix diagram of the computed terminations.
- Wrote the report.
- Went through the checks before trusting the numbers.

Next: [Tutorial 5: Other reactions and your own mechanisms](other-reactions.md)
