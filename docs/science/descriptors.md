# Descriptors: limiting potential, Gmax(U), resting states

:::{admonition} In one paragraph
:class: mn-summary
From the free energies of a cycle at each potential MechaNet computes the numbers that rank it: the
largest step, the limiting potential and the overpotential, Gmax(U), and the resting state of the
network. A chemical step must run downhill at every potential, so a cycle with an uphill chemical
step has no limiting potential and is reported apart. Before the frequencies exist, a screening
level estimates the same numbers from tabulated corrections.
:::

```{figure} ../images/profile-ruo2.png
:alt: Free-energy profile of the adsorbate-evolution cycle at 1.23 V vs RHE, with illustrative numbers

A free-energy profile as `mechanet plot-profile` draws it; the double arrow is Gmax(U), the largest climb between two intermediates of the cycle (illustrative numbers).
```

For every complete cycle at each potential U, rotated into the turnover convention (a
released product's step last, so the cycle starts right after the release; a consumed
reactant's step first, as for O2 in ORR):

* `largest_step_deltaG_eV`: the largest single-step ΔG(U), the classic limiting step;
* `limiting_potential_V` U_L: the potential closest to equilibrium at which every step runs
  downhill. A step in the reaction's direction (n electrons released in an anodic reaction,
  taken up in a cathodic one) is downhill beyond ΔG(0)/n; a step against it (a family's
  back-step, or one proposed with `pathways --allow-reverse`) only on the near side of its
  own threshold; a chemical step must be downhill at every potential. U_L is None when a
  chemical step is uphill or when no potential satisfies both kinds of step. A cycle of the
  first kind is not ranked by η_TD, and is reported: `largest_uphill_chemical_step_eV` and
  `limiting_potential_of_electron_steps_V` say how far uphill its chemical step is and what
  its electron steps alone would need (`thermo` prints the best such cycle; whether a few
  hundredths of an eV uphill is within the accuracy of the calculation is for you to judge);
  `downhill_potential_range_V` gives the window. η_TD = U_L − U_eq (anodic) or U_eq − U_L
  (cathodic), with U_eq from the references (1.23 V with the 4.92 eV convention);
* `Gmax_U_eV`: Exner's Gmax(U), the largest span G_j − G_i over ordered pairs i < j of the
  cycle, excluding the overall reaction [Exner 2020, 2023; Razzaq 2023];
* `cyclic_span_eV`: the span over the repeating cycle (start-independent);
* `lowest_intermediate_node`: the lowest intermediate of the cycle's own profile at U. It
  belongs to the cycle, so it can be an intermediate that is transient for the network (below).

Independently, every computed node's formation free energy from the reference surface
(with the reaction's formation species) is ranked at each potential (`resting_states.csv`).
The formation species exclude the product, so a node that holds the product bound can rank
lowest although it gives it off: in the RuO2 campaign of the test suite, bound O2 at 1.63 V
vs RHE lies 1.52 eV below the native surface, yet it desorbs downhill to the native surface
plus O2, 1.60 eV below. A node that gives a reaction's product off downhill **without
electron transfer** (independent of U and pH) is therefore **transient**: it is listed with
the reason (`transient` in `resting_states.csv`, `transient_nodes` in `thermodynamics.json`)
and is not a candidate resting state. The release steps considered are the network's edges
and the elementary steps that `mechanet pathways` would propose between computed nodes, so
bound O2 that a family wrote without its release (next to bound water, `hydrated`) is
covered. A node whose *electrochemical* release runs downhill at U (\*OOH above its release
potential) stays a candidate and is flagged (`releases_product_downhill`): its formation free
energy counts the electrons, so it is a genuine termination, but under turnover it gives
the product off. The Pourbaix diagram applies the same two rules. The most stable candidate
is the network's resting state; if an intermediate outside a cycle is more stable than every
candidate intermediate of that cycle, the difference is reported as
`resting_state_penalty_eV` (never negative). This identifies off-cycle sinks within the
sampled space; a kinetically populated resting state would need rates.

## Screening without frequencies

`--electronic-only` uses E0 plus tabulated
per-atom ZPE − TS corrections (`thermodynamics.electronic_mode_corrections`, 0.30 eV per
added H and 0.05 eV per added O by default) and is labelled as a screening level everywhere.
The defaults suit O-bound OER intermediates on oxides; for H bound to a metal (HER) they are
about 0.1 eV per H too large, so set your own values for other chemistry.
