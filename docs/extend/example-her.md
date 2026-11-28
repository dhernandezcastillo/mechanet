# Example: hydrogen evolution

:::{admonition} In one paragraph
:class: mn-summary
`examples/plugins/her.py` adds the hydrogen evolution reaction, 2 (H⁺ + e⁻) → H₂, on metal top
sites. In about sixty lines it declares one reservoir species (H₂), the reaction, one adsorbate
(\*H) and one mechanism family (Volmer, then Heyrovsky, on every bare site); placement, the VASP
stages, thermodynamics, pathways and Pourbaix diagrams come from MechaNet unchanged.
`tests/test_plugins.py` runs it on Pt(111) through generation, synthetic VASP runs,
thermodynamics, pathway ranking and the Pourbaix analysis. [Tutorial 8](../tutorials/plugin.md)
writes this file part by part; this page says what it declares and what the tests check.
:::

## What the file declares

| Piece | Declared as |
|---|---|
| Species | H2, a neutral gas: μ = E0 + G_corr of the H2 entry of the references file |
| Reaction | `her`: `net = {"H+": -2, "H2": 1}`, two electrons taken up (cathodic); marker H2, given off once per turnover; H left over in a step goes to or comes from H⁺; H⁺ forms every termination; RHE scale, default potentials 0, −0.1 and −0.2 V; references: H2 |
| Elementary steps | Volmer `{"H+": -1}`, Heyrovsky `{"H+": -1, "H2": 1}`, Tafel `{"H2": 1}`, for `mechanet pathways` |
| Adsorbate | `H`: the fixed shape `atom`, bound through H, 1.6 Å from its metal |
| Family | `her_volmer_heyrovsky`: on every site that is bare to begin with, the bare site and \*H, the Volmer step, the Heyrovsky step that gives off H2, and the cycle of the two; built by default (`core=True`), `order=300`, source `norskov2005` |
| Literature | `norskov2005`, the paper on HER trends (Nørskov et al., J. Electrochem. Soc. 152, J23, 2005), added with `registry.add_sources` |

The file declares no `free_molecules`, so H2 lying on the surface waits for review
([hydrogen on a metal](adsorbates.md#hydrogen-on-a-metal)), and no `coverage_states`, so the
`coverage` family would give these sites the states of oxygen evolution, as the `enumerated` family
does for every reaction but chlorine evolution: for either, list the states in project.yaml, as the
tests do (`empty` and `H`).

:::{dropdown} The whole file
```{literalinclude} ../../examples/plugins/her.py
:language: python
```
:::

## Run it

The file is in the `examples/plugins/` folder of the sources, not in the installed package
([tutorial 5](../tutorials/other-reactions.md#3-load-hydrogen-evolution-from-a-plugin) shows how to
get it):

```bash
mechanet examples Pt_111
mechanet init Pt_111.vasp pt --plugin examples/plugins/her.py --reaction her
cd pt
mechanet generate
mechanet show-cycle her_volmer_heyrovsky_m0010
```

`mechanet init Pt_111.vasp pt --plugin examples/plugins/her.py --reaction her` writes a Pt(111)
project with `reaction: her`, the core HER families, the HER potentials (0, −0.1, −0.2 V vs RHE) and
`plugins: [plugins/her.py]`; `mechanet generate` builds the cycles: nine, one per top site, all
equivalent by symmetry, so that two starting structures (the bare slab and H on one site) cover
them. The analysis treats the reaction as cathodic: limiting potentials are the highest potentials
at which every step runs downhill, and η_TD = U_eq − U_L ([Reactions](reactions.md#anodic-and-cathodic-reactions)).

To share the plugin, package it with an entry point in the `mechanet.families` group that points at
`register`; `pip install` then makes it available to every project
([How plugins work](how-plugins-work.md#an-installed-package)).

## What the tests check

`tests/test_plugins.py` takes the Pt(111) project of `examples/pt_111`, switches it to `reaction:
her` with this file and its family, and runs every structure through `02_final` with a stand-in for
VASP whose energies are designed so that ΔG(\* → \*H) = +0.09 eV at 0 V vs RHE. It checks that

* the file registers the reaction (−2 electrons per turnover), the species H2, the adsorbate and the
  family, with the file as the family's origin; `generate` writes nine complete cycles and no
  intermediate without a viable start, and `mechanet validate` passes;
* the clean metal reference has no partial-Hessian region: its `05_freq` gives no frequencies and a
  vibrational free energy of zero;
* `thermo --electronic-only` reads the cycle as cathodic, with steps of +0.09 and −0.09 eV at 0 V, a
  limiting potential of −0.09 V and an overpotential of 0.09 V;
* `pathways --rank` finds the same limiting potential for the best route, and `pourbaix` at pH 0
  shows \*H on the surface below −0.09 V vs RHE and the bare surface above;
* metal–H contacts are watched with this plugin only: an H moved 3 Å away from its Pt is released
  (`H (H m0010) released from Pt a0010`), and one moved onto the neighbouring Pt, or between two Pt,
  has changed its metal and waits for review.

A second set of tests writes two \*H on neighbouring Pt (the `enumerated` family, with the states
`empty` and `H`) and moves them: H2 lying on the surface, 0.80 Å apart, is not taken for two \*H and
waits for review; at 1.20 Å the pair is listed as ambiguous; H2 that has left is the intermediate's
own adsorbate, released. They also check the limits of the H–H bond (1.00, 1.15 and 1.30 Å) and their
override, and which molecules that leave are the intermediate's own: an H2 made with the H of a
neighbouring OH is not. With the test extras installed (`pip install -e ".[test]"` in the sources),
`python -m pytest tests/test_plugins.py` runs them; the environment variable `MECHANET_SKIP_SLOW`
skips the slow ones.
