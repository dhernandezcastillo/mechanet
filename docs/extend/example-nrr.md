# Example: nitrogen to ammonia

:::{admonition} In one paragraph
:class: mn-summary
`examples/plugins/nrr.py` adds N2 + 6 (H⁺ + e⁻) → 2 NH3 by the distal associative route on metal
top sites: \*N2, \*NNH, \*NNH2, \*N, \*NH, \*NH2 and \*NH3. Three of the adsorbates use the fixed
shapes with N as the proximal atom (`atom`, `XH`, `water`), four are templates. Two things differ
from the other examples, and neither needs anything from the core: the product leaves twice per
turnover, and two steps exchange no electron. `tests/test_nrr_plugin.py` runs it on Pt(111) end to
end, and checks that the seven intermediates are read back from their structures and that an N2 or
NH3 that left, an N–H bond that broke and an H on the wrong N are recognised.
:::

## What the file declares

| Piece | Declared as |
|---|---|
| Species | N2 and NH3, neutral gases: μ = E0 + G_corr of their entries in the references file |
| Reaction | `nrr`: `net = {"N2": -1, "H+": -6, "NH3": 2}`, six electrons taken up (cathodic); marker N2, taken up once per turnover; H left over in a step goes to or comes from H⁺; N2 and H⁺ form every termination; RHE scale, default potentials 0, −0.4 and −0.8 V; references: H2, N2, NH3 |
| Elementary steps | `{"N2": -1}` (N2 adsorbs), `{"H+": -1}` (one hydrogenation), `{"H+": -1, "NH3": 1}` (\*NNH2 → \*N + NH3), `{"NH3": 1}` (NH3 leaves) |
| Coverage states | open metal sites: `empty` and the seven intermediates; terminal sites: `empty`, `N`, `NH`, `NH2`, `NH3` |
| Adsorbates | fixed shapes: `N` (`atom`, 1.80 Å from its metal), `NH` (`XH`), `NH2` (`water`), with N–H 1.02 Å; templates: `N2` end-on (N–N 1.13 Å), `NNH` (1.23 Å), `NNH2` (1.33 Å), `NH3` |
| Literature | `skulason2012`: Skúlason et al., Physical Chemistry Chemical Physics 14, 1235 (2012): the associative route of N2 reduction under the computational hydrogen electrode |
| Family | `nrr_distal`: on every site that is bare to begin with, \* → \*N2 → \*NNH → \*NNH2 → \*N (+ NH3) → \*NH → \*NH2 → \*NH3 → \* (+ NH3), one cycle of eight steps per site; built by default, `order=300` |

The file declares no free molecule: N2 that rests on the surface is still \*N2, and ammonia a ligand
([what to declare](species.md#what-to-declare)). The references file needs N2 and NH3 (E0 + G_corr
of the gas molecules).

:::{dropdown} The whole file
```{literalinclude} ../../examples/plugins/nrr.py
:language: python
```
:::

## What differs from the other examples

* **The product leaves twice.** A turnover gives two NH3, so the turnover marker
  (`Reaction.release`) is N2, which is taken up once.
* **Steps without electron transfer.** N2 adsorption and NH3 release exchange no electron, so no
  potential drives them. If one of them is uphill, the cycle has no limiting potential and `thermo`
  and `pathways --rank` say so instead of reporting a number.

## Run it

The file is in the `examples/plugins/` folder of the sources, not in the installed package:

```bash
mechanet examples Pt_111
mechanet init Pt_111.vasp pt --plugin examples/plugins/nrr.py --reaction nrr
cd pt
mechanet generate
mechanet show-cycle nrr_distal_m0010
```

## What the tests check

`tests/test_nrr_plugin.py` takes the Pt(111) project of `examples/pt_111`, switches it to
`reaction: nrr` with this file and its family, and runs every structure through `02_final` with a
stand-in for VASP whose energies are designed: N2 adsorbs with −0.10 eV at 0 V vs RHE, then
+0.90, +0.10, −0.60, −0.30, −0.10 and −0.10 eV, and NH3 leaves with −0.10 eV. They add up to
−0.30 eV, which puts the equilibrium potential at +0.05 V. It checks that

* N is the one element the adsorbates add to the checks; `generate` writes nine complete cycles, one
  per top site, and no intermediate without a viable start; `mechanet validate` passes; and a cycle
  has eight steps that add up to N2 + 6 H⁺ → 2 NH3;
* each of the seven intermediates is read back from its own structure;
* changed structures are recognised: an H of \*NNH2 moved to the inner N (HN–NH matches no
  registered adsorbate), the same H halfway between the two N (inside the N–H hysteresis band, so
  undecided), N2 and NH3 that left the metal (released, named N₂ and NH₃), and \*NNH that lost its H
  (a broken N–H bond, waiting for review);
* `thermo --electronic-only` gives the eight designed steps, a limiting potential of −0.90 V and an
  overpotential of 0.95 V;
* `pathways --rank` finds the same limiting potential, and `pourbaix` at pH 0 shows \*NH3 at low
  potentials and \*N2 from −0.017 V vs RHE upwards: N2 binds downhill at every potential, so the
  bare surface is never the most stable termination, and no intermediate is left out.

`tests/test_free_molecules.py` lifts \*N2 and \*NH3 to between the two metal–N edges (2.43 and
2.85 Å): since the reaction declares nothing, each is still its intermediate, and N2 4 Å up is
released. `tests/test_start_kinds.py` builds \*NH2 next to \*N: one of the kept starts has its H
free of every acceptor (2.85 Å for N); with `orientation_search.hbond_acceptors: [O, N]` the two kept
starts are one that donates and one that is free; and a copy of the file in which \*NH2 sets
`start_kinds=()` keeps the best-scoring starts ([starts that differ in kind](adsorbates.md#starts-that-differ-in-kind)).
