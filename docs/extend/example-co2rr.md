# Example: CO₂ to CO

:::{admonition} In one paragraph
:class: mn-summary
`examples/plugins/co2rr.py` adds CO2 + 2 (H⁺ + e⁻) → CO + H2O through \*COOH on metal top sites:
two gas species (CO2, CO), the reaction, \*COOH and \*CO given atom by atom as templates, the
carboxyl family and its literature record. Nothing in MechaNet itself is specific to it: the
relaxed-structure checks follow C because an adsorbate brings it. `tests/test_co2rr_plugin.py` runs
it on Pt(111) through generation, synthetic VASP runs, the checks of relaxed structures,
thermodynamics, pathway ranking and the Pourbaix analysis.
:::

## What the file declares

| Piece | Declared as |
|---|---|
| Species | CO2 and CO, neutral gases: μ = E0 + G_corr of their entries in the references file |
| Reaction | `co2rr_co`: `net = {"CO2": -1, "H+": -2, "CO": 1, "H2O": 1}`, two electrons taken up (cathodic); marker CO, given off once per turnover; H left over in a step goes to or comes from H⁺; CO2, H2O and H⁺ form every termination; RHE scale, default potentials −0.2, −0.5 and −0.8 V; references: H2, H2O, CO2, CO |
| Elementary steps | `{"CO2": -1, "H+": -1}` (\* + CO2 + H⁺ + e⁻ → \*COOH), `{"H+": -1, "H2O": 1}` (\*COOH + H⁺ + e⁻ → \*CO + H2O), `{"CO": 1}` (\*CO → \* + CO) |
| Coverage states | `empty`, `CO` and `COOH` on open metal and terminal sites |
| Free molecule | CO, with `FreeMolecule()`: no bond length, so the distance from the metal alone tells the molecule from \*CO |
| Adsorbates | `COOH`, a template bound through C, 2.00 Å from its metal: C=O 1.22 Å and C–OH 1.36 Å at 117.5° from the metal–C bond, O–H 0.98 Å, the H pointing away from the surface; tilts 0 and 25°, rolled in steps of 30°. `CO`, a template bound through C, 1.85 Å from its metal, C–O 1.15 Å; tilts 0 and 15°, not rolled (a linear molecule) |
| Literature | `peterson2010`: Peterson et al., Energy & Environmental Science 3, 1311 (2010), on Cu(211): the carboxyl route of CO2 to CO under the computational hydrogen electrode |
| Family | `co2rr_carboxyl`: on every site that is bare to begin with, \* → \*COOH → \*CO → \*, one cycle per site; built by default, `order=300` |

The references file needs CO2 and CO (E0 + G_corr, with whatever gas-phase correction you apply to
them). [Adsorbates](adsorbates.md#a-template) explains the template of the carboxyl, and
[species and free molecules](species.md#what-to-declare) why CO is declared and how.

:::{dropdown} The whole file
```{literalinclude} ../../examples/plugins/co2rr.py
:language: python
```
:::

## Run it

The file is in the `examples/plugins/` folder of the sources, not in the installed package:

```bash
mechanet examples Pt_111
mechanet init Pt_111.vasp pt --plugin examples/plugins/co2rr.py --reaction co2rr_co
cd pt
mechanet generate
mechanet show-cycle co2rr_carboxyl_m0010
```

`init` writes `reaction: co2rr_co`, the carboxyl family and the potentials −0.2, −0.5 and −0.8 V vs
RHE; `generate` writes one cycle of three steps per top site. Before `thermo`, enter CO2 and CO in
the references file next to H2 and H2O.

## What the tests check

`tests/test_co2rr_plugin.py` checks the two templates on their own: their signatures are the trees
`C(O,O(H))` and `C(O)`, C is the one element they add to the checks (the built-in chemistry adds
none), and a template atom bonded to an atom listed after it, a composition that does not match the
atoms, and template atoms given with another shape are refused. It then takes the Pt(111) project
of `examples/pt_111`, switches it to `reaction: co2rr_co` with this file and its family, and runs
every structure through `02_final` with a stand-in for VASP whose energies are designed: \*COOH forms
with ΔG = +0.50 eV at 0 V vs RHE, \*CO from it with −0.20 eV, and CO leaves with −0.10 eV. It checks
that

* `generate` writes nine complete cycles and no intermediate without a viable start, and
  `mechanet validate` passes;
* the template atoms are placed as drawn: C–O 1.22 and 1.36 Å, O–H 0.98 Å, metal–C 2.00 Å, and the
  intended bonds of the start are the two C–O and the O–H;
* relaxed structures are read by their tree: \*COOH as built, \*COOH again with its H moved to the
  other O, and no carboxyl once the OH has split off (an adsorbate atom bonded to no site, so the
  structure waits for review); \*CO as \*CO;
* a carboxyl whose carbonyl O bends down onto the neighbouring Pt binds through two atoms: it waits
  for review as a changed metal attachment, still a carboxyl, with the new contact named and nothing
  released;
* `thermo --electronic-only` gives the three designed steps, a limiting potential of −0.50 V and,
  with the equilibrium potential of −0.10 V that the references give, an overpotential of 0.40 V;
* `pathways --rank` finds the same limiting potential, and `pourbaix` at pH 0 leaves \*CO out, since
  it gives CO off downhill without electron transfer (as bound O2 is left out for OER), and shows
  \*COOH below −0.50 V vs RHE and the bare surface above.

`tests/test_free_molecules.py` lifts \*CO until its C is 2.60 Å from the Pt, beyond the lower
metal–C edge of 2.48 Å: it is then CO that has formed and rests on the surface, with no bound
minimum from that start and the bare surface left behind, while CO 4 Å up is released and a
carboxyl lifted by 0.55 Å stays a carboxyl, since the reaction declares no such molecule.
`tests/test_coupling.py` adds the coupling of two \*CO through C to a copy of the file
([bonds between two sites](adsorbates.md#bonds-between-two-sites)), and `tests/test_start_kinds.py`
checks the kinds of the starts of \*COOH next to \*CO (one of them has its H free of every acceptor),
and that \*CO, with no H to donate, gets none.
