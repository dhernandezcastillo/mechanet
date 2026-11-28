# Adsorbates

:::{admonition} In one paragraph
:class: mn-summary
An adsorbate is what a reactive site can hold, written as data: its composition, the element bound
to the site (the proximal atom) and an internal geometry. Small adsorbates use one of six fixed
shapes; anything larger is a template, given atom by atom. From the same description MechaNet
places the adsorbate in the starting structures, with the scored, clash-checked orientation search
of the built-in ones, and recognises it again in relaxed structures. The checks of relaxed
structures then follow whatever elements the adsorbates bring: carbon, nitrogen, hydrogen bound to
a metal, and bonds between the adsorbates of two neighbouring sites.
:::

## Fixed shapes and templates

An `Adsorbate` is data: its composition, the proximal element bound to the site and an internal
geometry. Small adsorbates use one of six fixed shapes (`none`, `atom`, `XH`, `water`, `XY`, `XYH`)
with bond lengths, a tilt list and the metal distance; they are recognised in relaxed structures by
the signature `(proximal, distal, H on proximal, H on distal)`. Anything larger is a **template**:
the atoms beyond the proximal one, each with its element, the atom it is bonded to and a position.
The builder places every kind with the same scored, clash-checked orientation search as the
built-ins. Two adsorbates may not share a signature.

| Shape | What it holds | Built in | In the example plugins |
|---|---|---|---|
| `none` | nothing: a vacant site | `empty` | |
| `atom` | the proximal atom alone | `O`, `Cl` | `H`, `N` |
| `XH` | the proximal atom with one H (`xh_A`) | `OH` | `NH` |
| `water` | the proximal atom with two H | `H2O` | `NH2` |
| `XY` | the proximal atom and a distal heavy atom (`distal`, `bond_A`) | `OO`, `OCl` | |
| `XYH` | as `XY`, with an H on the distal atom | `OOH` | |
| `template` | any atoms, given one by one | | `COOH`, `CO`, `N2`, `NNH`, `NNH2`, `NH3` |

`metal_distance_A` is the distance from the site's metal at which the proximal atom starts, and
`tilts` names the list of tilts in `orientation_search` (`OH_tilts_deg`, `H2O_tilts_deg`,
`OO_tilts_deg`). An `Adsorbate` checks its own data when it is made: a geometry that is not one of
the seven, `XY` or `XYH` without `distal` and `bond_A`, a composition that does not match the
geometry, and template atoms given with another geometry are refused. The atoms an adsorbate adds at
site `s` get IDs that stay the same across campaigns: `h_s` for the first H on the proximal atom,
`w_s` for the second, `d_s` for the distal heavy atom, `p_s` for an H on it, and `<label>_s` for a
template atom. The built-in adsorbates are listed in the [plugin catalog](../reference/plugin-catalog.md),
and every field in the [Python API](../reference/python-api.md#adsorbates).

## A template

A carboxyl bound through C, from `examples/plugins/co2rr.py`:

```python
CARBOXYL = Adsorbate(
    "COOH",
    {"C": 1, "O": 2, "H": 1},
    "C",                                   # proximal element, bonded to the site
    "template",
    metal_distance_A=2.00,                 # M-C on an open metal site
    atoms=(
        # label, element, bonded to ("" = the proximal atom), (x, y, z) in A
        ("o1", "O", "", (1.0822, 0.0, 0.5633)),
        ("o2", "O", "", (-1.2063, 0.0, 0.6279)),
        ("h", "H", "o2", (-1.0109, 0.0, 1.5882)),
    ),
    template_tilts_deg=(0.0, 25.0),        # tilts from the site's outward direction
    template_roll_step_deg=30.0,           # rotations about the molecule's own axis
)
```

The proximal atom sits at the origin and +z points away from the surface along its bond to the
site. The atoms get the IDs `o1_<site>`, `o2_<site>`, `h_<site>`, and the bonds between them are the
intended bonds of the starting structure. In a relaxed structure the adsorbate is recognised by the
canonical tree of its atoms rooted at the site atom (`Adsorbate.graph_key`: `C(O,O(H))` here), so an
H that moved to the other O still reads as \*COOH, while an OH that split off makes the structure
need review.

Each atom names the atom it is bonded to, which must be listed before it, so a template is a tree:
rings cannot be written as templates. A label is a new lower-case name such as `o1` or `h2`.

## What the checks of relaxed structures follow

The relaxed-structure checks follow O, Cl and the H bound to O. Elements that registered
adsorbates bring beyond O, H and Cl (C and N, say) join them automatically: they may hold H, their
bonds to each other, to O and to the metals are watched, with bond lengths from covalent radii
(lower hysteresis edge, initial bond and upper edge at 1.15, 1.25 and 1.35 times the sum of the
radii, with 1.40 Å for any metal), and released molecules that contain them are recognised. For
oxygen and chlorine chemistry nothing changes. [Reading a relaxed structure](../science/relaxed-structures.md)
explains the checks.

## Hydrogen on a metal

When an adsorbate is bound through H (`proximal="H"`, the \*H of the HER example), metal–H contacts
are watched like metal–O ones: an H within 2.14 Å of a metal in the start is bonded to it, the
contact is lost beyond 2.31 Å, and a new one forms below 1.97 Å (for a typical metal; override with
`topology.hysteresis_A: {"M-H": [lower, upper]}`). An H that left the surface, alone or as H2, is
reported as released (no bound minimum from that start); one that moved to another metal atom, or
sits between two, waits for review, as an O that changes its metal does. The H–H bond is watched
too: two H closer than 1.00 Å are molecular hydrogen, so H2 lying on the surface is not taken for
two \*H and waits for review (between 1.00 and 1.30 Å the pair is listed as ambiguous; `"H-H":
[lower, upper]` overrides the limits), and an H2 that took the H of another ligand along is not the
intermediate's own adsorbate leaving. Without such an adsorbate (OER, CER) neither metal–H nor H–H
distances are looked at, as before.

A reaction that declares `free_molecules = {"H2": FreeMolecule()}` gets the reading of
[a molecule that has formed](species.md#a-molecule-that-has-formed) for it: H2 lying on the surface
with no H inside the lower metal–H edge is then the product, not accepted, and the bare sites are
named as the surface left behind. The hydrogen example declares nothing, so there it waits for
review as before; an H2 held closer than that edge (a dihydrogen complex) waits for review either
way.

## Starts that differ in kind

When a project sets `orientation_search.hbond_free_min_A` (`mechanet init` writes 2.8 Å), the
starts kept for an intermediate are chosen to differ in kind where the search finds both: one in
which the adsorbate donates a hydrogen bond, and one in which its H is farther than that distance
from every acceptor. This holds for every adsorbate with an H on O, N or another ligand element,
whether it uses a fixed shape (`XH`, `water`, `XYH`) or a template; nothing has to be declared, and
[starting structures](../science/starting-structures.md) says how donors and acceptors are told. An
adsorbate whose hydrogen bond is part of what it is keeps its best-scoring starts with one word:

```python
Adsorbate("NH2", {"N": 1, "H": 2}, "N", "water", xh_A=1.02, start_kinds=())
```

## Bonds between two sites

Two neighbouring sites can bond through their proximal atoms: the O–O pairs of the OER coupling
families, two \*CO through C. A family writes such an intermediate with
`ctx.node({a: "CO", b: "CO"}, family, label, coupling=(a, b))`, and the builder places the two
proximal atoms at their bond length (the adsorbate's `coupled_bond_A`; by default 1.45 Å for two O
and the sum of the covalent radii otherwise). It does so for any two occupied sites, as it always
did. An adsorbate that sets `couples=True` gets the rest: relaxed structures are read as a coupled
pair or as two separate adsorbates (and assigned to the intermediate they became), the `enumerated`
family writes the pair by itself, and the pathway search proposes the step as "C-C coupling" when
the reaction's `elementary` vectors include `{}`, a step that exchanges nothing with the reservoirs
(without it no step leads to the pair). Without the flag, a pair that stays bonded waits for review.
The CO example leaves the flag off, since its reaction has no such step; `tests/test_coupling.py`
adds the flag, the step and tilts wide enough for the pair (a lone \*CO tilts by up to 15°; the pair
needs more to keep its oxygens apart, and the test gives 0, 15, 30 and 45°).

## One binding atom per adsorbate

An adsorbate is bound through its proximal atom. A relaxed structure in which a second atom of it
also binds a metal (a carboxyl or a formate lying down on two metals) is neither accepted in silence
nor called released: it waits for review, with the new contacts named. An adsorbate bound through
two atoms on two sites (formate through both O, CO on a bridge) cannot be written yet.
