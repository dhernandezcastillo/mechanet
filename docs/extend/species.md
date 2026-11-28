# Species and free molecules

:::{admonition} In one paragraph
:class: mn-summary
A reservoir species is a molecule or ion that the surface exchanges with the electrolyte or the gas:
H₂O, H⁺, O₂, Cl⁻ and Cl₂ are built in, and a plugin adds others, such as H₂, CO or NH₃. A neutral
species needs nothing but its composition, charge, phase and the molecule of the references file
that gives its chemical potential; an ion needs its own rule. A reaction can also say which of its
species, once formed, is a free molecule and no longer the adsorbate it was built as, and by what
test the checks of relaxed structures tell the one from the other. By default nothing is read
that way.
:::

## Reservoir species

Built-in species: H2O, H⁺, O2, Cl⁻, Cl2, with the CHE chemical potentials described in
[thermodynamics](../science/thermodynamics.md). A plugin species gives its composition, charge, phase
and the reference molecules its chemical potential needs:

```python
from mechanet.reactions import Species

H2 = Species("H2", (("H", 2),), 0, "gas", references=("H2",))
```

Without a `chemical_potential` rule it is treated as a neutral molecule, μ = E0 + G_corr of the
molecule of the same name in the references file plus kT ln(activity) (`mechanet thermo --activity
NAME=VALUE` or `thermodynamics.activities`; registered species are the valid names, and H⁺ is set
through the pH). A missing molecule stops the analysis with the name of what to add to the
references file. A charged species needs a rule:

```python
from mechanet.reactions import Species

def mu_hydroxide(reservoirs, conditions):          # eV at U_SHE = 0
    ...

OH_MINUS = Species(
    "OH-", (("O", 1), ("H", 1)), -1, "aqueous",
    references=("H2", "H2O"), chemical_potential=mu_hydroxide,
)
```

The rule returns μ in eV at U_SHE = 0; the electrons of a step are added separately. It receives the
chemical potentials of the references (`reservoirs["mu_H2_eV"]`, `reservoirs["mu_H2O_eV"]`, ...) and
the conditions of the analysis (`conditions.pH`, `conditions.kT`, `conditions.activities`), and
includes any activity term itself.

`registry.add_species` refuses a name registered before with other data, and a charged species
without a rule. A species, once added, is known to every reaction of the process, so a plugin adds
its species before the reactions that use them. The [plugin catalog](../reference/plugin-catalog.md)
lists the built-in species with the molecules each needs.

## A molecule that has formed

The checks of relaxed structures call an atom bonded to a metal below the lower edge of the
metal–ligand bond and gone beyond the upper one (2.20 and 2.50 Å for M–O; covalent radii for other
elements). A product molecule can rest between the two. It has formed and is no ligand any more,
yet without a word from the reaction it passes as the adsorbate it was built as, and its energy
enters a cycle as that of the bound intermediate. A reaction says for which of its reservoir species
that reading is wrong, and by what test the free molecule is told from the ligand. The built-in
oxygen evolution:

```python
from mechanet.reactions import FreeMolecule, Reaction

class OER(Reaction):
    ...
    release = "O2"
    free_molecules = {"O2": FreeMolecule(max_bond_A={"O-O": 1.26})}
```

A fragment of a relaxed structure is then read as that molecule when

* it is a whole molecule of the species: its atoms, bonded to one another and to nothing else (no
  other atom within the upper edge of a bond to it);
* every bond in it is at most `max_bond_A` for its kind: O–O at most 1.26 Å is molecular O2, not a
  superoxo or peroxo ligand. A bond whose kind is not listed only has to be a bond;
* none of its atoms is closer to a metal than `min_metal_distance_A` (a number, or one per element).
  By default this is the lower edge of the metal–ligand bond of each element, so an atom the checks
  call bonded to a metal never belongs to a free molecule.

The structure is then not accepted for its site and gives its intermediate no energy.
`mechanet review` lists it under "no bound minimum" with the numbers it was judged by and the margin
each leaves, names the surface left behind, and names a molecule made of the atoms of two sites as a
coupling ([Checking results](../user-guide/checking-results.md#no-bound-minimum)).

## What to declare

What to declare is chemistry, and the default is nothing:

* a product that leaves (O2, CO, H2): declare it, with a bond length where the bond tells the
  molecule from the ligand. `examples/plugins/co2rr.py` declares
  `free_molecules = {"CO": FreeMolecule()}`: the C–O bond is nearly the same in both, so the
  distance from the metal alone decides (2.48 Å for M–C);
* a ligand that stays weakly bound (water or ammonia 2.2 to 2.4 Å from the metal): do not;
* a reactant whose weak adsorption is a step (N2 in the nitrogen example, O2 in oxygen reduction):
  your decision. Declared, a molecule that only rests on the surface is read as not adsorbed. The
  nitrogen example declares nothing.

`registry.add_reaction` checks every test: the species must be registered and neutral (only a
neutral molecule can rest on a surface as itself), and a bond kind must name two elements of a bond
the molecule has.

1.26 Å for O2 is a starting value, not a fitted one: molecular O2 has 1.21 Å (about 1.23 Å with
PBE), a superoxo ligand about 1.3 Å. A project changes a limit, adds a species or switches the
reading off without a plugin:

```yaml
topology:
  free_molecules:
    O2: {max_bond_A: {O-O: 1.24}, min_metal_distance_A: 2.3}   # or: O2: false
```

[project.yaml](../reference/project-yaml.md) lists the setting with the others of `topology`.
