# Tutorial 8: Write a reaction plugin

You write, part by part, the plugin that adds hydrogen evolution to MechaNet, load it into a Pt(111) project, and see the nine Volmer–Heyrovsky cycles it builds.

:::{container} mn-chips
{bdg-success}`Needs: any computer and a text editor` {bdg-info}`You learn: init --plugin · plugins · generate · show-cycle` {bdg-light}`Result: an HER network of Pt(111) from your own plugin`
:::

## 1. Get a slab and start the file

In MechaNet, all chemistry comes from plugins, its own oxygen and chlorine evolution included. A reaction plugin is one Python file with a reservoir species, a reaction, an adsorbate, a mechanism family, and a function that hands them over. [Tutorial 5](other-reactions.md) ran this plugin; here you write it.

```bash
$ mkdir her-tutorial && cd her-tutorial
$ mechanet examples Pt_111
```

```text
wrote Pt_111.vasp (Pt(111) 3x3x4, 36 atoms, top sites (OER on a metal; HER through the plugin example of the sources))
next: mechanet init Pt_111.vasp pt
```

Create an empty file `her.py` in the same folder with any text editor. Steps 2 to 6 each add one part, in order. Keep the indentation as shown: Python reads it as structure.

:::{admonition} Check
:class: mn-check
`Pt_111.vasp` and an empty `her.py` are in the folder.
:::

## 2. Declare the reservoir species

A reservoir species is a molecule or ion that the surface exchanges with the electrolyte or the gas. H₂O, H⁺, O₂, Cl⁻ and Cl₂ are built in. Hydrogen evolution gives off H₂, which is new.

```python
"""Example plugin: the hydrogen evolution reaction, 2 (H+ + e-) -> H2, on metal top sites."""

from mechanet.adsorbates import Adsorbate
from mechanet.plugins import Family
from mechanet.reactions import Reaction, Species

# A neutral molecule: mu = E0 + G_corr of the H2 entry of the references file.
H2 = Species("H2", (("H", 2),), 0, "gas", references=("H2",))
```

The text in triple quotes describes the file, and text after `#` is a comment. Each `from ... import ...` line makes some of MechaNet's building blocks available in your file. `Species` takes the name, the composition as (element, count) pairs, the charge, the phase, and the molecules of the references file that its chemical potential needs. The comma in `(("H", 2),)` and in `("H2",)` marks a list of one item.

:::{admonition} Check
:class: mn-check
`her.py` holds the description, three `import` lines and `H2`. Nothing runs yet: MechaNet learns of H₂ only in step 6.
:::

## 3. Declare the reaction

A reaction is declared as data: what one turnover takes up and gives off, how steps are balanced, and the potential scale.

```python
class HER(Reaction):
    name = "her"
    title = "Hydrogen evolution reaction"
    net = {"H+": -2, "H2": 1}  # 2 H+ + 2 e- -> H2 (cathodic: two electrons taken up)
    release = "H2"
    balance_species = {"H": "H+"}
    formation_species = ("H+",)
    potential_scale = "RHE"
    default_potentials = (0.0, -0.1, -0.2)
    required_references = ("H2",)
    elementary = (
        {"H+": -1},  # Volmer: * + H+ + e- -> *H
        {"H+": -1, "H2": 1},  # Heyrovsky: *H + H+ + e- -> * + H2
        {"H2": 1},  # Tafel: 2 *H -> 2 * + H2
    )
```

A class is a named bundle of settings: `class HER(Reaction):` starts from MechaNet's general reaction and sets its own values in the indented lines. Curly braces pair each species with a number.

| Line | What it says |
|---|---|
| `net` | One turnover: negative numbers are taken up, positive ones given off. MechaNet counts the electrons from the charges: two taken up, so the reaction is cathodic |
| `release` | The turnover marker: given off once per turnover, it closes every cycle |
| `balance_species` | H left over in a step goes to, or comes from, H⁺ |
| `formation_species` | What builds any surface state from the bare surface, for resting states and Pourbaix diagrams |
| `potential_scale`, `default_potentials` | The RHE scale, and the potentials a new project gets |
| `required_references` | The molecules the references file must give |
| `elementary` | The exchanges that count as one elementary step when `mechanet pathways` proposes steps: Volmer, Heyrovsky, Tafel |

:::{admonition} Check
:class: mn-check
MechaNet checks this declaration when it loads the file (step 7). With `net = {"H+": -1, "H2": 1}`, which leaves one H unaccounted for, `init` writes no project and stops with

```text
ERROR: Reaction 'her': net {'H+': -1, 'H2': 1} does not balance; it changes the surface by {'H': -1}
```
:::

## 4. Declare the adsorbate

An adsorbate is what a site can hold, written as data.

```python
HYDRIDE = Adsorbate("H", {"H": 1}, "H", "atom", metal_distance_A=1.6, description="Adsorbed hydrogen")
```

The arguments are the name, the composition, the element bound to the site, and the shape: `"atom"` is one of six fixed shapes for small adsorbates, and larger molecules are given atom by atom. Arguments written as `name=value` are given by name: `metal_distance_A=1.6` starts the H 1.6 Å from its Pt. The same description lets MechaNet recognise \*H in relaxed structures: an H that left, or moved to another Pt, is no longer accepted in silence.

:::{admonition} Check
:class: mn-check
The family will write `"H"` for a site that holds hydrogen.
:::

## 5. Write the mechanism family

A family is a function that writes intermediates, steps and cycles for the sites of a slab. This one writes the Volmer–Heyrovsky route on every bare site.

```python
def volmer_heyrovsky(ctx):
    family = "her_volmer_heyrovsky"
    for site in ctx.sites:
        if ctx.native[site] != "empty":
            continue
        bare = ctx.node({site: "empty"}, family, site)
        hydride = ctx.node({site: "H"}, family, site)
        volmer = ctx.step(bare, hydride, family, "Volmer: * + H+ + e- -> *H", reaction="her")
        heyrovsky = ctx.step(
            hydride, bare, family, "Heyrovsky: *H + H+ + e- -> * + H2", given={"H2": 1}, reaction="her"
        )
        ctx.cycle(f"{family}_{site}", [volmer, heyrovsky], family, "Volmer-Heyrovsky on a top site", reaction="her")
```

`def` defines a function: MechaNet runs it during `generate` and hands it `ctx`, the builder of the campaign. `for site in ctx.sites:` repeats the indented lines for every reactive site of project.yaml, and `continue` skips a site that is not bare to begin with. Then:

- `ctx.node` writes an intermediate as what each site holds: the bare site, then H on it. The same occupation written twice is one intermediate.
- The first `ctx.step` is the Volmer step. It gives no coefficients: the surface gains one H, and the balance species turns that into one H⁺ taken up, with its electron.
- The second is the Heyrovsky step. `given={"H2": 1}` says that it gives off one H₂; MechaNet takes the missing H from H⁺.
- `ctx.cycle` joins the two steps, listed in square brackets, into a cycle. `f"{family}_{site}"` puts the family name and the site into the text, so the cycle on site m0010 is called `her_volmer_heyrovsky_m0010`. The last text is the evidence that `show-cycle` prints.

`reaction="her"` makes the rules of HER balance each step and check the cycle.

:::{admonition} Check
:class: mn-check
MechaNet adds up the exchanges of every cycle and refuses one that is not exactly one turnover. Without `given={"H2": 1}`, the Heyrovsky step would give an H⁺ back instead, and `generate` (step 9) stops with

```text
ERROR: mechanism family her_volmer_heyrovsky: cycle her_volmer_heyrovsky_m0010 is not one turnover of HER (2H+ + 2e- -> H2): its steps add up to no exchange with the electrolyte. Check the coefficients the family gives its steps (given=...)
```

A build that stops removes what it wrote: correct `pt/plugins/her.py`, the project's copy (step 7), and run `generate` again.
:::

## 6. Register the parts

```python
# The paper of the family, added to MechaNet's literature records by register().
SOURCES = {
    "norskov2005": {
        "authors": "Norskov, Bligaard, Logadottir, Kitchin, Chen, Pandelov and Stimming",
        "year": 2005,
        "title": "Trends in the exchange current for hydrogen evolution",
        "journal": "Journal of The Electrochemical Society 152, J23-J26",
        "doi": "10.1149/1.1856988",
        "url": "https://doi.org/10.1149/1.1856988",
        "material": "close-packed transition- and noble-metal surfaces",
        "supported_use": "*H as the intermediate of HER on a metal site; its adsorption energy as the descriptor "
        "of activity (a volcano of measured exchange currents).",
    }
}


def register(registry):
    registry.add_species(H2)
    registry.add_reaction(HER)
    registry.add_adsorbate(HYDRIDE)
    registry.add_sources(SOURCES)
    registry.add_family(
        Family("her_volmer_heyrovsky", volmer_heyrovsky, "her", "Volmer-Heyrovsky HER on bare top sites",
               ["norskov2005"], core=True, order=300)
    )
```

`SOURCES` is the record of the paper the family rests on, Nørskov et al. 2005 on the trends of hydrogen evolution, in the form of MechaNet's own literature records. MechaNet runs the function called `register` in every plugin file, with its registry: the list of everything it knows. The species comes first, since checking the reaction needs H₂ (in the other order, `init` stops with `ERROR: Unknown reservoir species 'H2'`). `registry.add_sources` adds your record to the literature MechaNet knows, next to its own (`norskov2004`, the computational hydrogen electrode, is one of them). `Family` takes the family's name, its function, its reaction, a description and literature keys: `show-cycle` and the method card name `norskov2005` by its authors and year. `core=True` puts the family in the default scope of HER; `order=300` fixes when it is built, which keeps the IDs reproducible.

:::{admonition} Check
:class: mn-check
`her.py` holds, in order, the imports, `H2`, `HER`, `HYDRIDE`, `volmer_heyrovsky`, `SOURCES` and `register`: the content of the repository's `examples/plugins/her.py`, apart from its longer description.
:::

## 7. Load the plugin into a project

```bash
$ mechanet init Pt_111.vasp pt --plugin her.py --reaction her --yes
```

```text
Pt_111.vasp: Pt36 (36 atoms)
  ...
  proposed reactive sites (9): 9x open_metal empty
  ...
  [note] plugin file(s) copied into pt/plugins; the project loads these copies
wrote pt/project.yaml (9 sites; families: her_volmer_heyrovsky; protocol: preset pbe-d3 (review inputs/INCAR_*); cluster: not set)
site map: pt/slab/site_map.html
...
```

`--plugin` loads the file before anything else, so `--reaction her` can name the reaction it adds; `--yes` accepts every proposal. `init` chose your family because of `core=True` and wrote the potentials of `default_potentials`. It also copied the file into `pt/plugins/`: from now on the project loads that copy, so edit the copy.

:::{admonition} Check
:class: mn-check
`pt/project.yaml` has `reaction: her`, `families: [her_volmer_heyrovsky]` under `scope:`, `potentials_V: [0.0, -0.1, -0.2]` under `thermodynamics:`, and `plugins: [plugins/her.py]`.
:::

## 8. See what MechaNet loaded

```bash
$ cd pt
$ mechanet plugins
```

```text
Reactions:
name  scale  net                     title
----  -----  ----------------------  ---------------------------
cer   SHE    2Cl- -> Cl2 + 2e-       Chlorine evolution reaction
her   RHE    2H+ + 2e- -> H2         Hydrogen evolution reaction
oer   RHE    2H2O -> 4H+ + O2 + 4e-  Oxygen evolution reaction

Reservoir species:
name  charge  phase    origin
----  ------  -------  ---------------------
...
H2    0       gas      .../pt/plugins/her.py

Mechanism families:
name                      reaction  core   origin                 description
...
her_volmer_heyrovsky      her       True   .../pt/plugins/her.py  Volmer-Heyrovsky HER on bare top sites

Adsorbates:
name   geometry  description
...
H      atom      Adsorbed hydrogen
...
```

In a project folder, `mechanet plugins` also loads the project's plugin files; one that fails is reported at the end as `PLUGIN ERROR: ...`, and the rest keeps working.

:::{admonition} Check
:class: mn-check
`her` among the reactions, with the electrons MechaNet worked out; `her_volmer_heyrovsky` with your copied file as origin; `H` among the adsorbates.
:::

## 9. Build the network

```bash
$ mechanet generate
$ mechanet plan
```

```text
campaign: .../her-tutorial/pt/campaign
  candidate nodes: 10
  computed nodes: 2
  symmetry equivalent nodes: 8
  unique initial structures: 2
  proposed edges: 18
  complete stoichiometric cycles: 9
  symmetry unique cycles: 1
  WARNING: No cluster profile in project.yaml: set `cluster:` and run ...
campaign (her): 10 intermediates (2 computed, 8 symmetry images), 18 steps, 9 cycles (1 symmetry-unique)
  cycles by family: her_volmer_heyrovsky 9
  starting structures: 2
  ...
```

Your function ran once per top site: the bare surface and \*H on each of the nine sites make 10 intermediates, and two steps per site make 18. The nine sites are equivalent, so two calculations, the bare slab and H on one site, cover all nine cycles. `generate` also copies the plugin into `campaign/inputs/plugins/`, so every later command, also on an HPC system, loads the same reaction.

:::{admonition} Check
:class: mn-check
9 cycles from 2 starting structures; the cluster warning is expected without a cluster profile.
:::

## 10. Read a cycle

```bash
$ mechanet show-cycle her_volmer_heyrovsky_m0010
```

```text
her_volmer_heyrovsky_m0010: Volmer-Heyrovsky HER on bare top sites  [her_volmer_heyrovsky; her]
  Volmer-Heyrovsky on a top site. Sources: Norskov et al. 2005
  sites: 10 = m0010: open site on Pt a0010 (bare)
  1. *₁₀ + H⁺ + e⁻ → *H₁₀        electrochemical
       ref -> n_m0010H_7b060c   [Volmer: * + H+ + e- -> *H]
  2. *H₁₀ + H⁺ + e⁻ → *₁₀ + H₂   electrochemical
       n_m0010H_7b060c -> ref   [Heyrovsky: *H + H+ + e- -> * + H2]
  symmetry-equivalent: her_volmer_heyrovsky_m0011, her_volmer_heyrovsky_m0016, her_volmer_heyrovsky_m0013, ...
```

Your file shows throughout: the description from `Family` and its paper, named from your record in `SOURCES`, the evidence from `ctx.cycle`, and the two steps as equations, with the H⁺ and e⁻ that the balance added. `ref` is the bare surface; the step that gives off H₂, the turnover marker, comes last.

:::{admonition} Check
:class: mn-check
Two electrochemical steps, each taking up one H⁺ and one e⁻, and H₂ given off in the second.
:::

## What you did

- Got the Pt(111) slab and started `her.py`.
- Declared H₂, a new reservoir species.
- Declared HER: its turnover, marker, balance, scale and elementary steps.
- Declared \*H, an atom 1.6 Å from its Pt.
- Wrote a family: two intermediates, two steps and one cycle per bare site.
- Registered the four parts.
- Loaded the file with `mechanet init --plugin`.
- Checked what loaded with `mechanet plugins`.
- Built 9 cycles from 2 starts with `generate` and `plan`.
- Read a cycle with `show-cycle`.

To share the plugin, package it with an entry point in the `mechanet.families` group that points at `register`: `pip install` then makes it available to every project. [Extend](../extend/index.md) lists everything a reaction, an adsorbate and a family can declare; the [Python API](../reference/python-api.md) documents each class.

Next: [Extend](../extend/index.md), with two more example plugins: [CO₂ reduction](../extend/example-co2rr.md) and [nitrogen reduction](../extend/example-nrr.md).
