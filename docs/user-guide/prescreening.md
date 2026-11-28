# Pre-screening the starts with an ML potential

:::{admonition} In one paragraph
:class: mn-summary
Before any DFT, `mechanet prescreen` relaxes every starting structure with a machine-learning
potential, checks each result as a DFT result would be checked, and suggests the starts worth
DFT, for `mechanet submit --states @campaign/prescreen/suggested_states.txt`. It changes nothing in
the campaign and decides nothing for you: an ML potential can be wrong where DFT is right.
:::

`mechanet generate` writes several starts for most intermediates: the same adsorbate at
different tilts and turns, or bound in different ways. DFT relaxes every one of them.
`mechanet prescreen` relaxes them first with a fast calculator, usually a machine-learned
interatomic potential such as MACE or UMA, checks each relaxed structure the way `collect`
checks a DFT result, and suggests which starts are worth DFT. It removes only redundancy:
copies of a start and higher-energy starts of an intermediate that other starts kept. Every
start the potential changes stays in the list, because a change may be a new intermediate.

Nothing in the campaign changes: the starts, the network and the DFT inputs stay as
`generate` wrote them. The prescreen writes its own folder and a list of states that
`submit` reads.

```bash
mechanet prescreen --calculator mace-mh1 --option device=cuda
mechanet submit --states @campaign/prescreen/suggested_states.txt
```

`submit` shows a preview until you add `--execute`. Without the list, `submit` runs every
start as before: the prescreen is optional, and its suggestion is advice.

## What it checks

Each start is relaxed with the atoms its DFT relaxation would move (the same selective
dynamics), at fixed cell, with the settings the calculator recommends (for the
foundation-potential presets FIRE, to 0.03 eV/Å, in at most 1500 steps; see
[below](#relaxation-settings)) or else MechaNet's defaults (BFGS, 0.05 eV/Å, 300 steps).
`--optimizer`, `--fmax` and `--steps` override them. The relaxed structure then goes through
the topology check of `collect`, with the same bond lengths and hysteresis, and gets one of
these outcomes:

| Outcome | Meaning |
|---|---|
| kept its intermediate | the bonds of the intermediate are still there (protons that only changed places count as kept, as in `collect`) |
| relaxed into another intermediate | the sites now hold another intermediate of the network |
| gave its adsorbate off | the adsorbate left the surface (no bound minimum from this start) |
| changed bonds (would need review) | something changed that matches no intermediate of the network, or the slab itself changed (an atom that is no site is bonded to other metals than in the start); this includes an adsorbate that left with an atom of the surface (a lattice O in the O₂), whose surface left behind is named as a possible new intermediate |
| could not be checked, calculator failed | no verdict |

A `review.json` written for a state's DFT result is not applied to the prescreen's structure.
The changes are described in the same words as in `mechanet review`, for example "H h_m0010
is no longer bonded to O o2_m0010".

## What it suggests

Only redundant starts are left out, among the starts that kept their intermediate. They are
ranked by the calculator's energy, and a start is left out when:

* it relaxed into the same structure as a lower start: the same positions within 0.10 Å and
  the same energy within 5 meV, directly or after a symmetry operation of the slab (a rotation
  or mirror that keeps the fixed atoms, the frequency region and any per-atom MAGMOM in place,
  starting moments within `geometry.symmetry_moment_tolerance_muB` of each other being the same;
  this needs spglib, a dependency of MechaNet). `generate` already writes no two starts that
  are images of each other ([starting structures](../science/starting-structures.md)), so this catches
  different starts that relax into the same minimum;
* it lies more than `--window` (0.20 eV) above the lowest start;
* it is beyond the `--max-per-node` (3) lowest starts.

The summary gives the reason for each. The window is wider than that of `select` (0.10 eV)
because ML energies are less certain than DFT ones.

Every other start is suggested, whatever the potential made of it:

* **A start the potential changed** (it relaxed into another intermediate, gave its adsorbate
  off, or rearranged its sites) stays in the list, even when another start kept the
  intermediate. The potential can be wrong either way, and a change confirmed by DFT is how
  MechaNet finds intermediates the network did not list ([`review --discover`](checking-results.md#a-new-intermediate)).
  When the new arrangement of the sites reads as such an intermediate, the summary names it as a
  possible new intermediate, for example "the sites read as \*OO₆₅ · \*(H₂O)₆₈", so you know in
  advance where a discovery may come from.
* **An intermediate none of whose starts kept it** keeps all of them: dropping it would remove
  every mechanism through it.
* **A start the calculator failed on**, or whose structure could not be checked, is suggested.
* **A distinct start of a kind that no suggested start has** is suggested whatever its energy.
  The kinds are those the campaign built its starts by ([starting structures](../science/starting-structures.md)):
  the H of an adsorbate in a hydrogen bond or free of one, the neighbour it donates that bond to
  (with `hbond_acceptor_variants`), an adsorbate bound end-on or side-on. A start whose H is
  free, or at a neighbour that binds it less, lies higher than the best one by about a hydrogen
  bond, so the window and the cap would otherwise leave out just the starts the campaign added
  on purpose. What the potential relaxes into the same structure as a lower start is still
  left out as a copy.
  `prescreen.json` marks such a start (`kept_for_kind`). A campaign built without kinds
  (`orientation_search.hbond_free_min_A` not set) is suggested as before.

The savings therefore come from copies and from higher-energy orientations of intermediates
that held, not from anything the potential changed.

Relaxing many placements with an ML potential and computing the best with DFT follows AdsorbML
(Lan et al., *npj Comput. Mater.* 2023, [doi:10.1038/s41524-023-01121-5](https://doi.org/10.1038/s41524-023-01121-5)).
AdsorbML discards relaxations in which the adsorbate desorbs, dissociates or changes the
surface, since it computes one adsorption energy. A reaction network keeps them, because
they may be new intermediates.

## What it does not do

The energies only compare starts of one intermediate, which have the same atoms. They are not
used for reaction energies, limiting potentials or Pourbaix diagrams: adsorption energies from
universal ML potentials are not reliably within 0.1 eV of DFT, and differences of that size
decide which mechanism wins.

An ML potential knows no magnetic moments, charges or Hubbard U, and was trained on another
protocol than yours. Two starts that differ only in their spin arrangement look the same to it.
Treat its relaxations as a cheap first look at the geometry, not as a result.

## Calculators

| `--calculator` | What it is |
|---|---|
| `mace-mh1` | MACE-MH-1 on its OMAT head (`omat_pbe`), in float64 (needs `pip install "mace-torch>=0.3.15"`). Options: `head`, `device` (`auto`, `cpu`, `cuda`), `dispersion` (D3, below), `model` (`mh-1`, or the path of a model file, such as an MH-1 fine-tuned on your data), `default_dtype`, and any option of mace-torch's `MACECalculator` (`enable_cueq`, ...) |
| `uma` | UMA through fairchem (needs `pip install "fairchem-core>=2.24"` and access to the gated weights), model `uma-s-1p2p1`, task `oc22`, fairchem's `batch` inference settings. Options: `model` (a name fairchem knows, or the path of a checkpoint file), `task`, `device`, `inference_settings`, `dispersion`, and any option of `pretrained_mlip.get_predict_unit` (`overrides`, ...) |
| `sevennet` | SevenNet-Omni (needs `pip install "sevenn>=0.13"`), modal `oc22`. Options: `model`, `modal` (lower case), `device`, `dispersion`, and any option of `SevenNetCalculator` (`enable_cueq`, ...) |
| `mace-mp` | any MACE foundation potential by name (needs `pip install mace-torch`). Options: `model` (a name mace-torch knows, such as `small`, `medium` or `large`, or the path of a model file; default `medium`), `device` (`cpu` or `cuda`), `default_dtype` (default `float64`, as MACE recommends for relaxations), `dispersion` (D3). No recommended settings: MechaNet's defaults apply |
| `emt` | ASE's effective-medium toy potential, for testing the workflow only |
| `module:callable` | any factory Python can import that returns an ASE calculator, called with the options, for example `mace.calculators:MACECalculator --option model_paths=my.model --option device=cpu` for a fine-tuned MACE model |
| a name a plugin adds | see below; `mechanet plugins` lists the calculators that are loaded, with the settings each recommends |

Options are given as `--option key=value`, repeated, and read as YAML: `--option
dispersion=true` passes `True`, `--option n=3` passes `3`. `--optimizer` chooses ASE's `BFGS`,
`LBFGS` or `FIRE`; without it, the calculator's recommendation, else BFGS.

### Choosing a potential

The three presets are foundation potentials trained on surfaces with adsorbates, with forces
that are the gradient of the energy (so that an optimizer behaves as it should). Which training
data a potential reproduces matters: it reproduces the level of theory of its data, and none
was trained on yours.

| Preset | Model | Level of theory it reproduces | Evidence |
|---|---|---|---|
| `mace-mh1` | MACE-MH-1 (Batatia et al., arXiv:2510.25380), head `omat_pbe` | PBE/PBE+U (OMat24), with surface and molecular data through its other heads | The model card advises this head for surfaces, and its release notes report state-of-the-art accuracy for it across inorganic, organic and surface systems. On the card, with D3 added, its mean absolute error is 0.095 eV on the S24 adsorption set and 0.138 eV on OC20 adsorption |
| `uma` | UMA (Wood et al., arXiv:2506.23971), `uma-s-1p2p1`, task `oc22` | oxide slabs with adsorbates (OC22): spin-polarised PBE, with +U on some transition-metal oxides | Jana et al. (*Discov. Chem.* **3**, 412 (2026)) tested an earlier model, `uma-s-1p1`, with other tasks: with `oc20` it stayed within about 0.1 eV of non-spin-polarised RPBE adsorption energies of CO, NO, O and H on Pt(111) and Pt(110), and with `omat` within about 0.3 eV of spin-polarised PBE+D3 on O-covered IrO₂(110), one case 0.9 eV off left aside (`omat` itself has no dispersion). These are the largest differences over a few cases, not mean errors. With organic molecules on Zn, UMA ranked adsorption energies well after ML relaxations but placed the molecules too far from the surface (Kazhiyev et al., *J. Phys. Chem. Lett.* **17**, 9686 (2026)) |
| `sevennet` | SevenNet-Omni (Kim et al., *Nat. Commun.* **17**, 3432 (2026)), modal `oc22` | the same OC22 data, one channel of a model trained on fifteen datasets | Its authors report state-of-the-art accuracy in cross-domain benchmarks, chemical accuracy for adsorption energies on catalytic surfaces among them (in the preprint, arXiv:2510.11241: a mean absolute error of about 0.06 eV for H, O, OH and CO on five noble metals against PBE, with the channel that did best there). They recommend the `mpa` channel for most PBE(+U) work; `oc22` is chosen here for oxide slabs with adsorbates, and `--option modal=mpa` selects theirs |

`uma` relaxes with fairchem's `batch` inference settings: full single precision, for structures
of mixed composition. `high-precision` has the same precision and is faster while every structure
has one composition: it merges and compiles the model for the first one and falls back to the
general path at the first that differs, as the starts of different intermediates do. fairchem's
`default` trades precision for speed on a GPU. `--option inference_settings=NAME` chooses.

Other UMA tasks: `oc20` (adsorbates on slabs of metals, alloys and compounds with non-metals,
without oxides; RPBE), `omat` (bulk materials; PBE/PBE+U at Materials Project settings), `oc25`
(surfaces in explicit solvent: eight solvents, sampled with a bias towards water, an ion in about
half of the structures; RPBE+D3). `oc22` and `oc25` exist in the UMA 1.2 models only. Of those
use `uma-s-1p2p1`: fairchem's source names an error in the first one, `uma-s-1p2` (a bug in its
composition average breaks extensivity), corrected in `uma-s-1p2p1`.
fairchem lists the tasks a checkpoint has when you ask for one it lacks. Do not compare
absolute energies across potentials, UMA tasks or SevenNet modals: each has its own energy
zero. Within one prescreen only starts of one intermediate are compared, so this never mixes.

Left out, with the reason:

* **MatterSim** ranked first in one benchmark of ML relaxations followed by DFT single points
  (organic molecules on Zn; Kazhiyev et al.), but its README says that it is designed for bulk
  materials, and that results for surfaces and interfaces may be qualitatively right without
  being fit for quantitative analysis. Use it through `module:callable` if you want to try it.
* **EquiformerV2 and GemNet-OC trained on OC22**: their forces are a separate output, not the
  gradient of the energy, and they run only on the retired fairchem 1.x stack. UMA's `oc22`
  task covers the same data with conservative forces.
* **eSEN trained on OC25** (explicit solvent, RPBE+D3): another level of theory from the slabs
  in vacuum that MechaNet builds.

### Relaxation settings

The three presets recommend FIRE, 0.03 eV/Å and 1500 steps. 0.03 eV/Å is the force criterion
of MechaNet's DFT relaxations (`EDIFFG = -0.03` in the `pbe-d3` preset). FIRE and the step
limit are choices made in MechaNet: the limit leaves room for FIRE, which moves the atoms in
many small, damped steps. `--optimizer`, `--fmax` and `--steps` change them, and
`prescreen.json` records which of the three settings were given, recommended or defaults
(`settings.chosen_by`).

### Dispersion

The heads and tasks that the presets use carry no dispersion: OMat24 and OC22 are PBE without it.
`--option dispersion=true` adds D3 with Becke–Johnson damping and PBE parameters, as VASP's
`IVDW = 12` in the `pbe-d3` preset, through torch-dftd (`pip install torch-dftd`) and with its
pair cutoff of 95 bohr (50.3 Å; VASP uses 50.2 Å); `dispersion_cutoff_A` changes it. `mace-mp`
is the exception: it hands `dispersion` to mace-torch, whose pair cutoff is 40 bohr (21.2 Å).
The MACE-MH-1 model card advises D3 for systems with dispersion, and its own surface
benchmarks include it. Whether it brings a potential closer to your DFT has to be tested. Use
it the same way for every start of a campaign.

### Installing

mace-torch pins an e3nn version that fairchem and sevenn do not accept, so each potential needs
an environment of its own, with MechaNet in each (it is light). fairchem-core 2.24 and 2.25 need
Python 3.11 to 3.14, and mace-torch 0.3.17 needs 3.11 or later (0.3.15 and 0.3.16 also run on
3.10, as MechaNet does):

```bash
pip install -e ".[mace]"           # from a clone; or [uma], [sevennet]; add [d3] for dispersion
```

Each calculator loads its model file from the path given as `--option model=PATH`, else from
MechaNet's models folder (`$MECHANET_MODELS`, else `~/.local/share/mechanet/models`), else from
its package, which downloads it on the first run. UMA's weights are gated. As UMA's
documentation says, request access at <https://huggingface.co/facebook/UMA>, create a Hugging
Face token with "Read access to contents of all public gated repos you can access" (a token of
type Read has it), and give it to huggingface_hub with `hf auth login` (`huggingface-cli login`
in older versions) or the `HF_TOKEN` variable: the first prescreen then downloads the model
with it. The token only serves to get the file from Hugging Face: UMA runs on your own
computer. Or, without a token, download the file in your browser while logged in, and put it
in the models folder.

On an HPC system whose compute nodes have no internet, or where you would rather not log in to
Hugging Face there, fill the models folder once: [Model files without internet](recipes/model-files.md)
gives three ways, among them `mechanet models uma --download` with your token, and
`mechanet models` checks what a job would find before you submit.

### Which model file was used

Every preset stores, in each `result.json` and in `prescreen.json`, the model file it loaded,
its SHA-256, the head, task or modal, the device, the dtype and the package versions
(`calculator.model`). A start is relaxed again when any of these changes, so a retrained file
under the same name is not mistaken for the old one. The file is recorded by its official name,
so its copy in the models folder and the package's own download of the same file are one model. Ask for a head the file lacks and
`mace-mh1` stops with the heads it has: mace-torch alone would use another, with only a warning.

## Your own calculator

A calculator that needs more than keyword options, or one you want under a name of your own,
is added by a plugin file. It may recommend relaxation settings (`relax_settings`):

```python
# my_calculators.py
from mechanet.calculators import make_uma


def make_uma_metals(**options):
    return make_uma(task="oc20", **options)  # metal slabs with adsorbates


def register(registry):
    registry.add_calculator(
        "uma-metals",
        make_uma_metals,
        "UMA, task oc20 (metal slabs with adsorbates)",
        relax_settings={"optimizer": "FIRE", "fmax_eVA": 0.03, "steps": 1500},
    )
```

```bash
mechanet prescreen --plugin my_calculators.py --calculator uma-metals --option device=cuda
```

A package can offer a calculator through the `mechanet.calculators` entry-point group instead
([Commands and calculators](../extend/commands-calculators.md#calculators)).

## Files and reruns

In `<campaign>/prescreen/`:

| File | Content |
|---|---|
| `STATE/CONTCAR` | the relaxed structure, atoms in the order of the state's POSCAR |
| `STATE/result.json` | energy, largest remaining force, steps, outcome, the changes found, the calculator, its model file and versions |
| `prescreen.json` | the run: calculator, settings and where each came from, every start, every intermediate, the suggestion, the possible new intermediates, warnings |
| `prescreen.csv` | one row per start |
| `suggested_states.txt` | one state ID per line, for `--states @FILE` |

A start whose POSCAR, calculator (class, versions, options, optimizer, model file and its
SHA-256), force criterion and step limit are unchanged is not relaxed again: changing `--window`
or `--max-per-node` only recomputes the suggestion. `--redo` relaxes everything again; starts
the calculator failed on are always tried again. `--states` and `--families` restrict the run
(the suggestion then covers only those starts).

Most ML potentials print a banner when they load; it goes to stderr, with the progress lines,
so `--json` output stays clean.
