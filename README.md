# MechaNet

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24627797.svg)](https://doi.org/10.5281/zenodo.24627797)

**Automated construction and first-principles evaluation of mechanistic networks in electrocatalysis**

MechaNet is an open-source Python framework for the automated construction and first-principles
evaluation of mechanistic networks in heterogeneous electrocatalysis. Given a surface model, it
identifies the reactive sites and, from a surface Pourbaix diagram of their terminations, the
surfaces that are stable under the operating conditions. On each of these it enumerates the
intermediates, elementary steps and catalytic cycles of the mechanisms proposed in the literature
for the reaction (the oxygen and chlorine evolution reactions are included; others are added as
plugins) and generates the adsorbate configurations of every intermediate. These are computed with
VASP in a staged, restartable workflow on high-performance computing systems, and the free
energies are analysed within the computational hydrogen electrode framework: resting states,
limiting potentials, the descriptor Gmax(U) and the pathway of lowest overpotential across the
network.

![The MechaNet workflow in three bands: set-up on any computer (init, generate, plan, show-cycle); calculations on an HPC system (cluster import, references, submit, status, collect, select and the frequencies); analysis (pourbaix, thermo, plot-profile, pathways, report)](docs/images/workflow.png)

## Install

```bash
pip install "mechanet[plots] @ git+https://github.com/dhernandezcastillo/mechanet.git@v0.2.0a2"
```

MechaNet needs Python 3.10 or newer. VASP and its PAW datasets are not part of it: the
calculations need a licensed VASP installation.
[Install](https://mechanet.readthedocs.io/en/latest/get-started/install.html) covers the extras
and the environment on an HPC system.

## A first network in two minutes

No HPC system is needed to build a network and see what it will cost:

```bash
mechanet examples RuO2_110              # an example slab: RuO2(110)
mechanet init RuO2_110.vasp ruo2 --yes  # find the sites, accept every proposal
cd ruo2
mechanet generate                       # 65 intermediates, 154 steps, 106 cycles, 80 starting structures
mechanet plan                           # what it will cost
mechanet show-cycle aem_m0038_AEM       # one mechanism, as equations
```

## Documentation

**[mechanet.readthedocs.io](https://mechanet.readthedocs.io)**

| Section | What is there |
|---|---|
| [Get started](https://mechanet.readthedocs.io/en/latest/get-started/index.html) | Install, a first network, what you can study |
| [Tutorials](https://mechanet.readthedocs.io/en/latest/tutorials/index.html) | Eight, from a first network on any computer to free energies and a plugin of your own |
| [User guide](https://mechanet.readthedocs.io/en/latest/user-guide/index.html) | A study phase by phase, and recipes for single tasks |
| [Science](https://mechanet.readthedocs.io/en/latest/science/index.html) | What MechaNet computes, and how to read it |
| [Reference](https://mechanet.readthedocs.io/en/latest/reference/index.html) | Every command, setting, file and message |
| [Extend](https://mechanet.readthedocs.io/en/latest/extend/index.html) | New reactions, mechanisms and ML calculators, as plugins |
| [About](https://mechanet.readthedocs.io/en/latest/about/index.html) | What's new, citing, related tools, the roadmap |

## Scope

MechaNet computes thermodynamics under the computational hydrogen electrode: free energies of
proposed intermediates and the descriptors derived from them. It does not compute activation
barriers, rates or constant-potential energetics, and a favourable descriptor does not prove a
mechanism. The DFT calculations run in VASP; ML potentials only pre-screen starting structures.
[Limits](https://mechanet.readthedocs.io/en/latest/science/limits.html) says what else is left
out.

## Citing

If MechaNet helps your work, please cite the software, DOI
[10.5281/zenodo.24627797](https://doi.org/10.5281/zenodo.24627797) for all versions (Zenodo gives each version a DOI of
its own; [CITATION.cff](https://github.com/dhernandezcastillo/mechanet/blob/main/CITATION.cff)), and the
papers behind the mechanisms and descriptors you use; see
[Citing MechaNet](https://mechanet.readthedocs.io/en/latest/about/citing.html).

## Credits

MechaNet was conceived and developed by David Hernández-Castillo under the supervision of
Prof. Kai S. Exner (University of Duisburg-Essen).

**Use of AI tools.** Much of the code, tests and documentation was written with Claude Code (Anthropic), an AI coding
assistant, under the direction of the author, who designed the methods, made the scientific
decisions, checked the results and is responsible for the content.

## License

MIT. See [LICENSE](https://github.com/dhernandezcastillo/mechanet/blob/main/LICENSE).
