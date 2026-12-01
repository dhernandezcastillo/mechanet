# Install

:::{admonition} In one paragraph
:class: mn-summary
MechaNet is a Python package for Python 3.10 or newer. `pip` installs the command `mechanet`
with everything it needs to inspect slabs, build networks and analyse results, on your computer as
on an HPC system. Extras add the figures (`plots`) and the ML potentials of pre-screening (`mace`,
`uma`, `sevennet`, `d3`). VASP and its PAW datasets are not part of MechaNet: the calculations
need a licensed VASP installation on an HPC system with SLURM, and there MechaNet must be installed in an
environment that the compute nodes can see.
:::

## With pip

```bash
$ pip install "mechanet[plots]"
```

Until the first release is on PyPI, install it from the repository, at the tag of a version:

```bash
$ pip install "mechanet[plots] @ git+https://github.com/dhernandezcastillo/mechanet.git@v0.2.0a2"
```

MechaNet brings numpy, ase, spglib, networkx and pyyaml. It is tested with Python 3.10 to 3.13
on Linux, and with Python 3.12 on Windows and macOS for everything that runs on any computer
(inspection, generation, pathways, analysis); the calculations run on an HPC system with SLURM.

## Extras

| Extra | Adds | What for |
|---|---|---|
| `plots` | matplotlib | The figures: `mechanet plot-profile`, and `mechanet pourbaix` with `--plot` or `--figures` |
| `mace` | mace-torch | The calculators `mace-mp` and `mace-mh1` of `mechanet prescreen` |
| `uma` | fairchem-core | The calculator `uma` |
| `sevennet` | sevenn | The calculator `sevennet` |
| `d3` | torch-dftd | D3 dispersion with an ML potential (`--option dispersion=true`) |
| `test` | pytest, matplotlib | The test suite ([Contributing](../about/contributing.md)) |
| `docs` | Sphinx and its extensions | These pages ([Contributing](../about/contributing.md)) |

Everything else works without extras, the calculator `emt` of `prescreen` included (it comes
with ASE, and is for tests, not for chemistry). Install one ML potential per environment:
mace-torch pins a version of e3nn that fairchem and sevenn do not accept, so each potential
needs an environment of its own, with MechaNet in each. From a clone of the repository:

```bash
$ pip install -e ".[mace]"
```

[Pre-screening](../user-guide/prescreening.md#installing) gives the Python versions each
potential needs, and where its model file comes from.

## On the HPC system

Install MechaNet in an environment that the compute nodes see, for example a virtual
environment on a shared file system. Each job runs MechaNet with the Python named by `python:`
in the cluster profile, else with the Python that ran `mechanet submit` (by its absolute path);
`MECHANET_PYTHON` in the environment of a job overrides both. Without a `python:` line, submit
from the environment in which MechaNet is installed.

VASP is run with the command of your cluster profile, which `mechanet cluster import` reads
from a job script that already runs VASP on your HPC system: [Tutorial 3](../tutorials/cluster.md)
goes through it, and [Running on an HPC system](../user-guide/cluster.md) explains the job script
MechaNet writes. For pre-screening on compute nodes without internet, put the model file of the
potential in MechaNet's models folder first:
[Model files without internet](../user-guide/recipes/model-files.md).

## Check that it works

```bash
$ mechanet --version
$ mechanet examples
$ mechanet plugins
```

`mechanet --version` prints the version, {{ version }} for these pages. `mechanet examples`
lists the three example slabs that come with the package, and `mechanet plugins` the reactions,
reservoir species, mechanism families, adsorbates, calculators, literature records and commands that
loaded. Every command takes `--help`.

:::{admonition} Check
:class: mn-check
On the HPC system, `mechanet --version` answers on the login node with the environment activated.
:::

Next: [a network in two minutes](quick-start.md).
