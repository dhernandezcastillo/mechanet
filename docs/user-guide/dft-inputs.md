# DFT inputs

:::{admonition} In one paragraph
:class: mn-summary
Every structure runs through VASP stages built from three files in `inputs/`: `INCAR_loose` for the
loose relaxation, `INCAR_final` for every later stage, and one `KPOINTS`. MechaNet sets only the
tags the chain of stages needs, plus MAGMOM and the DFT+U arrays of each structure; every other tag
is used as you wrote it. Hubbard U, starting moments, PAW datasets and extra tags live under `vasp:`
in `project.yaml`. Settle them before the first structure is prepared: from then on it keeps its
inputs.
:::

## The templates

`mechanet init` writes the two INCAR files from the `pbe-d3` preset: PBE with D3(BJ) dispersion,
500 eV, spin-polarised, a dipole correction along the surface normal, and looser thresholds in
`INCAR_loose`. `KPOINTS` is a Γ-centred mesh with points at most 0.25 Å⁻¹ apart (2π included) and
one point along the vacuum; for the RuO2(110) example:

```text
Gamma-centred mesh, 0.25 1/A spacing (mechanet init; review for your system)
0
Gamma
5 4 1
0 0 0
```

Review all three for your system. For your own protocol, give both INCAR files, and a KPOINTS if you
like, to `init`, or replace the files in `inputs/` before `mechanet generate`:

```bash
mechanet init RuO2_110.vasp ruo2 --incar-loose INCAR_loose --incar-final INCAR_final --kpoints KPOINTS
```

## What MechaNet sets

`01_loose` and `02_final` start from atomic densities (ISTART 0, ICHARG 2); `02_final` writes the
charge density and no WAVECAR, with LMAXMIX 4 (6 with f elements). `04_static` and `05_freq`, the
single point and the displacements, take EDIFF and NELM from `frequency:`. Every stage gets MAGMOM
and the LDAU arrays of its structure, from the settings below. With `vasp.restart: carry`, as `init`
writes it, a run that follows another sets ISTART, ICHARG and MAGMOM when it starts
([the electrons at a restart](../science/stages.md#the-electrons-at-a-restart)).
[Stage settings and records](../reference/stages.md#the-incar-of-each-stage) lists every tag.

## Tags for every stage or for one

```yaml
vasp:
  common_overrides: {NCORE: 16, KPAR: 2}         # every stage
  stage_overrides: {01_loose: {PREC: Accurate}}   # one stage
```

Parallelisation tags belong in `common_overrides`. `init` writes the `stage_overrides` line above
when the templates differ in a tag that sets the FFT grids: `01_loose` then runs on the grids of
`02_final`, so that, with `restart: carry`, `02_final` can start from its charge density; without it
the loose stage is cheaper and hands on only the moments. In the `final` protocol that `init`
writes, `04_static` and `05_freq` keep the Hamiltonian of `02_final`: an override for them, or for
`02_final` alone, may change only restart, convergence, algorithm, symmetry, ionic-step, output and
parallelisation tags. Anything else is refused:

```text
ERROR: frequency.central = 'final' computes the Hessian with the 02_final Hamiltonian, but 04_static differs from 02_final in ENCUT: 02_final 520, 04_static 500. Remove the override, or use frequency.central = 'refine' (03_refine re-relaxes with the frequency settings).
```

## Hubbard U

For oxides and fluorides of Co, Cr, Fe, Mn, Mo, Ni, V and W, `init` offers the Materials Project U;
RuO2, IrO2 and Pt get none. `init --dft-u` takes `ELEMENT=U` in eV (`U:L` or `U:L:J` to set L and J,
`none` for no U), or you write the map yourself:

```yaml
vasp:
  dft_u: {Ir: {L: 2, U: 2.0, J: 0}}    # the form only: choose U for your system
```

MechaNet adds LDAU .TRUE. and LDAUTYPE 2 when the template has no LDAU tag, and writes LDAUL, LDAUU
and LDAUJ for the elements of each structure; an element not listed gets no U. With `dft_u: null`
the LDAU tags of the templates apply.

## Starting magnetic moments

`vasp.magmom_by_element` gives one moment per element; `init` proposes high-spin values, for
RuO2(110) `{O: 0.0, Ru: 1.0, H: 0.0}`, and 0 for every element the adsorbates of the reaction bring
(those of its reservoir species: Cl for CER, C for CO2 reduction, N for nitrogen reduction).
`vasp.magmom_by_id` sets single atoms and wins over the element, and `vasp.magmom_default` covers
elements the map leaves out. With your own INCAR templates, `init` reads a MAGMOM list in them
(one value per atom of the bare slab) into these maps: one moment per element, atom by atom for an
element with an up/down pattern, 0 for the atoms adsorbates add. With neither map, MAGMOM comes
from the templates, and a list fits only the structures with that many atoms (`generate` warns):

```text
ERROR: MAGMOM of the 01_loose template has 48 values for the 49 atoms of n_m0038O_d0b786__v1: a list fits only the structures with that many atoms. Set vasp.magmom_by_element (or vasp.magmom_by_id) in project.yaml and generate the campaign again
```

Atoms that a lattice translation maps onto each other must start alike, within
`geometry.symmetry_moment_tolerance_muB` (0.05 μB), or the translation merges no intermediates. On
RuO2(110), `magmom_by_id: {a0038: 2.0}` alone gives

```text
  a lattice translation of the slab (0.5, 0, 0 of its cell vectors) is not used: the starting moments of 2 atoms differ from those of their images by more than geometry.symmetry_moment_tolerance_muB = 0.05 muB (a0038: 2.0, a0046: 1.0). Intermediates on the sites it relates are computed one by one
```

and `{a0038: 2.0, a0046: 2.0}` keeps the translation.

## PAW datasets

`vasp.potcar_variants` names the dataset of each element; `init` proposes the Materials Project
choices (`{O: O, Ru: Ru_pv, H: H}` here), and `--potcar-variants Ru=Ru_sv` changes one of them. The
library is `vasp.potcar_dir` (`init --potcar-dir DIR`), or else the `potcar_dir` of the cluster
profile; each dataset is read from `<potcar_dir>/<dataset>/POTCAR`. MechaNet ships no PAW data;
assemble the POTCARs on the HPC system:

```bash
mechanet prepare --potcars
```

It checks that each file is one complete PAW dataset of its element, under the name asked for, and
stores one POTCAR per combination of elements, with its provenance, in `<campaign>/potcars/`. Jobs
do the same when they start, so this is a check before you submit. The
[molecular references](../tutorials/cluster.md#4-compute-the-molecular-references) need the same
datasets.

## What is fixed, and when

`mechanet generate` copies the settings and the templates into the campaign, so a later edit of
`project.yaml` or `inputs/` reaches only the next campaign. A structure is prepared by
`mechanet prepare`, by a preview of `mechanet submit` once a cluster profile is set, or by its job. Its
`plan.json` then fixes the INCAR of every stage (MAGMOM, U and NCORE included), the KPOINTS,
`frequency.central`, `vasp.restart`, `vasp.carried_moment_factor` and whether `vasp.first_loop_nelm`
is on; a POTCAR in place is never replaced. A change is refused:

```text
ERROR: Prepared protocol changed for ref; use a new campaign to preserve provenance
```

The attempt budgets and the step limit of `first_loop_nelm` (in the campaign's `config.json`) and
the cluster profile (`mechanet cluster use`) can still change. `mechanet prepare --states ref`
writes the stage INCARs of the reference surface into `campaign/states/ref/`, for you to read before
anything runs.

Related: [stage settings and records](../reference/stages.md#the-incar-of-each-stage) · [how a structure is computed](../science/stages.md) · [running on an HPC system](cluster.md) · [project.yaml](../reference/project-yaml.md#vasp)
