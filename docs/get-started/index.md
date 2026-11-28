# Get started

Install MechaNet, build a first network on your computer, and see what it can study.

```bash
$ pip install "mechanet[plots]"
$ mechanet examples RuO2_110
$ mechanet init RuO2_110.vasp ruo2 --yes
$ cd ruo2
$ mechanet generate
$ mechanet plan
```

For the RuO2(110) example, `generate` builds {{ n_intermediates }} intermediates, {{ n_steps }}
steps and {{ n_cycles }} catalytic cycles ({{ n_unique }} of them unique by symmetry), with
{{ n_starts }} starting structures for VASP. These numbers come from a build of the example with
MechaNet {{ snapshot_version }}.

## MechaNet in one picture

```{raw} html
:file: ../_generated/method.html
```

{.mn-figcap}
The method in seven steps, from your slab to the answers, in the three places a study runs. Under
each step is the command that does it; each box opens its page in [Science](../science/index.md).

## The pages

::::{grid} 1 3 3 3
:gutter: 3

:::{grid-item-card} {octicon}`download` Install
:link: install
:link-type: doc

pip, the extras for figures and ML potentials, an environment on the HPC system, and a check that
it works.
:::

:::{grid-item-card} {octicon}`zap` Quick start
:link: quick-start
:link-type: doc

A network in two minutes: an example slab, `init`, `generate`, `plan` and `show-cycle`.
:::

:::{grid-item-card} {octicon}`checklist` What you can study
:link: what-you-can-study
:link-type: doc

Reactions, mechanism families, kinds of slabs, and what is out of scope.
:::
::::

```{toctree}
:hidden:

install
quick-start
what-you-can-study
```
