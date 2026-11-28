# Reference

Every command, setting, plugin and source, exact and complete. Most of it is written from
MechaNet's code at every build, and the build stops when the code has a command, setting or
section that these pages do not describe.

::::{grid} 1 2 3 3
:gutter: 2

:::{grid-item-card} {octicon}`terminal` Commands
:link: commands/index
:link-type: doc

One page per command, with what it can touch: reads only, writes files, submits jobs.
:::
:::{grid-item-card} {octicon}`file-code` project.yaml
:link: project-yaml
:link-type: doc

Every setting with its type, unit and default, filterable.
:::
:::{grid-item-card} {octicon}`package` Plugin catalog
:link: plugin-catalog
:link-type: doc

Reactions, species, families, adsorbates, calculators.
:::
:::{grid-item-card} {octicon}`code` Python API
:link: python-api
:link-type: doc

The plugin interface.
:::
:::{grid-item-card} {octicon}`file-directory` Files and folders
:link: files
:link-type: doc

Every file of a project: who writes it, when, and which ones you edit.
:::
:::{grid-item-card} {octicon}`book` Glossary
:link: glossary
:link-type: doc

Sixty-one terms with exact meanings, each with where to learn more.
:::
:::{grid-item-card} {octicon}`alert` Messages
:link: messages
:link-type: doc

What a message means, and what to do about it.
:::
:::{grid-item-card} {octicon}`stack` Stage settings and records
:link: stages
:link-type: doc

The INCAR tags of every stage, the overrides refused, and what a stage folder records.
:::
:::{grid-item-card} {octicon}`checklist` Cheat sheet
:link: cheat-sheet
:link-type: doc

The commands and files of a study on one page.
:::
::::

```{toctree}
:caption: Pages
:maxdepth: 1

commands/index
project-yaml
plugin-catalog
python-api
files
glossary
stages
messages
cheat-sheet
```
