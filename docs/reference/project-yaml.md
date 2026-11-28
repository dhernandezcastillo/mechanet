# project.yaml

A project file records every decision of a study. `mechanet init` writes it, you edit it, and
`mechanet generate` turns it into a campaign. Relative paths are relative to the project folder.
The sections that configure calculations are copied into the campaign's `config.json` as written
and completed with the defaults below, so a campaign is complete on its own. Unknown keys are
refused at every level, with the closest known key as a suggestion (`thermodynamics.ph` → did you
mean `pH`?), so typos do not pass silently.

```yaml
mechanet: 1                 # the version of the layout (required, the first line)
name: RuO2_110              # free text, used in the reports
reaction: oer               # oer | cer | a plugin reaction (`mechanet plugins`)
slab: {...}
sites: [...]
scope: {...}
inputs: {...}
vasp: {...}
frequency: {...}
thermodynamics: {...}
cluster: hpc                # a profile name (`mechanet cluster list`) or a path to a profile file
plugins: []                 # local plugin files
# optional: surfaces, geometry, refine, thermo_selection, analysis, topology, origins, notes
```

```{raw} html
<div class="mn-filter-row"><input id="mn-filter" class="mn-filter" type="search" placeholder="Filter the settings…" aria-label="Filter the settings of project.yaml"><span id="mn-filter-count"></span></div>
```

```{include} ../_generated/settings.md
```

{.mn-figcap}
The names and, where the code has them, the defaults are read from MechaNet's code at every
build. The descriptions are written by hand, and the build stops if the code accepts a setting
that has none.
