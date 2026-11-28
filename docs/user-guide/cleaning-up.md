# Cleaning up

:::{admonition} In one paragraph
:class: mn-summary
WAVECAR and CHGCAR files are the largest files of a campaign, and most are needed only until the
next stage has run. `mechanet cleanup` lists those no pending stage needs, with their sizes, and
deletes them only with `--execute`. States with a running job are left alone.
:::

```bash
mechanet cleanup                # dry run: counts the files and bytes (--json lists each file)
mechanet cleanup --execute      # deletes them
```

A WAVECAR/CHGCAR is listed only when no pending stage needs it (for example `02_final/CHGCAR`
once `04_static` is accepted in the final protocol, `04_static/WAVECAR` once `05_freq` is
complete). With `vasp.restart: carry`, `01_loose/CHGCAR` is kept until `02_final` is complete.
With `vasp.first_loop_nelm` it is kept until `01_loose` is complete, and the density of a
first loop that stayed with an archived attempt is listed once no attempt waits to take that
loop over. States with a running job are skipped. `--states`, `--families` and `--selected` restrict the
scope.

Restart files are not part of the records that make a result acceptable, so deleting one after
the stage that needs it has been accepted changes nothing
([records in a stage folder](../reference/stages.md#records-in-a-stage-folder)). The bulky
outputs of accepted displacement units are removed as each unit is accepted
(`frequency.prune_unit_outputs`), and `cleanup` lists any that were kept.
