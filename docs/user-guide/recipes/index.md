# Recipes

Short answers to single tasks, for someone who knows the basics. Each says when you need it,
what to do, and where the details are.

## Setting up

::::{grid} 1 2 2 2
:gutter: 2

:::{grid-item-card} A site that init missed, or a wrong one
:link: missing-site
:link-type: doc

Add, drop or correct sites in project.yaml before generate.
:::
:::{grid-item-card} Hubbard U and starting moments
:link: hubbard-u-moments
:link-type: doc

DFT+U values and starting moments, set before the campaign is built.
:::
:::{grid-item-card} A slab that already carries adsorbates
:link: carried-adsorbates
:link-type: doc

Start from a termination that holds OOH, Cl or another group on its sites.
:::
::::

## Running

::::{grid} 1 2 2 2
:gutter: 2

:::{grid-item-card} Compute the molecular references
:link: references
:link-type: doc

H2, H2O and Cl2 with your slab's protocol, collected into references.yaml.
:::
:::{grid-item-card} Other magnetic solutions of a finished structure
:link: spin-starts
:link-type: doc

Start finished structures again from other moments, one metal at a time (`generate --spin`).
:::
:::{grid-item-card} Limit the jobs at once
:link: limit-jobs
:link-type: doc

A cap on the campaign's jobs in the queue, and a refill that keeps it full.
:::
:::{grid-item-card} HPC systems that refuse sbatch from compute nodes
:link: login-node-refill
:link-type: doc

Let a login node keep the queue filled.
:::
:::{grid-item-card} Change the cluster settings of a campaign
:link: cluster-settings
:link-type: doc

Another walltime, other modules or another VASP command for a campaign.
:::
:::{grid-item-card} A submission whose outcome is unknown
:link: unknown-submission
:link-type: doc

Find out whether sbatch queued the job, and tell MechaNet.
:::
:::{grid-item-card} Retry a failed structure
:link: retry-failed
:link-type: doc

Read why a run failed, then run it again with the same settings.
:::
:::{grid-item-card} Frequencies for a few cycles only
:link: few-cycles
:link-type: doc

Frequencies only for the structures of the cycles that matter.
:::
:::{grid-item-card} Free disk space
:link: free-disk
:link-type: doc

Delete the WAVECAR and CHGCAR files that no pending stage needs.
:::
::::

## ML potentials and other tools

::::{grid} 1 2 2 2
:gutter: 2

:::{grid-item-card} Model files without internet
:link: model-files
:link-type: doc

One copy of each ML model, read by every job.
:::
:::{grid-item-card} UMA with a Hugging Face token
:link: uma-token
:link-type: doc

Access to UMA's gated model file.
:::
:::{grid-item-card} jobflow, AiiDA or your own script
:link: other-workflows
:link-type: doc

Drive the stages from a workflow engine.
:::
::::

## Analysis

::::{grid} 1 2 2 2
:gutter: 2

:::{grid-item-card} Another potential, pH or temperature
:link: potential-ph-temperature
:link-type: doc

Other analysis conditions, without new DFT.
:::
:::{grid-item-card} Tables in a spreadsheet
:link: spreadsheet
:link-type: doc

The CSV tables of the analysis, and JSON from every command.
:::
:::{grid-item-card} Figures for a paper
:link: paper-figures
:link-type: doc

Free-energy profiles and Pourbaix diagrams as PNG and SVG.
:::
:::{grid-item-card} CER against OER selectivity
:link: cer-vs-oer
:link-type: doc

Two projects on one slab, compared at the same potentials and pH.
:::
::::

```{toctree}
:hidden:

missing-site
hubbard-u-moments
carried-adsorbates
references
spin-starts
limit-jobs
login-node-refill
cluster-settings
unknown-submission
retry-failed
few-cycles
free-disk
model-files
uma-token
other-workflows
potential-ph-temperature
spreadsheet
paper-figures
cer-vs-oer
```
