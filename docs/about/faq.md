# Questions and answers

:::{admonition} In one paragraph
:class: mn-summary
The questions people ask first, each with a short answer and the page that explains it, in
four groups: before you start, running a campaign, results, and extending MechaNet. What a
message of MechaNet means, and what to do about it, is in [Messages](../reference/messages.md);
the commands and files of a study are on one page in the [cheat sheet](../reference/cheat-sheet.md).
:::

## Before you start

### Do I need an HPC system to try it?

No. Finding the sites of a slab, building the network and its starting structures, counting
what the calculations would cost, reading the cycles and searching the network for pathways all
run on any computer: the [quick start](../get-started/quick-start.md) builds a network in two
minutes. SLURM and VASP are needed only to run the calculations, and nothing is submitted
without `--execute`.

### Can I use my own slab?

Yes: a POSCAR, or any format ASE reads, with a three-dimensional cell (slab plus vacuum).
`mechanet inspect SLAB` shows what MechaNet finds in it (vacuum,
active side, fixed region, reactive sites) without creating anything, and
`mechanet init SLAB FOLDER` makes the project; check the site map before you go on.
[Tutorial 2](../tutorials/own-slab.md) starts from a slab of your own, and
[Setting up a project](../user-guide/setting-up.md) shows how to correct sites, roles and
regions.

### Which DFT codes does it run?

VASP, in a staged protocol that continues after time limits
([stages](../science/stages.md)). ML potentials such as MACE, UMA and SevenNet only
pre-screen the starting structures: their energies are not used for reaction energies
([pre-screening](../user-guide/prescreening.md)). The stages can also be driven by a workflow
engine instead of MechaNet's own runner
([jobflow, AiiDA or your own script](../user-guide/recipes/other-workflows.md)).

### Which reactions can it study?

Oxygen and chlorine evolution are built in, each with its mechanism families, and a plugin adds
any other reaction: the repository has examples for hydrogen evolution, CO2 reduction to CO and
nitrogen reduction. [What you can study](../get-started/what-you-can-study.md) gives the
reactions, the families and the kinds of slabs.

### Does it compute barriers or rates?

No. MechaNet computes thermodynamics under the computational hydrogen electrode: free energies,
limiting potentials and overpotentials, Gmax(U) and resting states. Activation barriers, rates,
microkinetics and constant-potential energetics are outside it; the family `oo_oo` writes
seeds for a transition-state search but runs none. [Limits](../science/limits.md) lists what
is not included.

### Does it run on Windows or macOS?

Yes, for everything that runs on any computer: inspection, generation, pathways and analysis are
tested on Windows and macOS too. The calculations run on an HPC system with SLURM.
[Install](../get-started/install.md) gives the Python versions and the extras.

## Running a campaign

### How many structures will my slab need?

`mechanet plan` says it before any DFT: the intermediates, the starting structures, the
relaxation jobs and an estimate of the frequency displacements, and the node-hours once a pilot
has run. With the families built by default, RuO2(110) needs {{ n_starts }} starting
structures for {{ n_intermediates }} intermediates.
[Choosing the scope](../user-guide/scope.md#see-the-cost-before-any-dft) gives what each scope
costs on that slab, and how to build less.

### What happens when a job reaches its time limit?

The stage continues from its last ionic step when you run the same
`mechanet submit ... --execute` again, without `--retry`, up to 8 times per stage
(`vasp.max_continuations`). A
failed attempt is run again only with `--retry`, two attempts in all (`vasp.max_attempts`).
Repeating the same submit command is always safe: what is finished is skipped.
[When runs stop](../user-guide/when-runs-stop.md) explains both cases.

### What if a structure changes during its relaxation?

`mechanet collect` reads every finished relaxation and says what the structure became: still
its intermediate, another intermediate of the network (its energy then counts there), no bound
minimum (a molecule left the surface or formed on it), or a change that needs your review.
`mechanet review` lists the structures that give their intermediate no energy, and records
your decision: accept it, assign it to another intermediate, or add it as a new one with
`--discover`. [Checking results](../user-guide/checking-results.md) goes through the outcomes.

### Can I run only a few cycles?

Yes. `mechanet generate --families aem,bifunctional` builds only those families, and the scope
can also be narrowed by sites and pairs ([Choosing the scope](../user-guide/scope.md)).
`mechanet submit --families aem` or `--states @FILE` submits only some structures, and
`mechanet select --cycles @cycles.txt` sends to the frequencies only the structures of the
cycles you name ([frequencies for a few cycles](../user-guide/recipes/few-cycles.md)).

### Can I pre-screen the starts with an ML potential?

Yes ([Tutorial 7](../tutorials/prescreening.md)): `mechanet prescreen --calculator mace-mp` relaxes every start with the potential, checks
each as a DFT result would be checked, and suggests the starts worth DFT; nothing in the
campaign changes. A start that the potential changed is kept, because DFT may find a new
intermediate in it. [Pre-screening](../user-guide/prescreening.md) lists the calculators and
how to install them.

## Results

### What does it compute from the energies?

`mechanet thermo` gives the free energy of every intermediate, step and cycle, the limiting
potentials, overpotentials, Gmax(U) and resting states, and the magnetic moments along each
cycle. `mechanet pathways --rank` finds the route of lowest limiting potential over every
cycle of the network, and `mechanet pourbaix` the most stable computed termination over pH and
potential. [Analysis](../user-guide/analysis.md) shows each, and
[The method in brief](../science/overview.md) what each number means.

### Can I see the results at another potential, pH or temperature?

Yes, without new DFT: the energies and frequencies stay as they are, and the analysis is run
again under the new conditions
([another potential, pH or temperature](../user-guide/recipes/potential-ph-temperature.md)).

### Can I get the numbers into a spreadsheet?

Yes: the analysis writes its tables as files that a spreadsheet or a notebook reads
([tables in a spreadsheet](../user-guide/recipes/spreadsheet.md)), and every command prints
JSON with `--json`.

### How do I cite it?

Cite the software in the version that ran your study, and the papers behind the mechanisms and
methods you report: [Citing MechaNet](citing.md) gives both, and how to find them in your
campaign.

## Extending

### Can I add a reaction?

Yes, as a plugin: its reservoir species, the reaction, its adsorbates and its mechanism
families, without a change to MechaNet itself. Placement, the DFT stages, the checks of relaxed
structures, thermodynamics, pathways and Pourbaix diagrams then work for it as for oxygen
evolution. [Tutorial 8](../tutorials/plugin.md) writes such a plugin for hydrogen evolution,
and [Extend](../extend/index.md) explains every part.

### Can I add a mechanism?

Yes: a mechanism family is a short Python function that writes intermediates, steps and cycles
for every site or pair of sites it applies to, with the papers it follows.
[Tutorial 5](../tutorials/other-reactions.md#5-write-a-mechanism-family) writes one.

### Can I use another ML potential?

Yes: `mechanet prescreen --calculator module:callable` takes any factory that returns an ASE
calculator, and a plugin can add one under a name of its own
([calculators](../user-guide/prescreening.md#calculators),
[your own calculator](../user-guide/prescreening.md#your-own-calculator)).

### Can I contribute?

[Contributing](contributing.md) gives the tests, the style checks and how to build these
pages; open design questions and planned changes are on the [roadmap](roadmap.md).
