# Changelog

## 0.2.0a3 (2026-12-10)

Other magnetic solutions of the structures a project has computed: `mechanet generate --spin`
starts finished structures again at their relaxed positions from other starting moments, one
start per metal and moment, and `mechanet record` files what the starts reach under the pattern
of each structure. Still an alpha: commands, settings and file formats may change before 0.2.0.

- **Other magnetic solutions of a finished structure: `generate --spin`.** Every start begins from
  the moments of project.yaml, so the magnetic solution a structure reaches is not sampled. A spin
  campaign (`<project>/spin`) starts finished structures of the project again at their relaxed
  positions, from other moments:
  - `--spin CAMPAIGN/STATE_ID` names a structure (repeat for more), or `candidates` every
    structure the candidates of the last `record --window` take their energy from.
  - `--moments Ru=3,1,0` gives the sizes to try per element; `--metals` the atoms varied, one at
    a time (default: the metals of the open-metal sites); `--lower` only sizes below the moment
    an atom has. A size within `analysis.moment_change_muB` of that moment gets no start.
  - Every other atom starts from the moment it ended with, times `vasp.carried_moment_factor`.
  - `--count` reads each structure as the build does and lists the starts, or why a structure gets
    none; it builds nothing. A campaign with no start at all is refused with the reasons.
  - A start is named `<node>__m` and a short hash of its structure and moments: two spin campaigns
    never give two different starts one name.

  Each start is the structure as it was found, its atoms named by the places they hold, built as
  the pattern it shows; state.json holds its moments (`starting_moments`), from which MAGMOM is
  written, and the method card says so. The slab as given gets no start. `mechanet record` files
  what the starts reach under the pattern of the structure, and `generate --on ID --from spin`
  starts a campaign from the lowest of them.
- Installation from the repository, until MechaNet is on PyPI:
  `pip install "mechanet[plots] @ git+https://github.com/dhernandezcastillo/mechanet.git@v0.2.0a3"`.

## 0.2.0a2 (2026-12-01)

What a project has computed, in one place, and used: `mechanet record` files every finished
relaxation of every campaign once and draws one surface Pourbaix diagram from all of them; a
coverage computed in rounds builds only the surfaces no campaign has started; a campaign for a
mechanism takes over the structures the project already holds. Still an alpha: commands,
settings and file formats may change before 0.2.0.

- **What a project has computed: `mechanet record`.** It reads every campaign of a project and
  files every finished relaxation once:
  - under the pattern of the sites it relaxed into, whatever its start was built as. Copies
    shifted by a lattice translation of the slab count as one pattern.
  - within that pattern, under the minimum it reached. Two structures are the same minimum only
    when their energies, atoms and local moments all agree, within the limits `select` merges
    duplicates with.

  A calculation copied with `generate --from` counts once. Patterns whose every start relaxed into
  another, and patterns still waiting for a start, are listed. Campaigns built with other DFT
  inputs form groups of their own. The command writes `record/record.json`, `patterns.csv` and
  `structures.csv` and changes no campaign. A campaign not collected yet counts with its starts.
  Campaigns compare when their energy surfaces are the same: slab, sites, KPOINTS, the INCAR of
  02_final as it runs in the tags that set the energy surface (KPAR, NCORE, NELM, EDIFF, ALGO,
  LWAVE, MAGMOM, ... do not count), `vasp.dft_u` and `vasp.potcar_variants`.

  The record also:
  - counts the patterns attempted (built with a start), observed (holding a structure) and
    observed only (reached by starts built as other patterns);
  - names, for each structure, what its start was built from and the kind of start, and for
    each pattern the structure its energy comes from;
  - marks the patterns that lie outside the site states the coverage campaigns declare (water on
    a metal when the coverage lists O and OH): they compete, but nothing is built around them
    without a decision;
  - lists the campaigns it read with the sha256 of the files read from them; `--only DIR` reads
    the campaigns named and no other.

  With `--window LO:HI` it draws the surface Pourbaix diagram of each group from all its
  campaigns, at the level of `pourbaix --screening`, and lists the candidates
  (`record/candidates.csv`). It draws it twice: from the structures `collect` accepts, and with
  the held structures as well (except those whose reading rests on one number), and says what
  they change. From one campaign alone it gives what `pourbaix --screening` gives for it.

- **A coverage campaign asks the record before it is built (rounds).** `generate --coverage`
  leaves out every surface that a comparable campaign of the project has already started or
  computed, under any shifted name: one it holds a structure of (built as it, arrived from another
  start, or held), one with a start still running, one whose every start relaxed elsewhere. Such a
  surface stays in the network, marked `known_elsewhere`, with no start. `--count` says how many
  are known and how many are new; `generate` refuses when nothing new is left; `--build-known`
  builds everything as before. A round is a new campaign: the record joins them, and the
  `pourbaix` of a round alone points to `mechanet record --window`.

- **A campaign for a mechanism takes over what the project computed.** `generate` (and
  `generate --on` without `--coverage`) represents each intermediate by the lowest structure the
  comparable, collected campaigns of the project hold (`docs/planned.md`, copied-intermediates,
  now from every campaign instead of the one of `--from`). A structure that a start built as
  another intermediate relaxed into, lower than the intermediate's own calculations by more than
  5 meV, gives it one start at its renamed positions. Otherwise its own calculations are copied
  from whichever campaign holds them. The build report says what was taken over
  (`taken_over`); `--build-known` takes over nothing but the copies of `--from`.

- **`prepare` keeps a copied calculation that differs from its campaign only in tags that leave
  the energy surface alone** (KPAR, NCORE, NELM, EDIFF, ALGO, LWAVE, MAGMOM, ...; the set of
  `vasp.ENERGY_SURFACE_FREE_TAGS`, which the record uses too). Before, any difference refused it,
  so that a campaign on a surface could not reuse the calculations of the coverage once the
  parallelization changed. The copy keeps its `plan.json` and INCARs, a later stage of it runs
  with them, and `prepare` names the tags that differ (`copies_kept`). Any other difference is
  still refused.

- **A range that starts with a minus sign is read as the value of its option** on every Python
  version: `--window -0.2:0.2`, `--potential -0.5:2.5`, `--at-potential -0.2,0,0.2`. Before
  Python 3.14 such a value was taken for an option, and the command stopped with "expected one
  argument" (`--window=-0.2:0.2` worked).

- **The method card names the water pressure and the tabulated corrections (card schema 4).**
  `thermodynamics.water_equilibrium_pressure_bar` and `thermodynamics.electronic_mode_corrections`
  are in its `thermodynamics` block, so a change of either after the first submission shows. A
  card frozen by an older MechaNet is compared without them, with a note.
- Installation from the repository, until MechaNet is on PyPI:
  `pip install "mechanet[plots] @ git+https://github.com/dhernandezcastillo/mechanet.git@v0.2.0a2"`.

## 0.2.0a1 (2026-11-28)

The first public release of MechaNet, as an alpha: the workflow is complete, documented and
tested on Linux, macOS and Windows, but commands, settings and file formats may still change
before 0.2.0. Every change will be listed here.

- **The surface first.** `init` finds the vacuum, the active side, the reactive sites and the
  symmetry of a slab and writes a project; a coverage campaign (`generate --coverage`) and the
  surface Pourbaix diagram of the terminations (`pourbaix`) show which surfaces are stable under
  the operating conditions, and the mechanism campaign runs on the one you pick.
- **The network of proposed mechanisms.** `generate` enumerates the intermediates, elementary
  steps and catalytic cycles of the mechanism families proposed in the literature: the oxygen
  evolution reaction (adsorbate evolution, surface-bridge, coupling, bifunctional, hydrated and
  Walden families) and the chlorine evolution reaction are built in, and other reactions,
  mechanisms and adsorbates come as plugins. It writes the symmetry-reduced starting structures
  of every intermediate; `plan` gives the cost and the method card, `cycles` and `show-cycle`
  the cycles.
- **Pre-screening with ML potentials.** `prescreen` relaxes the starts with EMT, MACE-MP,
  MACE-MH-1, UMA or SevenNet before any DFT and suggests which to compute; `models` says where
  the model files are.
- **VASP on an HPC system.** Staged, restartable SLURM jobs (`cluster`, `prepare`, `submit`,
  `refill`, `status`, `cleanup`), the molecular references (`references`), quality checks of
  every result (`collect`), a review of what a relaxation turned an intermediate into
  (`review`), and the variants that continue to the frequencies (`select`).
- **Analysis under the computational hydrogen electrode.** Free energies, resting states,
  limiting potentials and Gmax(U) (`thermo`), free-energy profiles (`plot-profile`), the
  pathway of lowest limiting potential across the network (`pathways`) and a report of the
  whole campaign (`report`).
- **Documentation** at [mechanet.readthedocs.io](https://mechanet.readthedocs.io): eight
  tutorials, a user guide, the science behind each step, and a reference of every command,
  setting, file and message.
- Installation from the repository, until MechaNet is on PyPI:
  `pip install "mechanet[plots] @ git+https://github.com/dhernandezcastillo/mechanet.git@v0.2.0a1"`.
