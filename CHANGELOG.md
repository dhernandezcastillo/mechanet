# Changelog

## Unreleased

- **The method card names the water pressure and the tabulated corrections (card schema 4).**
  `thermodynamics.water_equilibrium_pressure_bar` and `thermodynamics.electronic_mode_corrections`
  are in its `thermodynamics` block, so a change of either after the first submission shows. A
  card frozen by an older MechaNet is compared without them, with a note.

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
