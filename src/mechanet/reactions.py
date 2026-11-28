"""Reactions: reservoir species, net stoichiometry and the rules that balance each step.

Every edge of a network exchanges atoms and electrons with reservoirs. An edge carries a
*reservoir vector* ``nu``: the amount of each reservoir species it produces (negative when
consumed), for example ``{"H2O": -1, "H+": 1}`` for ``*O + H2O -> *OOH + H+ + e-``.
Electrons follow from charge balance: ``electrons = sum(nu[s] * charge[s])``, positive
when released to the electrode (anodic).

The surface composition change of an edge ``i -> j`` satisfies, for every element E,
``n_E(j) - n_E(i) = -sum_s nu[s] * composition[s][E]``.

A reaction declares

* ``net``: the reservoir vector of one turnover (OER: 2 H2O -> O2 + 4 H+ + 4 e-),
* ``release``: the *turnover marker*, a species of ``net`` with coefficient +1 (a product
  released once per turnover: O2 for OER, Cl2 for CER, H2 for HER) or -1 (a reactant
  consumed once per turnover: O2 for ORR); a cycle contains exactly one step that moves it
  in the reaction's direction,
* ``balance_species``: the species that absorbs each element when a step is written
  with only some coefficients given (OER: H goes to H+),
* ``potential_scale``: the scale on which potentials are reported (RHE for OER, SHE for CER),
* ``elementary``: reservoir vectors that count as one elementary step, used by
  ``mechanet pathways`` to propose new edges,
* ``walden``: reservoir vectors of Walden steps, in which the product leaves a site as a
  reactant attaches to it, so the bare site is never formed (OER: M-OO + H2O -> HO-M + O2 +
  H+ + e-); proposed only from a site that holds the product whole,
* ``free_molecules``: the reservoir species whose molecule, once it has formed, is not a bound
  intermediate, each with the test that tells the free molecule from a ligand
  (:class:`FreeMolecule`; OER: O2). The checks of relaxed structures read such a molecule as
  formed even while it still rests on the surface. Nothing is declared by default.

New reactions (ORR, HER, H2O2, ...) are plugins: subclass :class:`Reaction` and register
it in the ``mechanet.reactions`` entry-point group. :func:`validate_reaction` checks the
declaration when the reaction is registered.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from fractions import Fraction
from typing import Callable, Optional


@dataclass(frozen=True)
class Species:
    """A reservoir species.

    ``references``: the molecules of the references file its chemical potential needs.
    ``chemical_potential``: ``f(reservoirs, conditions) -> eV`` at U_SHE = 0 (electrons are
    added separately). Built-in species use the rules of :mod:`mechanet.thermo`; a plugin
    species without a rule is treated as a neutral molecule: mu = E0 + G_corr of the
    reference molecule of the same name, plus kT ln(activity).
    """

    name: str
    composition: tuple  # ((element, count), ...)
    charge: int
    phase: str
    references: tuple = ()
    chemical_potential: Optional[Callable] = None

    def count(self, element):
        return dict(self.composition).get(element, 0)


SPECIES = {
    "H2O": Species("H2O", (("H", 2), ("O", 1)), 0, "liquid", ("H2O",)),
    "H+": Species("H+", (("H", 1),), 1, "aqueous", ("H2",)),
    "O2": Species("O2", (("O", 2),), 0, "gas", ("H2", "H2O")),
    "Cl-": Species("Cl-", (("Cl", 1),), -1, "aqueous", ("Cl2",)),
    "Cl2": Species("Cl2", (("Cl", 2),), 0, "gas", ("Cl2",)),
}
BUILTIN_SPECIES = frozenset(SPECIES)


def register_species(species):
    """Make a reservoir species available to every reaction (plugins call registry.add_species)."""
    known = SPECIES.get(species.name)
    if known is not None and known != species:
        raise ValueError(f"Reservoir species {species.name!r} is already registered with different data")
    if species.charge and species.chemical_potential is None:
        raise ValueError(f"Charged species {species.name!r} needs a chemical_potential rule")
    SPECIES[species.name] = species


@dataclass(frozen=True)
class FreeMolecule:
    """How a relaxed structure shows that a molecule of a reservoir species has formed.

    A reaction names the species this applies to (``Reaction.free_molecules``). A fragment of a
    relaxed structure is then read as that molecule resting on the surface, and not as the
    adsorbate of its site, when it is a whole molecule of the species (its atoms, bonded to
    nothing else), every bond in it is at most ``max_bond_A`` for its kind, and none of its atoms
    is closer to a metal than ``min_metal_distance_A``.

    ``max_bond_A``: bond kind -> the longest bond the free molecule has, for example
    ``{"O-O": 1.26}``: molecular O2, not a superoxo or peroxo ligand. A kind names the two elements
    as ``topology.hysteresis_A`` does (``"O-H"``, ``"C-O"``, ``"H-H"``); their order does not
    matter. A bond whose kind is not listed only has to be a bond (shorter than the lower edge the
    checks use for it), which fits a molecule whose bond does not change on binding (CO).

    ``min_metal_distance_A``: a number, or element -> number. None, the default, is the lower
    edge of the metal-ligand bond of each element (``topology.hysteresis_A``: 2.20 A for M-O;
    covalent radii for other elements), so that an atom the checks call bonded to a metal never
    belongs to a free molecule.

    The test is for a molecule that leaves. A ligand that stays weakly bound (water, ammonia) and
    a reactant whose weak adsorption is the first step (N2, O2 in reduction) are left out by not
    declaring them.
    """

    max_bond_A: dict = field(default_factory=dict)
    min_metal_distance_A: object = None

    def bond_limit(self, a, b):
        """The longest bond between elements ``a`` and ``b`` in the free molecule (None: not declared)."""
        for kind in (f"{a}-{b}", f"{b}-{a}"):
            if kind in self.max_bond_A:
                return float(self.max_bond_A[kind])
        return None

    def metal_limit(self, element):
        """The declared distance from a metal for ``element``, or None (the checks' own lower edge)."""
        limit = self.min_metal_distance_A
        if isinstance(limit, dict):
            limit = limit.get(element)
        return None if limit is None else float(limit)

    def describe(self):
        out = {"max_bond_A": {k: float(v) for k, v in sorted(self.max_bond_A.items())}}
        if self.min_metal_distance_A is not None:
            limit = self.min_metal_distance_A
            out["min_metal_distance_A"] = (
                {k: float(v) for k, v in sorted(limit.items())} if isinstance(limit, dict) else float(limit)
            )
        return out


def species_elements(names):
    """The elements of these reservoir species (``Reaction.species`` gives every element a step of
    the reaction can bring to the surface or take from it)."""
    return {element for name in names for element, _ in SPECIES[name].composition}


def _positive(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and float(value) > 0


def check_free_molecule(name, test, where):
    """Problems of one free-molecule test for the reservoir species ``name`` (a list of sentences)."""
    if name not in SPECIES:
        return [f"{where}: unknown reservoir species {name!r}; known: {sorted(SPECIES)}"]
    species = SPECIES[name]
    if not isinstance(test, FreeMolecule):
        return [f"{where}: the test of {name} must be a mechanet.reactions.FreeMolecule, not {type(test).__name__}"]
    problems = []
    if species.charge:
        problems.append(f"{where}: {name} is an ion; only a neutral molecule can rest on a surface as itself")
    present = sorted(element for element, count in species.composition if count)
    if not isinstance(test.max_bond_A, dict):
        return problems + [f"{where}: max_bond_A of {name} must map bond kinds to lengths, e.g. {{'O-O': 1.26}}"]
    example = "-".join(present[:2] if len(present) > 1 else present * 2)
    seen = set()
    for kind, limit in test.max_bond_A.items():
        parts = str(kind).split("-")
        if len(parts) != 2 or not set(parts) <= set(present):
            problems.append(
                f"{where}: max_bond_A of {name} names the bond {kind!r}; write the two elements of a bond of "
                f"the molecule, e.g. {example!r}"
            )
        elif len(set(parts)) == 1 and species.count(parts[0]) < 2:
            problems.append(f"{where}: {name} has no {kind} bond")
        elif frozenset(parts) in seen:
            problems.append(f"{where}: max_bond_A of {name} gives the {kind} bond twice")
        elif not _positive(limit):
            problems.append(f"{where}: max_bond_A of {name} needs a positive length for {kind}, not {limit!r}")
        seen.add(frozenset(parts))
    limit = test.min_metal_distance_A
    values = list(limit.values()) if isinstance(limit, dict) else [] if limit is None else [limit]
    if isinstance(limit, dict) and not set(limit) <= set(present):
        problems.append(f"{where}: min_metal_distance_A of {name} names elements the molecule does not have")
    if not all(_positive(v) for v in values):
        problems.append(f"{where}: min_metal_distance_A of {name} must be a positive distance (or one per element)")
    return problems


def free_molecule_tests(reaction, overrides=None):
    """The free-molecule tests of a campaign: those its reaction declares, as the project changes them.

    ``overrides`` is ``topology.free_molecules`` of the project: species -> false (the reading is
    switched off for that species) or the fields to change (``max_bond_A``,
    ``min_metal_distance_A``); a species the reaction does not declare gets a test of its own.
    Returns {species name: FreeMolecule}; raises ValueError for a declaration that cannot be used.
    """
    tests = dict(getattr(reaction, "free_molecules", None) or {})
    declared_in = {name: f"Reaction {getattr(reaction, 'name', '?')!r}, free_molecules" for name in tests}
    setting = "topology.free_molecules"
    if overrides is not None and not isinstance(overrides, dict):
        raise ValueError(
            f"{setting} must map reservoir species to their limits, e.g. {{O2: {{max_bond_A: {{O-O: 1.26}}}}}}"
        )
    for name, value in (overrides or {}).items():
        if value is None or value is False:
            tests.pop(name, None)
            continue
        if value is True:
            value = {}
        if not isinstance(value, dict) or set(value) - {"max_bond_A", "min_metal_distance_A"}:
            raise ValueError(
                f"{setting}: {name} takes false (do not read it as a free molecule) or the limits to use, "
                "e.g. {max_bond_A: {O-O: 1.26}, min_metal_distance_A: 2.2}"
            )
        declared = tests.get(name)
        fields = {
            "max_bond_A": dict(declared.max_bond_A) if isinstance(declared, FreeMolecule) else {},
            "min_metal_distance_A": declared.min_metal_distance_A if isinstance(declared, FreeMolecule) else None,
        }
        fields.update(value)
        tests[name] = FreeMolecule(**fields)
        declared_in[name] = setting
    problems = [p for name, test in tests.items() for p in check_free_molecule(name, test, declared_in[name])]
    if problems:
        raise ValueError("; ".join(problems))
    return tests


OER_TRIO = ("H2O", "H+", "O2")


def electrons(vector):
    """Electrons released to the electrode by a reservoir vector (charge balance)."""
    return int(round(sum(float(nu) * SPECIES[name].charge for name, nu in vector.items())))


def clean(vector):
    """Drop zero entries and normalise integral floats to int."""
    out = {}
    for name, nu in vector.items():
        if name not in SPECIES:
            raise ValueError(f"Unknown reservoir species {name!r}; known: {sorted(SPECIES)}")
        value = float(nu)
        if abs(value) > 1e-12:
            out[name] = int(round(value)) if abs(value - round(value)) < 1e-9 else value
    return dict(sorted(out.items()))


def element_change(vector):
    """Surface composition change implied by a reservoir vector (element -> count)."""
    change = {}
    for name, nu in vector.items():
        for element, count in SPECIES[name].composition:
            change[element] = change.get(element, 0) - nu * count
    return {k: v for k, v in change.items() if abs(v) > 1e-12}


def add(*vectors):
    total = {}
    for vector in vectors:
        for name, nu in vector.items():
            total[name] = total.get(name, 0) + nu
    return clean(total)


def vector_text(vector):
    """'H2O -> H+ + e-' style text of a reservoir vector, species in alphabetical order."""
    left = [f"{-v if -v != 1 else ''}{k}" for k, v in sorted(vector.items()) if v < 0]
    right = [f"{v if v != 1 else ''}{k}" for k, v in sorted(vector.items()) if v > 0]
    n = electrons(vector)
    if n > 0:
        right.append(f"{n if n != 1 else ''}e-")
    elif n < 0:
        left.append(f"{-n if n != -1 else ''}e-")
    if not left and not right:
        return "no exchange with the electrolyte"
    if not left:
        return "releases " + " + ".join(right)
    if not right:
        return "takes up " + " + ".join(left)
    return f"{' + '.join(left)} -> {' + '.join(right)}"


def oer_trio(vector):
    """(water, pairs, oxygen) of an OER-only vector, else None (edge IDs and OER edge tables)."""
    if set(vector) - set(OER_TRIO):
        return None
    return (-vector.get("H2O", 0), vector.get("H+", 0), vector.get("O2", 0))


def _fraction(value):
    return value if isinstance(value, Fraction) else Fraction(float(value)).limit_denominator(10**6)


def _row_reduce(columns, target=None):
    """Exact Gauss-Jordan elimination of the element-balance system.

    ``columns``: one composition per species (element -> count); ``target``: element -> count
    (zero if None). Pivots are taken in column order, so earlier species are preferred.
    Returns (solution or None if inconsistent, rank); free (later) species are set to 0.
    """
    target = target or {}
    elements = sorted({e for column in columns for e in column} | set(target))
    n = len(columns)
    rows = [[_fraction(column.get(e, 0)) for column in columns] + [_fraction(target.get(e, 0))] for e in elements]
    pivots, r = [], 0
    for c in range(n):
        pivot = next((i for i in range(r, len(rows)) if rows[i][c] != 0), None)
        if pivot is None:
            continue
        rows[r], rows[pivot] = rows[pivot], rows[r]
        lead = rows[r][c]
        rows[r] = [x / lead for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c] != 0:
                factor = rows[i][c]
                rows[i] = [a - factor * b for a, b in zip(rows[i], rows[r])]
        pivots.append(c)
        r += 1
        if r == len(rows):
            break
    if any(all(x == 0 for x in row[:n]) and row[n] != 0 for row in rows):
        return None, len(pivots)
    solution = [Fraction(0)] * n
    for i, c in enumerate(pivots):
        solution[c] = rows[i][n]
    return solution, len(pivots)


def validate_reaction(reaction):
    """Check a reaction declaration; raises ValueError with what to change.

    ``net`` must use registered species, balance every element and move electrons; the
    turnover marker ``release`` must appear in ``net`` with coefficient +1 (released once
    per turnover) or -1 (consumed once per turnover).
    """
    name = getattr(reaction, "name", type(reaction).__name__)
    net = clean(reaction.net)
    if not net:
        raise ValueError(f"Reaction {name!r}: net is empty")
    leftover = element_change(net)
    if leftover:
        raise ValueError(f"Reaction {name!r}: net {net} does not balance; it changes the surface by {leftover}")
    if electrons(net) == 0:
        raise ValueError(f"Reaction {name!r}: net {net} transfers no electrons; the descriptors need an electrode")
    marker = reaction.release
    if marker not in net or abs(net[marker]) != 1:
        candidates = sorted(s for s, nu in net.items() if abs(nu) == 1)
        raise ValueError(
            f"Reaction {name!r}: release = {marker!r} must be a species of net with coefficient +1 (a product "
            f"released once per turnover) or -1 (a reactant consumed once per turnover); net {net} allows "
            f"{candidates or 'none'}. For example ORR, O2 + 4 H+ + 4 e- -> 2 H2O, uses release = 'O2' (consumed)."
        )
    for vector in reaction.elementary:
        clean(vector)
    for vector in reaction.walden:
        moved = clean(vector)
        taken_up = [s for s, nu in moved.items() if s != marker and nu < 0]
        if moved.get(marker, 0) * net[marker] <= 0 or not taken_up:
            raise ValueError(
                f"Reaction {name!r}: the Walden step {vector} must give off {marker!r} as in net and take up "
                "another species in the same step (OER: {'H2O': -1, 'O2': 1, 'H+': 1})"
            )
    for species in reaction.formation_species:
        if species not in SPECIES:
            raise ValueError(f"Reaction {name!r}: unknown formation species {species!r}")
    declared = getattr(reaction, "free_molecules", None) or {}
    if not isinstance(declared, dict):
        raise ValueError(f"Reaction {name!r}: free_molecules must map reservoir species to FreeMolecule tests")
    for species, test in declared.items():
        problems = check_free_molecule(species, test, f"Reaction {name!r}, free_molecules")
        if problems:
            raise ValueError("; ".join(problems))
    return True


# Site states of an oxide surface in water: the coverage family's defaults for a reaction
# that declares no coverage_states of its own (and the OER's own).
OXYGEN_COVERAGE_STATES = {
    "open_metal": ("empty", "OH", "O", "H2O"),
    "terminal": ("empty", "OH", "O", "H2O"),
    "bridge": ("empty", "O", "OH"),
    "mu3": ("O", "OH"),
    "framework": ("O", "OH"),
}


class Reaction:
    """A reaction, declared as data: subclass it, set the class attributes, and register the class
    with :meth:`mechanet.plugins.Registry.add_reaction`, which checks the declaration.

    ``name`` and ``title`` name it. ``net`` is the reservoir vector of one turnover; the electrons
    follow from charge balance (positive when released, so anodic reactions have positive
    :attr:`electrons`). ``release`` is the turnover marker: a species of ``net`` with coefficient +1
    (a product given off once per turnover, O2 for OER) or -1 (a reactant taken up once, O2 for
    ORR). ``balance_species`` says which species takes up each element when a family gives only some
    coefficients of a step. ``formation_species`` are the species that form any termination from
    the reference surface (resting states, Pourbaix diagrams). ``elementary`` lists the reservoir
    vectors that count as one elementary step for ``mechanet pathways``, and ``walden`` those of
    Walden steps. ``free_molecules`` names the species whose molecule, once formed, is no bound
    intermediate (:class:`FreeMolecule`), and ``coverage_states`` the states the coverage family
    gives each site kind. ``potential_scale`` ("RHE" or "SHE"), ``default_potentials`` and
    ``required_references`` set the analysis.
    """

    name = "reaction"
    title = "Abstract reaction"
    net: dict = {}
    release = None
    balance_species: dict = {}
    formation_species: tuple = ()
    potential_scale = "SHE"
    default_potentials: tuple = ()
    required_references: tuple = ()
    elementary: tuple = ()
    # Walden steps: the product leaves a site as a reactant attaches to it (concurrent desorption
    # and adsorption), so the bare site is not an intermediate. Elementary only from a site that
    # holds the product whole (O2 as *OO); see pathways.StepRules.
    walden: tuple = ()
    # States the coverage family gives each site kind when project.yaml lists none
    # (scope.coverage.states); empty means OXYGEN_COVERAGE_STATES.
    coverage_states: dict = {}
    # Reservoir species whose molecule, once formed, is not a bound intermediate: species name ->
    # FreeMolecule, the test that tells the molecule from a ligand. The checks of relaxed
    # structures then read such a molecule as formed while it still rests on the surface (between
    # the two edges of the metal-ligand bond), not only once it has left. Empty: nothing is read
    # that way. topology.free_molecules of a project changes or removes a test.
    free_molecules: dict = {}

    @property
    def electrons(self):
        """Electrons released per turnover, from the charge balance of ``net`` (negative when taken up)."""
        return electrons(self.net)

    @property
    def species(self):
        """Every species the reaction uses: those of ``net``, the balance species and the formation species."""
        return tuple(sorted(set(self.net) | set(self.balance_species.values()) | set(self.formation_species)))

    @property
    def marker_sign(self):
        """+1 when the turnover marker (``release``) is produced, -1 when it is consumed."""
        return 1 if float(self.net.get(self.release, 0)) > 0 else -1

    def advances(self, vector):
        """True when a step moves the turnover marker in the reaction's direction."""
        return float(vector.get(self.release, 0)) * self.marker_sign > 0

    def opposes(self, vector):
        """True when a step moves the turnover marker against the reaction's direction."""
        return float(vector.get(self.release, 0)) * self.marker_sign < 0

    @property
    def closed_walks_are_turnovers(self):
        """True when every element-balanced combination of the reaction's species is a multiple
        of ``net``: a closed walk over its species that moves the marker once is then exactly
        one turnover (OER, CER, HER, ORR, NRR). Otherwise cycles must be checked one by one."""
        names = self.species
        _, rank = _row_reduce([dict(SPECIES[s].composition) for s in names])
        return len(names) - rank == 1

    def balance(self, delta, given=None):
        """Complete a step's reservoir vector from the surface change ``delta`` (element -> count).

        ``given`` fixes some coefficients (for OER the families give water and O2); the
        balance species of the reaction take up what is left, solved exactly (in any order
        of ``balance_species``), and every element must then balance.
        """
        vector = dict(given or {})
        residual = {element: -_fraction(count) for element, count in delta.items()}
        for name, nu in vector.items():
            for element, count in SPECIES[name].composition:
                residual[element] = residual.get(element, 0) - _fraction(nu) * count
        unknown = [name for name in dict.fromkeys(self.balance_species.values()) if name not in vector]
        solution, _ = _row_reduce([dict(SPECIES[name].composition) for name in unknown], residual)
        if solution is None:
            # elements in alphabetical order: the same step gives the same message in every run
            leftover = {k: float(v) for k, v in sorted(residual.items()) if v != 0}
            raise ValueError(
                f"{self.name}: step does not balance; unaccounted atoms {leftover} "
                f"(surface change {dict(sorted(delta.items()))}, given {dict(sorted((given or {}).items()))})"
            )
        vector.update({name: float(x) for name, x in zip(unknown, solution) if x != 0})
        return clean(vector)

    def formation_vector(self, delta):
        """Reservoir vector that forms a node from the reference surface (Pourbaix / resting states).

        Solves the element balance exactly (rational arithmetic) for the formation species, in
        any order; when the species admit several solutions (e.g. H2O, H+ and OH-, related by
        water autoionization), the earlier species in ``formation_species`` are used.
        """
        names = tuple(self.formation_species)
        target = {element: -_fraction(count) for element, count in delta.items() if float(count) != 0}
        solution, _ = _row_reduce([dict(SPECIES[name].composition) for name in names], target)
        if solution is None:
            raise ValueError(
                f"{self.name}: cannot form a node with surface change {dict(sorted(delta.items()))} from the "
                f"formation species {names}; add a species that carries the missing element to formation_species"
            )
        return clean({name: float(x) for name, x in zip(names, solution) if x != 0})

    def is_turnover(self, vector):
        """True when a reservoir vector is exactly one turnover (``net``)."""
        return clean(vector) == clean(self.net)

    def describe(self):
        """Name, title, net reaction, electrons, marker, scale and references, as the outputs record them."""
        return {
            "name": self.name,
            "title": self.title,
            "net": clean(self.net),
            "electrons": self.electrons,
            "release": self.release,
            "potential_scale": self.potential_scale,
            "required_references": list(self.required_references),
        }


class OER(Reaction):
    """Oxygen evolution, 2 H2O -> O2 + 4 (H+ + e-), with the computational hydrogen electrode."""

    name = "oer"
    title = "Oxygen evolution reaction"
    net = {"H2O": -2, "H+": 4, "O2": 1}
    release = "O2"
    balance_species = {"H": "H+"}
    formation_species = ("H2O", "H+")
    potential_scale = "RHE"
    default_potentials = (1.23, 1.43, 1.53, 1.63)
    required_references = ("H2", "H2O")
    elementary = (
        {"H+": 1},  # proton-coupled electron transfer
        {"H2O": -1, "H+": 1},  # water attack or vacancy refill with one PCET
        {"H2O": -1},  # water adsorption, or water attack with H to a neighbour
        {"H2O": 1},  # water desorption
        {},  # internal H transfer, O-O coupling
        {"O2": 1, "H+": 1},  # O2 release with one PCET
        {"O2": 1},  # chemical O2 release
    )
    walden = (
        # M-OO + H2O -> HO-M + O2 + H+ + e-: eqs. 10 and 18 of Exner, Adv. Sci. 10, 2305505 (2023)
        {"H2O": -1, "O2": 1, "H+": 1},
        # M-OO + H2O -> M-OH2 + O2, no charge transfer: the water-assisted O2 release of
        # Usama et al., Nat. Commun. 16, 6137 (2025), after Ping 2017 and Gonzalez 2021
        {"H2O": -1, "O2": 1},
    )
    coverage_states = OXYGEN_COVERAGE_STATES
    # An O-O unit without H, with the bond of molecular O2 and no O bonded to a metal, is the
    # product and not *OO. Molecular O2 has 1.21 A (about 1.23 A with PBE), a superoxo ligand
    # about 1.3 A: 1.26 A is a starting value between the two, not a fitted one, and
    # topology.free_molecules of a project changes it.
    free_molecules = {"O2": FreeMolecule(max_bond_A={"O-O": 1.26})}


class CER(Reaction):
    """Chlorine evolution, 2 Cl- -> Cl2 + 2 e-, referenced to the Cl2/Cl- couple.

    Water and protons stay available as reservoirs so that oxygen-covered sites (*O formed
    from water) and OCl intermediates can be written; the turnover itself is
    ``{"Cl-": -2, "Cl2": 1}``. In alkaline solution chloride oxidation gives hypochlorite,
    which needs its own reservoir and is not covered by this plugin.
    """

    name = "cer"
    title = "Chlorine evolution reaction"
    net = {"Cl-": -2, "Cl2": 1}
    release = "Cl2"
    balance_species = {"H": "H+", "Cl": "Cl-"}
    formation_species = ("H2O", "H+", "Cl-")
    potential_scale = "SHE"
    default_potentials = (1.36, 1.46, 1.56)
    required_references = ("H2", "H2O", "Cl2")
    elementary = OER.elementary + (
        {"Cl-": -1},  # Volmer: * + Cl- -> *Cl + e-  (also *O + Cl- -> *OCl + e-)
        {"Cl-": -1, "Cl2": 1},  # Heyrovsky: *Cl + Cl- -> * + Cl2 + e-
        {"Cl2": 1},  # Tafel: 2 *Cl -> 2 * + Cl2
    )
    # the oxide's own states, plus Cl and OCl on terminal sites
    coverage_states = {
        **OXYGEN_COVERAGE_STATES,
        "open_metal": (*OXYGEN_COVERAGE_STATES["open_metal"], "Cl", "OCl"),
        "terminal": (*OXYGEN_COVERAGE_STATES["terminal"], "OCl"),
    }


BUILTIN_REACTIONS = {"oer": OER, "cer": CER}
