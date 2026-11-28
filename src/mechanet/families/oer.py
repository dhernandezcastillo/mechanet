"""OER mechanism families.

Sites are 'terminal' (one metal: a terminal O/OH ligand or an open metal site) or
'bridge' (two or more metals). Open metal sites (e.g. CUS Ru on RuO2(110)) behave as
terminal sites whose native state is the bare metal, so the adsorbate-evolution cycle
reads * -> *OH -> *O -> *OOH -> * + O2 there, and vacancy -> OH -> O -> OOH -> vacancy on a
terminal O ligand.

Every cycle carries an ``evidence_scope``: these are hypotheses transferred to the surface
at hand, not demonstrated mechanisms.
"""

from __future__ import annotations

from ..plugins import Family
from ..builder import _two_site_event_orders


def singles(ctx, family, classes):
    for aid in ctx.sites:
        if ctx.site_class(aid) not in classes:
            continue
        n = {s: ctx.node({aid: s}, family, aid) for s in ("empty", "OH", "O", "OOH", "OO")}
        common = [
            (n["empty"], n["OH"], 1, 0, "Refill the vacant site from water (or adsorb OH on a bare metal)."),
            (n["OH"], n["O"], 0, 0, "Paired proton/electron removal."),
            (n["O"], n["OOH"], 1, 0, "Water attack / hydroperoxo formation hypothesis."),
        ]
        ctx.oer_cycle(
            f"{family}_{aid}_AEM",
            common + [(n["OOH"], n["empty"], 0, 1, "O2 release with one PCET; path unverified.")],
            family,
        )
        ctx.oer_cycle(
            f"{family}_{aid}_bound_OO",
            common
            + [
                (n["OOH"], n["OO"], 0, 0, "Explicit bound OO branch."),
                (n["OO"], n["empty"], 0, 1, "Chemical O2 release; not assumed barrierless."),
            ],
            family,
        )


def aem(ctx):
    singles(ctx, "aem", {"terminal"})


def surface_bridge(ctx):
    singles(ctx, "surface_bridge", {"bridge"})


def pairs(ctx, family, selected_pairs):
    for a, b in selected_pairs:
        site = f"{a}+{b}"
        n_oo = ctx.node({a: "O", b: "O"}, family, site)
        coupled = ctx.node({a: "O", b: "O"}, family, site, coupling=(a, b))
        empty = ctx.node({a: "empty", b: "empty"}, family, site)
        shared = ctx.shared_metals(a, b)
        if family == "terminal_bridge_coupling":
            evidence = (
                "Hao-type terminal/bridge coupling at a shared metal centre (shown for Fe in NiFe oxyhydroxide); "
                "transferred to this surface, spectator bridges retained"
                if shared
                else "Exploratory terminal/bridge analogue without a shared metal centre"
            )
        else:
            evidence = "Direct coupling hypothesis; two occupied O sites in this slab, not a demonstrated mechanism"
        # All six interleavings, including O/empty states where one site oxidizes
        # before the other vacancy is refilled.
        for event_order in _two_site_event_orders(a, b):
            occupation = {a: "empty", b: "empty"}
            current = empty
            refill = []
            for active, step in event_order:
                occupation[active] = "OH" if step == 0 else "O"
                next_node = ctx.node(occupation, family, site)
                refill.append(
                    (
                        current,
                        next_node,
                        1 if step == 0 else 0,
                        0,
                        f"Refill {active} from water." if step == 0 else f"Deprotonate OH at {active}.",
                    )
                )
                current = next_node
            if current != n_oo:
                raise AssertionError("Pair regeneration did not recover O/O")
            suffix = "_".join(f"{aid[1:]}{'R' if step == 0 else 'D'}" for aid, step in event_order)
            ctx.oer_cycle(
                f"{family}_{a}_{b}_{suffix}_direct",
                [(n_oo, empty, 0, 1, "Direct O/O coupling and O2 release hypothesis; no intermediate minimum assumed.")]
                + refill,
                family,
                evidence,
            )
            ctx.oer_cycle(
                f"{family}_{a}_{b}_{suffix}_bound",
                [
                    (n_oo, coupled, 0, 0, "O-O bond formation; bidentate product minimum must be checked."),
                    (coupled, empty, 0, 1, "O2 release leaves two local O vacancies."),
                ]
                + refill,
                family,
                evidence,
            )


def pair_coupling(ctx):
    pairs(ctx, "pair_coupling", [(a, b) for a, b in ctx.nearby_pairs() if ctx.site_class(a) == ctx.site_class(b)])


def terminal_bridge_coupling(ctx):
    pairs(
        ctx,
        "terminal_bridge_coupling",
        [
            (a, b)
            for a, b in ctx.nearby_pairs()
            if (ctx.site_class(a) == "terminal") != (ctx.site_class(b) == "terminal")
        ],
    )


def bifunctional(ctx):
    for a, b in ctx.nearby_pairs():
        for donor, acceptor in ((a, b), (b, a)):
            if ctx.site_class(donor) != "terminal":
                continue
            site = f"donor_{donor}_acceptor_{acceptor}"

            def n(d, h, donor=donor, acceptor=acceptor, site=site):
                return ctx.node({donor: d, acceptor: h}, "bifunctional", site)

            ooh_o, oo_oh, empty_oh = n("OOH", "O"), n("OO", "OH"), n("empty", "OH")
            oh_oh, o_oh, ooh_oh = n("OH", "OH"), n("O", "OH"), n("OOH", "OH")
            o_o = n("O", "O")
            empty_o, oh_o = n("empty", "O"), n("OH", "O")
            ctx.oer_cycle(
                f"bifunctional_{donor}_{acceptor}_direct_water_attack",
                [
                    (
                        o_o,
                        empty_oh,
                        1,
                        1,
                        "H-acceptor-assisted water attack and direct O2 formation in ONE step; OOH and "
                        "bound OO are bypassed, so this lumped step can hide an uphill *O -> *OO step "
                        "(compare BF1).",
                    ),
                    (empty_oh, oh_oh, 1, 0, "Donor-site refill from water."),
                    (oh_oh, o_oh, 0, 0, "Donor OH deprotonation."),
                    (o_oh, o_o, 0, 0, "Regenerate deprotonated proton acceptor."),
                ],
                "bifunctional",
                "Song/Bai direct bifunctional motif transferred from FeOOH/NiOOH chemistry to this "
                "surface; condensed step",
            )
            regen = [
                (empty_oh, oh_oh, 1, 0, "Donor-site refill from water."),
                (oh_oh, o_oh, 0, 0, "Donor OH deprotonation."),
                (o_oh, ooh_oh, 1, 0, "Donor hydroperoxo formation."),
                (ooh_oh, ooh_o, 0, 0, "Regenerate the deprotonated proton acceptor."),
            ]
            ctx.oer_cycle(
                f"bifunctional_{donor}_{acceptor}_concerted",
                [(ooh_o, empty_oh, 0, 1, "OOH H-transfer to acceptor coupled to O2 release; mechanistic hypothesis.")]
                + regen,
                "bifunctional",
                "Exploratory OOH-containing H-acceptor branch; not the direct OOH-bypassing Song mechanism",
            )
            ctx.oer_cycle(
                f"bifunctional_{donor}_{acceptor}_resolved",
                [
                    (ooh_o, oo_oh, 0, 0, "Internal H transfer; no proton/electron reservoir exchange."),
                    (oo_oh, empty_oh, 0, 1, "Chemical release after internal H transfer."),
                ]
                + regen,
                "bifunctional",
                "Exploratory stepwise OOH-containing H-transfer resolution; intermediate existence must be checked",
            )
            head = [
                (empty_o, oh_o, 1, 0, "Water refills the donor site (M + *O_A + H2O -> M-OH + *O_A + H+ + e-)."),
                (oh_o, o_o, 0, 0, "Donor OH deprotonation (M-OH + *O_A -> M-O + *O_A + H+ + e-)."),
            ]
            ctx.oer_cycle(
                f"bifunctional_{donor}_{acceptor}_BF1",
                head
                + [
                    (
                        o_o,
                        oo_oh,
                        1,
                        0,
                        "BF-I water attack: M-O + *O_A + H2O -> M-OO + *OH_A + H+ + e- (proton to the acceptor).",
                    ),
                    (oo_oh, empty_o, 0, 1, "BF-I release: M-OO + *OH_A -> M + *O_A + O2 + H+ + e-."),
                ],
                "bifunctional",
                "Exner (Mater. Horiz. 2023) bifunctional mechanism I after Halck et al. 2014, with the "
                "neighbouring O as proton acceptor",
            )
            ctx.oer_cycle(
                f"bifunctional_{donor}_{acceptor}_BF2",
                head
                + [
                    (
                        o_o,
                        ooh_oh,
                        1,
                        0,
                        "BF-II chemical water attack: M-O + *O_A + H2O -> M-OOH + *OH_A (no reservoir exchange).",
                    ),
                    (ooh_oh, ooh_o, 0, 0, "BF-II acceptor deprotonation: *OH_A -> *O_A + H+ + e-."),
                    (ooh_o, empty_o, 0, 1, "BF-II release: M-OOH -> M + O2 + H+ + e-."),
                ],
                "bifunctional",
                "Exner (Mater. Horiz. 2023) bifunctional mechanism II after Halck et al. 2014, with the "
                "neighbouring O as proton acceptor",
            )


def walden(ctx):
    """The two mechanisms with a Walden step of Exner, Adv. Sci. 10, 2305505 (2023).

    In a Walden step O2 leaves the site as water attaches to it, with one proton-electron pair
    (M-OO + H2O -> HO-M + O2 + H+ + e-), so the bare site M is not an intermediate: the cycles
    start and end at M-OH. The site model has one position per site, so the paper's HO-M (water
    entering from the other side than O2 leaves) and M-OH are the same intermediate here. The
    intermediates are those the ``aem`` and ``bifunctional`` families write, except M-OO next to
    an acceptor O that is not the acceptor's native state (an O on a neighbouring open metal
    site). New are the Walden step, the acceptor deprotonation next to M-OO, and the cycles.
    """
    for aid in ctx.sites:
        if ctx.site_class(aid) != "terminal":
            continue
        n = {s: ctx.node({aid: s}, "walden", aid) for s in ("OH", "O", "OOH", "OO")}
        ctx.oer_cycle(
            f"walden_{aid}_mononuclear",
            [
                (n["OH"], n["O"], 0, 0, "M-OH -> M-O + H+ + e- (eq. 7)."),
                (n["O"], n["OOH"], 1, 0, "Water attack: M-O + H2O -> M-OOH + H+ + e- (eq. 8)."),
                (n["OOH"], n["OO"], 0, 0, "M-OOH -> M-OO + H+ + e- (eq. 9)."),
                (
                    n["OO"],
                    n["OH"],
                    1,
                    1,
                    "Walden step: M-OO + H2O -> HO-M + O2 + H+ + e- (eq. 10); O2 leaves as water attaches, "
                    "the bare site is not formed.",
                ),
            ],
            "walden",
            "Mononuclear-Walden mechanism of Exner (Adv. Sci. 2023), transferred to this site; the concerted "
            "step is a hypothesis whose barrier is not evaluated",
        )
    for a, b in ctx.nearby_pairs():
        for donor, acceptor in ((a, b), (b, a)):
            if ctx.site_class(donor) != "terminal":
                continue
            site = f"donor_{donor}_acceptor_{acceptor}"

            def n(d, h, donor=donor, acceptor=acceptor, site=site):
                return ctx.node({donor: d, acceptor: h}, "walden", site)

            oh_o, o_o, oo_oh, oo_o = n("OH", "O"), n("O", "O"), n("OO", "OH"), n("OO", "O")
            ctx.oer_cycle(
                f"walden_{donor}_{acceptor}_bifunctional",
                [
                    (oh_o, o_o, 0, 0, "M-OH + *O_A -> M-O + *O_A + H+ + e- (eq. 15)."),
                    (
                        o_o,
                        oo_oh,
                        1,
                        0,
                        "Water attack with the proton to the acceptor: M-O + *O_A + H2O -> M-OO + *OH_A + H+ + e- "
                        "(eq. 16).",
                    ),
                    (oo_oh, oo_o, 0, 0, "Acceptor deprotonation: M-OO + *OH_A -> M-OO + *O_A + H+ + e- (eq. 17)."),
                    (
                        oo_o,
                        oh_o,
                        1,
                        1,
                        "Walden step: M-OO + *O_A + H2O -> HO-M + *O_A + O2 + H+ + e- (eq. 18); the bare site is "
                        "not formed.",
                    ),
                ],
                "walden",
                "Bifunctional-Walden mechanism of Exner (Adv. Sci. 2023), with the neighbouring O as proton "
                "acceptor; the concerted step is a hypothesis whose barrier is not evaluated",
            )


def oo_oo(ctx):
    from ..structure import minimum_image, unit

    for a, b in ctx.nearby_pairs():
        # Literature analogue uses two adsorbed OO groups; start with terminal anchors.
        if ctx.site_class(a) != "terminal" or ctx.site_class(b) != "terminal":
            continue
        site = f"{a}+{b}"
        start_node = ctx.node({a: "O", b: "O"}, "oo_oo", site)
        for event_order in _two_site_event_orders(a, b):
            occupation = {a: "O", b: "O"}
            current, links = start_node, []
            for active, step in event_order:
                occupation[active] = "OOH" if step == 0 else "OO"
                next_node = ctx.node(occupation, "oo_oo", site)
                links.append(
                    (
                        current,
                        next_node,
                        1 if step == 0 else 0,
                        0,
                        f"Form OOH on {active}." if step == 0 else f"Deprotonate OOH on {active}.",
                    )
                )
                current = next_node
            links.append(
                (
                    current,
                    start_node,
                    0,
                    1,
                    "Hypothesized O4-mediated release of distal O atoms; IrO2 literature analogue, unverified here.",
                )
            )
            suffix = "_".join(f"{aid[1:]}{'A' if step == 0 else 'D'}" for aid, step in event_order)
            ctx.oer_cycle(
                f"oo_oo_{a}_{b}_{suffix}",
                links,
                "oo_oo",
                "IrO2 OO/OO motif transferred to this pair; all six precursor-event orders, microscopic O4 "
                "path unverified",
            )
        # Separate search seed, NEVER inserted as a normal minimum or submitted for frequencies.
        # On a surface the other sites keep its states, as in the intermediates above.
        occ, pair = ctx.surface_pattern({a: "OO", b: "OO"})
        st, _, _, _ = ctx.structure(occ, pair, ctx.default_placement(occ, pair, {}), {})
        ia, ib = st.ids.index(f"d_{a}"), st.ids.index(f"d_{b}")
        pa, pb = st.positions[ia].copy(), st.positions[ib].copy()
        delta = minimum_image(pb - pa, st.cell)
        center = pa + 0.5 * delta
        st.positions[ia] = center - 0.80 * unit(delta)
        st.positions[ib] = center + 0.80 * unit(delta)
        motif_id = f"O4_search_{a}_{b}"
        ctx.write_motif(
            motif_id,
            st,
            {
                "id": motif_id,
                "role": "transition_state_search_guess",
                "not_a_minimum": True,
                "not_in_normal_job_list": True,
                "atom_ids": st.ids,
                "source_ids": ["binninger2022"],
                "proximal_O": [a, b],
                "distal_O_released": [f"d_{a}", f"d_{b}"],
                "notes": [
                    "O4 is a transition-state search hypothesis from IrO2; no barrier or minimum is implied here.",
                    "Use an explicit path/TS-search method; ordinary minimum optimization cannot validate this motif.",
                ],
            },
        )


def hydrated(ctx):
    # A bound-water refill alternative on every selected site. Bridge-water guesses are
    # exploratory and may deprotonate or rebind.
    for aid in ctx.sites:
        n = {status: ctx.node({aid: status}, "hydrated", aid) for status in ("empty", "H2O", "OH", "O", "OOH", "OO")}
        prefix = [
            (n["empty"], n["H2O"], 1, 0, "Molecular water fills the vacant site without PCET."),
            (n["H2O"], n["OH"], 0, 0, "First bound-water deprotonation."),
            (n["OH"], n["O"], 0, 0, "OH deprotonation."),
            (n["O"], n["OOH"], 1, 0, "Water attack to form OOH."),
        ]
        scope = "Explicit bound-water refinement of a local CHE cycle; minimum and proton arrangement are unverified"
        ctx.oer_cycle(
            f"hydrated_{aid}_bound_water_AEM",
            prefix + [(n["OOH"], n["empty"], 0, 1, "OOH oxidation and O2 release.")],
            "hydrated",
            scope,
        )
        ctx.oer_cycle(
            f"hydrated_{aid}_bound_water_OO",
            prefix
            + [(n["OOH"], n["OO"], 0, 0, "Explicit OO branch."), (n["OO"], n["empty"], 0, 1, "Chemical O2 release.")],
            "hydrated",
            scope,
        )
    for a, b in ctx.nearby_pairs():
        for donor, acceptor in ((a, b), (b, a)):
            if ctx.site_class(donor) != "terminal":
                continue
            site = f"hydrated_donor_{donor}_neighbor_{acceptor}"

            def n(d, h, donor=donor, acceptor=acceptor, site=site):
                return ctx.node({donor: d, acceptor: h}, "hydrated", site)

            oh_oh, o_oh = n("OH", "OH"), n("O", "OH")
            ooh_water, ooh_oh = n("OOH", "H2O"), n("OOH", "OH")
            oo_water, oo_oh, empty_oh = n("OO", "H2O"), n("OO", "OH"), n("empty", "OH")
            o_water = n("O", "H2O")
            tail = [
                (oo_oh, empty_oh, 0, 1, "Release O2 from the donor while neighboring OH remains."),
                (empty_oh, oh_oh, 1, 0, "Refill the donor from water and one PCET."),
            ]
            head = [
                (oh_oh, o_oh, 0, 0, "Oxidize donor OH to O."),
                (
                    o_oh,
                    ooh_water,
                    1,
                    0,
                    "Local water addition and H transfer; neighboring OH becomes bound H2O, no PCET.",
                ),
            ]
            resolutions = {
                "via_OOH_OH": [
                    (ooh_water, ooh_oh, 0, 0, "First one-PCET resolution: deprotonate neighboring H2O."),
                    (ooh_oh, oo_oh, 0, 0, "Second one-PCET resolution: deprotonate OOH."),
                ],
                "via_OO_H2O": [
                    (ooh_water, oo_water, 0, 0, "First one-PCET resolution: deprotonate donor OOH."),
                    (oo_water, oo_oh, 0, 0, "Second one-PCET resolution: deprotonate neighboring H2O."),
                ],
            }
            scope = (
                "Shi-inspired local hydration/H-transfer bookkeeping transferred to this background; the original "
                "superoxohydroxide phase is not asserted; one-PCET subdivisions are hypotheses"
            )
            for name, resolution in resolutions.items():
                ctx.oer_cycle(f"hydrated_{donor}_{acceptor}_{name}", head + resolution + tail, "hydrated", scope)
                tautomer_head = [
                    (oh_oh, o_water, 0, 0, "Internal proton relocation OH/OH -> O/H2O; no reservoir exchange."),
                    (o_water, ooh_water, 1, 0, "Water attack with one PCET on the O/H2O tautomer."),
                ]
                ctx.oer_cycle(
                    f"hydrated_{donor}_{acceptor}_tautomer_{name}",
                    tautomer_head + resolution + tail,
                    "hydrated",
                    "Additional local proton-tautomer hypothesis; " + scope,
                )
            ctx.edge(o_water, oh_oh, 0, 0, "hydrated", "Reverse internal proton transfer; path not evaluated.")


# ---------------------------------------------------------------------------
# Lattice-oxygen routes: published cycles in which an oxygen of the surface itself ends in the O2.
#
# In the site model the metal site M is a terminal-class site and a lattice oxygen is a
# bridge-class site (an O on two or more metals), so the routes are written for every pair of
# such sites within the pair distance. Each cycle follows the figure of its source step by step.
# Three of the sources draw an O-O bond that forms, or an O that changes its site, in the same
# step as a proton-electron pair. That step is written as drawn ("concerted") and, in a second
# cycle, in two parts ("resolved"): first the proton and the electron leave, then the oxygens
# rearrange without an electron. The state between the two parts is the isomer by which the
# papers tell the adsorbate mechanism from the lattice mechanism (M=O next to the lattice O).
# None of these families is in the default set: they are transferred hypotheses.
# ---------------------------------------------------------------------------


def _metal_lattice_pairs(ctx):
    """Nearby pairs (metal site, lattice O): a terminal-class and a bridge-class site."""
    for a, b in ctx.nearby_pairs():
        for metal, lattice in ((a, b), (b, a)):
            if ctx.site_class(metal) == "terminal" and ctx.site_class(lattice) != "terminal":
                yield metal, lattice


def _lattice_pairs(ctx):
    """Nearby pairs of two lattice O (two bridge-class sites)."""
    for a, b in ctx.nearby_pairs():
        if ctx.site_class(a) != "terminal" and ctx.site_class(b) != "terminal":
            yield a, b


def _transferred(ctx, a, b, source, form=""):
    """Evidence scope of a published cycle written for the sites a and b.

    ``form``: how the cycle differs from the figure of its source, as a sentence."""
    if ctx.shared_metals(a, b):
        where = "transferred to this pair of sites, which share a metal centre"
    else:
        where = "transferred to this pair of sites; exploratory, the two sites share no metal centre"
    return f"{source}, {where}" + (f". {form}" if form else "")


def lattice_vacancy(ctx):
    """M-OO next to an oxygen vacancy: a lattice O joins the adsorbate.

    Mefford et al. 2016 (Fig. 6b) and Zhou et al. 2020 (Fig. 5c, route MLOV) draw
    M-OH + O_lat -> M-OO + V_O + H+ + e- as one step. The caption of Mefford's figure separates
    it into the proton-electron step to M=O (1E) and a chemical step in which the lattice O
    joins the adsorbate (1C); the text decides between the adsorbate and the lattice mechanism
    by which of the two isomers is lower. The endings differ in where water goes as O2 leaves:
    onto the metal (Mefford), or into the vacancy, which leaves the metal bare (Zhou; the
    single-metal-site route of Zhang and Chai 2021 as reproduced by Wang et al. 2023, Fig. 6c).
    """
    fam = "lattice_vacancy"
    for metal, lattice in _metal_lattice_pairs(ctx):
        site = f"metal_{metal}_lattice_{lattice}"

        def n(m, o, metal=metal, lattice=lattice, site=site):
            return ctx.node({metal: m, lattice: o}, fam, site)

        oh_o, o_o, oo_v = n("OH", "O"), n("O", "O"), n("OO", "empty")
        oh_v, bare_oh, oh_oh = n("OH", "empty"), n("empty", "OH"), n("OH", "OH")
        concerted = [
            (
                oh_o,
                oo_v,
                0,
                0,
                "M-OH + O_lat -> M-OO + V_O + H+ + e-: the lattice O joins the adsorbate and leaves a vacancy "
                "(step 1 of Mefford 2016, Fig. 6b; c1 of Zhou 2020, Fig. 5c).",
            )
        ]
        resolved = [
            (oh_o, o_o, 0, 0, "M-OH + O_lat -> M-O + O_lat + H+ + e- (part 1E of step 1 in Mefford 2016, Fig. 6)."),
            (
                o_o,
                oo_v,
                0,
                0,
                "M-O + O_lat -> M-OO + V_O without an electron (part 1C of step 1 in Mefford 2016, Fig. 6): the "
                "lattice O joins the adsorbate. "
                "Uphill, the adsorbate mechanism is favoured at this pair; downhill, the lattice mechanism.",
            ),
        ]
        last = (oh_oh, oh_o, 0, 0, "O_lat-H -> O_lat + H+ + e-.")
        endings = {
            "water_to_metal": (
                "Lattice-oxygen mechanism of Mefford 2016 (Fig. 6b, La1-xSrxCoO3-δ)",
                "Step 1 in the two parts of the figure's caption (1E, then 1C)",
                [
                    (
                        oo_v,
                        oh_v,
                        1,
                        1,
                        "M-OO + V_O + H2O -> M-OH + V_O + O2 + H+ + e-: O2 leaves as OH takes its place on the "
                        "metal (step 2 of Mefford 2016).",
                    ),
                    (oh_v, oh_oh, 1, 0, "V_O + H2O -> O_lat-H + H+ + e-: the vacancy is refilled."),
                    last,
                ],
            ),
            "water_to_vacancy": (
                "Route MLOV of Zhou 2020 (Fig. 5c, Li2Co2O4), the single-metal-site route of Zhang and Chai 2021 "
                "as reproduced by Wang 2023 (Fig. 6c)",
                "First step in two parts through M=O, as Mefford 2016 separates the same step and as the text "
                "of Wang 2023 describes the route",
                [
                    (
                        oo_v,
                        bare_oh,
                        1,
                        1,
                        "M-OO + V_O + H2O -> M + O_lat-H + O2 + H+ + e-: O2 leaves the metal bare as water refills "
                        "the vacancy (c2 of Zhou 2020).",
                    ),
                    (bare_oh, oh_oh, 1, 0, "M + H2O -> M-OH + H+ + e-."),
                    last,
                ],
            ),
        }
        for name, (source, in_two_parts, tail) in endings.items():
            ctx.oer_cycle(
                f"{fam}_{metal}_{lattice}_{name}_concerted",
                concerted + tail,
                fam,
                _transferred(ctx, metal, lattice, source),
            )
            ctx.oer_cycle(
                f"{fam}_{metal}_{lattice}_{name}_resolved",
                resolved + tail,
                fam,
                _transferred(ctx, metal, lattice, source, in_two_parts),
            )


def lattice_ring(ctx):
    """An O-O bond between the adsorbed O and a lattice O (Huang et al. 2019, Fig. 2a, L1 to L5).

    The O of M-OH bonds to the neighbouring lattice O as its proton and electron leave (the
    ring M-O-O_lat, L2); with water the metal gets OH and the O-O unit sits on the lattice
    position (L3); O2 leaves (L4), the vacancy is refilled as OH (L5), which loses its proton
    (L1). The caption names M=O and the ring as the isomers that tell the adsorbate and the
    lattice mechanism apart; the cycle through M=O is that comparison written as a step, and is
    not drawn in the paper. Read from the figure and its caption only.
    """
    fam = "lattice_ring"
    for metal, lattice in _metal_lattice_pairs(ctx):
        site = f"metal_{metal}_lattice_{lattice}"

        def n(m, o, metal=metal, lattice=lattice, site=site):
            return ctx.node({metal: m, lattice: o}, fam, site)

        oh_o, o_o, oh_oo, oh_v, oh_oh = n("OH", "O"), n("O", "O"), n("OH", "OO"), n("OH", "empty"), n("OH", "OH")
        ring = ctx.node({metal: "O", lattice: "O"}, fam, site, coupling=(metal, lattice))
        tail = [
            (
                ring,
                oh_oo,
                1,
                0,
                "M(O-O_lat) + H2O -> M-OH + (OO)_lat + H+ + e-: the metal gets OH and the O-O unit sits on the "
                "lattice position (L2 -> L3 of Huang 2019, Fig. 2a).",
            ),
            (oh_oo, oh_v, 0, 1, "(OO)_lat -> V_O + O2 without an electron (L3 -> L4 of Huang 2019, Fig. 2a)."),
            (oh_v, oh_oh, 1, 0, "V_O + H2O -> O_lat-H + H+ + e-: the vacancy is refilled."),
            (oh_oh, oh_o, 0, 0, "O_lat-H -> O_lat + H+ + e-."),
        ]
        source = "Lattice-oxygen scheme of Huang 2019 (Fig. 2a, Zn-substituted CoOOH)"
        ctx.oer_cycle(
            f"{fam}_{metal}_{lattice}_concerted",
            [
                (
                    oh_o,
                    ring,
                    0,
                    0,
                    "M-OH + O_lat -> M(O-O_lat) + H+ + e-: the O-O bond to the lattice O forms as the proton and "
                    "the electron leave (L1 -> L2 of Huang 2019, Fig. 2a).",
                )
            ]
            + tail,
            fam,
            _transferred(ctx, metal, lattice, source),
        )
        ctx.oer_cycle(
            f"{fam}_{metal}_{lattice}_resolved",
            [
                (oh_o, o_o, 0, 0, "M-OH + O_lat -> M-O + O_lat + H+ + e-."),
                (
                    o_o,
                    ring,
                    0,
                    0,
                    "M-O + O_lat -> M(O-O_lat) without an electron: M=O and the ring are the isomers that tell "
                    "the adsorbate and the lattice mechanism apart (caption of Huang 2019, Fig. 2).",
                ),
            ]
            + tail,
            fam,
            _transferred(
                ctx,
                metal,
                lattice,
                source,
                "First step in two parts through M=O: the paper names the two isomers and does not draw this cycle",
            ),
        )


def lattice_pair(ctx):
    """Two neighbouring lattice O bond in a proton-electron step; O2 leaves as one is refilled.

    The dual-metal-site route of the review of Zhang and Chai 2021, read from its reproduction
    in Wang et al. 2023 (Fig. 6d): of two bridging OH one loses its proton; the second loses
    its proton as the two O join into an O-O unit; O2 leaves while OH refills one of the two
    positions; the second is refilled. Written for both choices of the first proton and of the
    position refilled as O2 leaves. The resolved form passes through the two separate O, which
    the figure does not draw; ``pair_coupling`` writes the same first steps with another release.
    """
    fam = "lattice_pair"
    source = "Dual-metal-site route of Zhang and Chai 2021 as reproduced by Wang 2023 (Fig. 6d)"
    for a, b in _lattice_pairs(ctx):
        site = f"{a}+{b}"
        oh_oh = ctx.node({a: "OH", b: "OH"}, fam, site)
        o_o = ctx.node({a: "O", b: "O"}, fam, site)
        pair = ctx.node({a: "O", b: "O"}, fam, site, coupling=(a, b))
        for first, second in ((a, b), (b, a)):
            one = ctx.node({first: "O", second: "OH"}, fam, site)
            for refilled, other in ((a, b), (b, a)):
                half = ctx.node({refilled: "OH", other: "empty"}, fam, site)
                head = (oh_oh, one, 0, 0, f"O_lat-H at {first} -> O_lat + H+ + e-.")
                tail = [
                    (
                        pair,
                        half,
                        1,
                        1,
                        f"(O-O)_lat + H2O -> O_lat-H at {refilled} + V_O at {other} + O2 + H+ + e-: O2 leaves "
                        "while water refills one of the two positions.",
                    ),
                    (half, oh_oh, 1, 0, f"V_O at {other} + H2O -> O_lat-H + H+ + e-."),
                ]
                order = f"{first[1:]}D_{refilled[1:]}R"
                ctx.oer_cycle(
                    f"{fam}_{a}_{b}_{order}_concerted",
                    [
                        head,
                        (
                            one,
                            pair,
                            0,
                            0,
                            f"O_lat-H at {second} + O_lat -> (O-O)_lat + H+ + e-: the second proton leaves as the "
                            "two O join into an O-O unit.",
                        ),
                    ]
                    + tail,
                    fam,
                    _transferred(ctx, a, b, source),
                )
                ctx.oer_cycle(
                    f"{fam}_{a}_{b}_{order}_resolved",
                    [
                        head,
                        (one, o_o, 0, 0, f"O_lat-H at {second} -> O_lat + H+ + e-."),
                        (o_o, pair, 0, 0, "Two O_lat -> (O-O)_lat without an electron."),
                    ]
                    + tail,
                    fam,
                    _transferred(
                        ctx,
                        a,
                        b,
                        source,
                        "The O-O bond forms in a step of its own after the second proton has left; the figure "
                        "does not draw the state between the two",
                    ),
                )


def lattice_hop(ctx):
    """One lattice O moves onto its neighbour; O2 leaves and two vacancies remain.

    Grimaud et al. 2017, Fig. 4e, the route that gives O2 from two lattice oxygens: of two
    lattice O on one metal the protonated one loses its proton (1); the other O moves onto it
    and leaves a vacancy (2, no electron); O2 leaves and a second vacancy remains (3, no
    electron); both vacancies are refilled as OH (4, 5); the position the O moved from loses
    its proton (6). The figure refills the position that carried the O-O unit first; the other
    order of the two refills is written as well.
    """
    fam = "lattice_hop"
    source = "Route of Grimaud 2017 (Fig. 4e, perovskites) that gives O2 from two lattice oxygens"
    for a, b in _lattice_pairs(ctx):
        site = f"{a}+{b}"
        for mover, host in ((a, b), (b, a)):

            def n(m, h, mover=mover, host=host, site=site):
                return ctx.node({mover: m, host: h}, fam, site)

            start, both, hopped, empty, oh_oh = (
                n("O", "OH"),
                n("O", "O"),
                n("empty", "OO"),
                n("empty", "empty"),
                n("OH", "OH"),
            )
            head = [
                (start, both, 0, 0, f"O_lat-H at {host} -> O_lat + H+ + e-."),
                (
                    both,
                    hopped,
                    0,
                    0,
                    f"The O of {mover} moves onto the O of {host} without an electron: an O-O unit at {host}, a "
                    f"vacancy at {mover} (step 2 of Grimaud 2017, Fig. 4e).",
                ),
                (
                    hopped,
                    empty,
                    0,
                    1,
                    "The O-O unit leaves as O2 without an electron; two vacancies remain (step 3 of Grimaud 2017, "
                    "Fig. 4e).",
                ),
            ]
            last = (oh_oh, start, 0, 0, f"O_lat-H at {mover} -> O_lat + H+ + e-.")
            for refill, as_drawn in (((host, mover), True), ((mover, host), False)):
                half = ctx.node({refill[0]: "OH", refill[1]: "empty"}, fam, site)
                links = head + [
                    (empty, half, 1, 0, f"V_O at {refill[0]} + H2O -> O_lat-H + H+ + e-."),
                    (half, oh_oh, 1, 0, f"V_O at {refill[1]} + H2O -> O_lat-H + H+ + e-."),
                    last,
                ]
                ctx.oer_cycle(
                    f"{fam}_{a}_{b}_{mover[1:]}H_{refill[0][1:]}R_{refill[1][1:]}R",
                    links,
                    fam,
                    _transferred(
                        ctx,
                        a,
                        b,
                        source,
                        "" if as_drawn else "The two vacancies are refilled in the other order than drawn",
                    ),
                )


FAMILIES = (
    Family(
        "aem",
        aem,
        "oer",
        "Adsorbate evolution (mononuclear) on terminal ligand and open metal sites",
        ["rossmeisl2005", "rossmeisl2007", "man2011", "dionigi2020", "shi2025"],
        core=True,
        order=10,
    ),
    Family(
        "surface_bridge",
        surface_bridge,
        "oer",
        "Vacancy refill / oxidation cycle on bridging O sites",
        ["dionigi2020"],
        core=True,
        order=20,
    ),
    Family(
        "pair_coupling",
        pair_coupling,
        "oer",
        "O/O coupling between two sites of the same class within the pair cutoff",
        ["hao2021", "exner2023"],
        core=True,
        order=30,
    ),
    Family(
        "terminal_bridge_coupling",
        terminal_bridge_coupling,
        "oer",
        "Coupling of a terminal-class O with a neighbouring bridge O",
        ["hao2021"],
        core=True,
        order=40,
    ),
    Family(
        "bifunctional",
        bifunctional,
        "oer",
        "Bifunctional cycles with a neighbouring proton acceptor, including Exner's BF-I and BF-II",
        ["song2019", "bai2021", "halck2014", "exner2023"],
        core=True,
        order=50,
    ),
    Family(
        "hydrated",
        hydrated,
        "oer",
        "Bound-water refill and local H-transfer variants",
        ["shi2025"],
        core=True,
        order=60,
    ),
    Family(
        "walden",
        walden,
        "oer",
        "Mononuclear-Walden and bifunctional-Walden cycles: O2 leaves as water attaches, no bare site",
        ["exner2023walden", "usama2025"],
        core=True,
        order=65,
    ),
    Family(
        "oo_oo",
        oo_oo,
        "oer",
        "OO/OO recombination (O4) hypothesis on terminal pairs; writes separate TS-search seeds",
        ["binninger2022", "exner2023"],
        core=False,
        order=70,
    ),
    Family(
        "lattice_vacancy",
        lattice_vacancy,
        "oer",
        "Lattice-oxygen route through M-OO next to an oxygen vacancy: a neighbouring lattice O joins the "
        "adsorbate; O2 leaves as water goes to the metal or into the vacancy",
        ["mefford2016", "zhou2020", "zhang2021", "wang2023"],
        core=False,
        order=72,
    ),
    Family(
        "lattice_ring",
        lattice_ring,
        "oer",
        "Lattice-oxygen route through an O-O bond between the adsorbed O and a neighbouring lattice O; the "
        "O-O unit then sits on the lattice position",
        ["huang2019"],
        core=False,
        order=74,
    ),
    Family(
        "lattice_pair",
        lattice_pair,
        "oer",
        "Two neighbouring lattice O bond as the second loses its proton; O2 leaves while water refills one of "
        "the two positions (dual-metal-site route)",
        ["zhang2021", "wang2023"],
        core=False,
        order=76,
    ),
    Family(
        "lattice_hop",
        lattice_hop,
        "oer",
        "One lattice O moves onto its neighbour and both leave as O2; two vacancies remain and are refilled",
        ["grimaud2017"],
        core=False,
        order=78,
    ),
)


def register(registry):
    for family in FAMILIES:
        registry.add_family(family)
