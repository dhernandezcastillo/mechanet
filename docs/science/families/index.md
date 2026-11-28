# Mechanism families

:::{admonition} In one paragraph
:class: mn-summary
A family writes one kind of mechanism for every site, or pair of sites, it applies to. Seventeen
are built in: twelve for oxygen evolution, seven of them built by default; three for chlorine
evolution; and two that build surfaces instead of cycles. Every family names the papers it
follows. Its cycles are hypotheses: geometry optimisation decides which of their intermediates
exist as minima, and nothing here identifies the catalytic flux.
:::

```{raw} html
:file: ../../_generated/hero_network.svg
```

{.mn-figcap}
The network the seven default families build on RuO2(110). Each family has a page with one of its cycles drawn from this network.

Every family is a set of proposed paths. Geometry optimization establishes which starting
guesses become stationary structures; nothing here identifies the catalytic flux.

| Family | Intermediates and steps | Motivation |
|---|---|---|
| [`aem`](aem.md) | \*OH, \*O, \*OOH, \*OO on each terminal site and open metal; conventional release and a bound-OO branch | Adsorbate evolution mechanism, the CHE standard [Rossmeisl 2005, 2007; Man 2011] |
| [`surface_bridge`](surface_bridge.md) | Oxidation of bridging OH/O, bridge-bound OOH/OO, O vacancy and water refill | Surface-bridge cycles on LDH edges [Dionigi 2020] |
| [`pair_coupling`](pair_coupling.md) | Adjacent O/O of the same site class, coupled O2-like structure, both sites emptied, every ordering of refill and deprotonation | O–O coupling (lattice-oxygen-like) hypotheses [Hao 2021; Exner 2023] |
| [`terminal_bridge_coupling`](terminal_bridge_coupling.md) | A terminal O coupling to a neighbouring bridge O | [Hao 2021] |
| [`bifunctional`](bifunctional.md) | Proton transfer from the donor's OOH or water attack to a neighbouring acceptor; Exner's BF-I and BF-II and their resolved variants | [Halck 2014; Song 2019; Bai 2021; Exner 2023] |
| [`hydrated`](hydrated.md) | Bound-water refill, H2O/OH/O tautomers, local proton relays | [Shi 2025] |
| [`walden`](walden.md) | \*OH → \*O → \*OOH → \*OO, then O2 leaves as water attaches (\*OO + H2O → \*OH + O2 + H⁺ + e⁻); and the same with the proton of the water attack going to a neighbouring O. The bare site is not an intermediate | Mononuclear-Walden and bifunctional-Walden mechanisms [Exner 2023, Adv. Sci.; Usama 2025] |
| [`oo_oo`](oo_oo.md) | Two neighbouring OO groups and distal-O release; O4 kept as a transition-state seed | [Binninger 2022; Exner 2023] |
| [`lattice_vacancy`](lattice_vacancy.md) | M–OH + O(lattice) → M–OO next to a vacancy; O2 leaves as water goes to the metal, or into the vacancy (the metal is then bare for one step) | Lattice-oxygen mechanism [Mefford 2016; Zhou 2020; Zhang and Chai 2021 through Wang 2023] |
| [`lattice_ring`](lattice_ring.md) | The adsorbed O bonds to a lattice O; with water the metal gets OH and the O–O unit sits on the lattice position, from where O2 leaves | [Huang 2019] |
| [`lattice_pair`](lattice_pair.md) | Two lattice O bond as the second loses its proton; O2 leaves while water refills one of the two positions | Dual-metal-site route [Zhang and Chai 2021 through Wang 2023] |
| [`lattice_hop`](lattice_hop.md) | One lattice O moves onto its neighbour; O2 leaves and two vacancies are refilled | [Grimaud 2017] |
| [`cer_volmer_heyrovsky`](cer_volmer_heyrovsky.md) | \* + Cl⁻ → \*Cl + e⁻; \*Cl + Cl⁻ → \* + Cl2 + e⁻ on bare metal sites | [Hansen 2010] |
| [`cer_volmer_tafel`](cer_volmer_tafel.md) | Two Volmer steps and 2 \*Cl → Cl2 on neighbouring sites | [Hansen 2010] |
| [`cer_ocl`](cer_ocl.md) | \*O + Cl⁻ → \*OCl + e⁻; \*OCl + Cl⁻ → \*O + Cl2 + e⁻ on O-covered sites | [Hansen 2010] |
| [`coverage`](coverage.md) | Terminations only, for surface Pourbaix diagrams | [Hansen 2008] |
| [`enumerated`](enumerated.md) | Every occupancy of chosen sites, every elementary step, every balanced cycle | [Govind Rajan 2020] |

Two-site families pair sites within `scope.pair_max_distance_A` (3.3 Å by default). This is
a declared search boundary, not proof that more distant chemistry is impossible.

## Lattice-oxygen routes

In the families above an oxygen of the surface takes part only
through M=O: `terminal_bridge_coupling` makes M=O, bonds it to the neighbouring bridging O and
empties both sites. The published lattice-oxygen mechanisms run differently, and four families
write them step by step. None is in the default set; name them in `scope.families` or use the
scope `all`. In the site model the metal site is a terminal-class site and a lattice O is a
bridge-class site (an O on two or more metals), so the routes are written for every such pair
within the pair distance, and every cycle says whether its two sites share a metal centre,
as the two oxygens do in the sources.

Three of the four sources draw the O–O bond, or the O that changes its site, in the same step
as a proton–electron pair. Each such cycle is written twice: as drawn (`..._concerted`) and
with that step in two parts (`..._resolved`), first the proton–electron pair, then the
rearrangement without an electron. The state between the two parts is M=O next to the lattice
O. Mefford et al. separate the step this way in the caption of their figure (1E and 1C) and
decide between the adsorbate mechanism and the lattice mechanism by which of the two isomers,
M=O or M–OO next to the vacancy, is lower; Huang et al. name M=O and the ring as the isomers
that tell the mechanisms apart. Here that comparison is a step with a free energy: when the
rearrangement is uphill, the resolved cycle has no limiting potential and is reported with
its uphill chemical step ([descriptors](../descriptors.md)), and the concerted cycle carries the whole cost in its first
step. For Huang's ring and the dual-metal-site route the resolved form is not drawn in the
sources; the cycle says so.

What this does and does not say:

* The cycles are transferred hypotheses. The sources are perovskites, a lithium cobalt oxide
  and a cobalt oxyhydroxide; nothing here says a lattice oxygen takes part on another surface.
* What was read of each source is in its literature record (`mechanet.literature`): the main
  text of Huang et al. and the review of Zhang and Chai were not consulted, only the figure
  of the first and the reproduction of the scheme of the second.
* A lattice oxygen that is no reactive site cannot take part. On surfaces whose lattice
  oxygens sit on three metals, declare the ones next to the metal site as sites
  ([sites in project.yaml](../../reference/project-yaml.md#sites)).
* The step in which a lattice O joins the adsorbate changes two sites at once. `pathways`
  does not propose such steps by itself; it uses the ones these families write.
* A relaxation can pass from one isomer to the other by itself, with atoms changing places:
  the outer O of M–OO drops into the vacancy, or a lattice O leaves its place for the adsorbed
  O. Such structures are read by the atom that sits on each site
  ([reading a relaxed structure](../relaxed-structures.md#a-site-is-read-by-the-atom-that-sits-on-it)).

```{include} ../../_generated/family_toc.md
```
