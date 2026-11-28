# Surface Pourbaix diagrams

:::{admonition} In one paragraph
:class: mn-summary
A surface Pourbaix diagram shows which computed termination of the surface is the most stable at
each pH and potential. The formation free energy of each termination from the reference surface is
a plane in potential and pH, and the diagram is their lower envelope, found exactly. Only computed
terminations can appear, and one that gives the product off without electron transfer is left out.
:::

```{figure} ../images/pourbaix-ruo2.png
:alt: Surface Pourbaix diagram of the computed terminations of RuO2(110), with illustrative numbers

A surface Pourbaix diagram as `mechanet pourbaix --plot` draws it (illustrative numbers).
```

Every computed node forms from the reference surface and the reaction's formation species
(H2O and H⁺ for OER; also Cl⁻ for CER). Its CHE formation free energy is linear in the
potential and the pH,

    ΔG_f(U_SHE, pH) = A + B U_SHE + C pH,   B = −n_e,

where C is the pH slope of the formation species' chemical potentials: −ν(H⁺) kT ln10 when
H⁺ is the only one that depends on the pH, plus the slope of any plugin species whose rule
does (OH⁻, a buffer ion). On the RHE scale C becomes C + n_e kT ln10, which vanishes for
terminations reached by proton-coupled electron transfers only. A plugin rule that is not
linear in the pH is refused here, since the regions would no longer be polygons. The stable region of each termination
is the convex polygon where its plane is lowest (computed exactly by half-plane clipping);
the transitions at a given pH are the exact breakpoints of the lower envelope. Symmetry
images are not repeated; configurational entropy and interactions beyond the computed cell
are neglected, and terminations that were not computed cannot appear. The `coverage` family
enumerates terminations of chosen sites for this purpose [Hansen 2008].

## Candidates

The most stable surface is not the only one worth a mechanism: a surface
within the error of the method of the stable one may be the one that is there. For a
potential window at one pH, `mechanet pourbaix --window` lists every surface that is stable
somewhere in the window or within a margin (0.2 eV per cell by default) of the stable one
somewhere in it. With ΔG_i(U) = a_i + b_i U, the distance of surface i above the stable one,
a_i + b_i U − min_j (a_j + b_j U), is convex in U (a line minus a concave envelope), so its
minimum over the window lies at an end of the window or where the stable surface changes;
these points are evaluated and nothing is sampled. For a stable surface the *lead* is the
largest distance by which it stays below every other surface on its stable range inside the
window, found the same way on the envelope of the others. The same surfaces are the points
(n_i, ΔG_i(U_ref)) over the electrons released: the corners of their lower convex hull are the
surfaces that are stable at some potential, and two neighbouring corners are equally stable at
U_ref + (ΔG_2 − ΔG_1)/(n_2 − n_1), a transition of the diagram.

The product is not a reservoir of the diagram (above 1.23 V vs RHE, evolving O2 would
undercut every termination), so a node that holds it bound can look stable although it
gives it off. A node whose chemical release of the product (no electron, no proton: the
same at every U and pH), such as \*OO → \* + O2, is downhill is left out and listed
(`--keep-transient` shows it); the release steps are the network's edges and the steps
`mechanet pathways` would propose, as for the resting states ([descriptors](descriptors.md)). A node whose release is electrochemical, such as
\*OOH → \* + O2 + H⁺ + e⁻, stays, and every region and transition where that release runs
downhill is flagged (`releases_product_downhill`, a † on the plot): there it is an
intermediate under turnover rather than a resting termination.
