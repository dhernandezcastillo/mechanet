# Citing MechaNet

:::{admonition} In one paragraph
:class: mn-summary
A study that uses MechaNet cites the software, in the version that ran it, and the papers
behind what it reports: those of the mechanisms its cycles follow, and those of the methods of
its analysis (the computational hydrogen electrode, Gmax(U), surface Pourbaix diagrams, the
search for the route of lowest limiting potential). A campaign records what you need: its
method card names the version, every intermediate, step and cycle in `network.json` carries
the keys of its papers, and `mechanet show-cycle` names them for one cycle. The
[literature](../science/literature.md) page gives every reference, also as BibTeX.
:::

## The software

```{include} ../_generated/citation.md
```

This reference is written from `CITATION.cff` of the repository at every build of these
pages. Cite the version that ran your study: the method card of the campaign records it
(`mechanet_version` in `campaign/method_card.json`, which `mechanet plan` writes), and
`mechanet --version` prints the one installed. The DOI above stands for all versions of
MechaNet; [Zenodo](https://doi.org/10.5281/zenodo.24627797) gives each version a DOI of its own and keeps
its code. `CITATION.cff` names no article about MechaNet itself, so the software is what you cite.

## Credits

MechaNet was conceived and developed by David Hernández-Castillo under the supervision of
Prof. Kai S. Exner (University of Duisburg-Essen).

### Use of AI tools

Much of the code, tests and documentation was written with Claude Code (Anthropic), an AI coding
assistant, under the direction of the author, who designed the methods, made the scientific
decisions, checked the results and is responsible for the content.

An AI tool is not an author of MechaNet or of its citation. A paper about work done with MechaNet
names the tools it used itself, as its journal asks.

## What your results rest on

| You report | Cite | Explained in |
|---|---|---|
| A mechanism: a cycle of a mechanism family | The papers of its `source_ids` (below) | [Mechanism families](../science/families/index.md) |
| A cycle that `mechanet pathways` found, or a step it proposed | Govind Rajan and Carter 2020 ([`govindrajan2020`](../science/literature.md#lit-govindrajan2020)) | [Pathway discovery](../science/pathways.md) |
| Free energies, limiting potentials, overpotentials | Nørskov et al. 2004 ([`norskov2004`](../science/literature.md#lit-norskov2004)) | [Thermodynamics](../science/thermodynamics.md) |
| Gmax(U) | Exner 2020 and 2023, Razzaq and Exner 2023 ([`exner2020`](../science/literature.md#lit-exner2020), [`exner2023`](../science/literature.md#lit-exner2023), [`razzaq2023`](../science/literature.md#lit-razzaq2023)) | [Descriptors](../science/descriptors.md) |
| A surface Pourbaix diagram | Hansen et al. 2008 ([`hansen2008`](../science/literature.md#lit-hansen2008)) | [Surface Pourbaix diagrams](../science/pourbaix.md) |
| Starting structures chosen by pre-screening with an ML potential | Lan et al. 2023 (AdsorbML), among the [method references](../science/literature.md#method-references) | [Pre-screening](../user-guide/prescreening.md) |
| Shared protons read as tautomers, or an intermediate discovered in a relaxed structure | Li et al. 2010, Merte et al. 2012, Tocci and Michaelides 2014; Unsleber et al. 2022 (method references) | [Reading a relaxed structure](../science/relaxed-structures.md) |

## The papers of a mechanism

Every intermediate, step and cycle in `campaign/network.json` carries `source_ids`, the keys of
the papers its family follows, and `mechanet show-cycle ID` names them on the line under the
title of the cycle (`Sources: ...`). The steps that `mechanet pathways` proposes, and the
cycles adopted from it with `pathways --adopt`, carry `govindrajan2020`, the pathway search
they rest on; so do the steps and cycles of the family `enumerated`. These papers motivate a mechanism: they do not vouch for its energies, or for its
occurrence on your surface.

The [literature](../science/literature.md) page lists every key with its reference and what
MechaNet takes from it, and its button downloads them as `mechanet-literature.bib`, whose
entry keys are the keys of `source_ids`. Author lists can be shortened there: check each entry
against its DOI. The method references at the end of that page are not in `network.json` and
not in the BibTeX file.

[Writing it up](../user-guide/writing-it-up.md) shows the method card in full, and the figures
for a paper.
