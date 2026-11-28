# The method in brief

:::{admonition} In one paragraph
:class: mn-summary
MechaNet turns one slab file into the free energies of the mechanisms the literature proposes for
a reaction on it. It finds the reactive sites, builds every intermediate, step and catalytic cycle
that the mechanism families write, places starting structures for each intermediate, runs them
through a staged VASP protocol, reads what each relaxation became, and evaluates the cycles under
the computational hydrogen electrode. It builds a finite, literature-guided set of hypotheses on one
surface and computes thermodynamics: no barriers, no rates.
:::

```{raw} html
<div class="mn-chain" role="list">
  <a class="mn-chain-step" role="listitem" href="sites.html"><b>Slab and sites</b><span>the reference surface, its reactive sites, its symmetry</span></a>
  <a class="mn-chain-step" role="listitem" href="network.html"><b>Network</b><span>intermediates, steps and cycles from the mechanism families</span></a>
  <a class="mn-chain-step" role="listitem" href="starting-structures.html"><b>Starting structures</b><span>one or more for each intermediate</span></a>
  <a class="mn-chain-step" role="listitem" href="stages.html"><b>DFT</b><span>staged, restartable VASP runs on your HPC system</span></a>
  <a class="mn-chain-step" role="listitem" href="relaxed-structures.html"><b>Reading the results</b><span>what each relaxation became</span></a>
  <a class="mn-chain-step" role="listitem" href="thermodynamics.html"><b>Free energies</b><span>the computational hydrogen electrode</span></a>
  <a class="mn-chain-step" role="listitem" href="descriptors.html"><b>Answers</b><span>limiting potentials, the best route, Pourbaix diagrams</span></a>
</div>
```

Each part below is the opening paragraph of its own page, in the order of the chain above; the
page gives the exact rules and their sources.

## 1 · Slab and sites

```{include} sites.md
---
start-after: ":class: mn-summary"
end-before: ":::"
---
```

[The reference surface and its sites](sites.md)

## 2 · Network

```{include} network.md
---
start-after: ":class: mn-summary"
end-before: ":::"
---
```

[The network](network.md) · [The mechanism families, one page each](families/index.md)

## 3 · Starting structures

```{include} starting-structures.md
---
start-after: ":class: mn-summary"
end-before: ":::"
---
```

[Starting structures](starting-structures.md)

## 4 · DFT

```{include} stages.md
---
start-after: ":class: mn-summary"
end-before: ":::"
---
```

[How a structure is computed](stages.md)

## 5 · Reading the results

```{include} relaxed-structures.md
---
start-after: ":class: mn-summary"
end-before: ":::"
---
```

[Reading a relaxed structure](relaxed-structures.md)

## 6 · Free energies

```{include} thermodynamics.md
---
start-after: ":class: mn-summary"
end-before: ":::"
---
```

```{include} vibrations.md
---
start-after: ":class: mn-summary"
end-before: ":::"
---
```

[Thermodynamics](thermodynamics.md) · [Vibrations and magnetic moments](vibrations.md)

## 7 · Answers

```{include} descriptors.md
---
start-after: ":class: mn-summary"
end-before: ":::"
---
```

```{include} pathways.md
---
start-after: ":class: mn-summary"
end-before: ":::"
---
```

```{include} pourbaix.md
---
start-after: ":class: mn-summary"
end-before: ":::"
---
```

[Descriptors](descriptors.md) · [Pathway discovery](pathways.md) · [Surface Pourbaix diagrams](pourbaix.md)

## Which surface the mechanisms run on

```{include} coverage.md
---
start-after: ":class: mn-summary"
end-before: ":::"
---
```

[Coverage and candidate surfaces](coverage.md)

## What it leaves out

```{include} limits.md
---
start-after: ":class: mn-summary"
end-before: ":::"
---
```

[Limits](limits.md) · [Literature](literature.md)
