# Roadmap and open questions

:::{admonition} In one paragraph
:class: mn-summary
A change to MechaNet passes through two lists before it reaches the changelog. A question that
was looked at and left open on purpose is an entry of the
[open design questions](../pending.md), with what is known and what a fix would change, and
the code carries its ID in a comment, `PENDING(<id>)`, where a fix would go. Once it is
decided, the steps to build it are written out in the
[planned improvements](../planned.md), under the same ID. Once it is built, both entries go,
together with the comments, and the change is described in the [changelog](changelog.md).
:::

`tests/test_pending.py` keeps the first list and the code in agreement: it fails when an
entry has no `PENDING(<id>)` comment in the code, or a comment has no entry, and it checks that
every planned improvement is also an open question. Each planned improvement is written for
someone who was not part of the work that led to it: what happens today, what to build, where
in the code and which tests to add. Both lists are meant for developers more than for users of
MechaNet; [Contributing](contributing.md) says how a change is checked.

```{toctree}
:maxdepth: 1

/pending
/planned
```
