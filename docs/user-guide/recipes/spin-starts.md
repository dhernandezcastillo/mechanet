# Other magnetic solutions of a finished structure

When a surface may have a lower magnetic solution than the one its relaxation found: its metals
started from the moments of project.yaml, and a structure with another moment on one metal
could lie lower.

A relaxation ends in the magnetic solution its starting moments lead to. Every start of a
campaign begins from the same moments (`vasp.magmom_by_id`, `magmom_by_element`), so which
solution a structure reached is not sampled. `generate --spin` starts finished structures again
at their relaxed positions, from other moments: one start per metal and per moment to try, every
other atom from the moment it ended with. The starts go to a campaign of their own,
`<project>/spin`, which is run and collected like any other.

## Steps

1. Pick the structures. `mechanet record --window 1.0:1.8` lists the candidates and the structure
   each takes its energy from (`record/candidates.csv`); `record/structures.csv` lists every
   structure. Name one as `CAMPAIGN/STATE_ID`, or give `candidates` for all of them.

2. Count first:

   ```bash
   mechanet generate --spin coverage/n_m0038OH_9b2a79__v1 --moments Ru=3,0 --count
   ```

   ```text
   spin: 1 structure, 4 starts (metals a0038, a0046)
     coverage/n_m0038OH_9b2a79__v1: 4 starts (a0038 +1.00 -> +3, a0038 +1.00 -> +0, a0046 +1.00 -> +3, a0046 +1.00 -> +0)
     nothing built (--count)
   ```

   - `--moments ELEMENT=MUB,...` gives the sizes to start from, one value per state you want to
     reach; a little above its moment, as VASP advises for a starting guess. Each start keeps the
     sign its atom's moment has.
   - `--metals` names the atoms that are varied (default: the metals of the open-metal sites).
     They are varied one at a time.
   - A size within `analysis.moment_change_muB` (0.5 μB) of the moment the atom has is the state
     it is in, and gets no start. `--lower` keeps only sizes below it.
   - The other atoms start from the moments the structure ended with, times
     `vasp.carried_moment_factor`, as moments carried from a run without its charge density do.
   - `--count` reads each structure as the build does. A structure that gets no start is listed
     with the reason: the slab as given, atoms it cannot name by the places they hold, or every
     size skipped. An element in `--moments` that none of the varied metals is, a typo say, is
     refused.

3. Build, prepare, submit and collect as for any campaign:

   ```bash
   mechanet generate --spin coverage/n_m0038OH_9b2a79__v1 --moments Ru=3,0
   mechanet submit spin --execute
   mechanet collect spin
   ```

4. Draw the record again: `mechanet record --window 1.0:1.8`. A start that stays the pattern it
   was started from is filed under it as its own structure; one with another moment on a metal is
   another minimum of that pattern. Where a start lies lower, it is the structure that stands for
   the surface.

## What a start is

- Its atoms sit where the structure left them, named by the places they hold
  ([reading a relaxed structure](../../science/relaxed-structures.md)); nothing is oriented or
  placed anew, and no intermediate is merged with a symmetry image.
- state.json holds its moments (`starting_moments`: the atom varied, the moment it had, the one it
  starts from, and the moment of every atom), and `seeded_from` names the structure.
- The MAGMOM of every stage is written from them; with `vasp.restart: carry` the stages after
  01_loose start from the moments 01_loose ended with, as always.
- It is named `<node>__m` and six characters of a hash of its structure and moments, so that two
  spin campaigns never give two different starts one name (a later campaign takes over one start
  per name).
- A start that relaxes into another pattern is filed under that one as held: a spin campaign lists
  only the patterns it starts, like a coverage campaign that does not list a pattern.
  `mechanet review` names it, and `review --discover` adds it.
- The slab as given gets no start: it is computed in the campaigns the structures come from.
- The energies compare with those of the other campaigns: starting moments are among the tags
  that leave the energy surface alone (`mechanet record`).

## Afterwards

`mechanet generate --on ID --from spin` builds a campaign on the surface from its lowest structure
in the spin campaign. The new intermediates take that structure's positions; their moments come
from project.yaml, as in every campaign.

Related: [Hubbard U and starting moments](hubbard-u-moments.md) · [Surface first](../surface-first.md)
