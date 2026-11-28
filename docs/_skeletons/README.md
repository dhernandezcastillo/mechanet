# Page skeletons

One skeleton per kind of page. Copy the one that fits, keep its order, and replace the text in
capitals. The build ignores this folder.

| Kind | Section | A reader comes to… |
|---|---|---|
| `tutorial.md` | Tutorials | learn by doing, start to finish, and end with a result |
| `recipe.md` | User guide › Recipes | get one task done |
| `explanation.md` | Science | understand what MechaNet does and why |
| `reference.md` | Reference | look up an exact detail |

Rules for every page:

- **MechaNet** in titles and sentences; `mechanet` only for the command, the package and code.
- Examples use the public systems RuO2(110), IrO2(110) and Pt(111). Numbers that are not real
  results say so ("illustrative numbers").
- A picture says in its alt text what it shows. Drawings come from scripts in `images/`.
- Counts of the RuO2(110) example come from substitutions (`{{ n_intermediates }}`,
  `{{ n_steps }}`, `{{ n_cycles }}`, `{{ n_unique }}`, `{{ n_starts }}`), never typed by hand.
- Nothing about a particular HPC system, unpublished runs or people.
