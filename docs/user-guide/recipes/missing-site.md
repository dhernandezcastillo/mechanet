# A site that init missed, or a wrong one

When `init` proposed no site on an atom you want to study, a site you do not want, or a site of
the wrong kind or state. Correct it before `mechanet generate`: the sites decide every
intermediate of the campaign.

## Steps

1. Find the atom's ID. Open `slab/site_map.html` in a browser and hover the atom: `a0016` is
   the 16th atom of the slab file that project.yaml names. The page also lists the sites `init`
   proposed.

2. Edit `sites:` in project.yaml, one entry per site:

   ```yaml
   sites:
     - {id: a0016, kind: bridge, native: O}
     - {id: m0038, kind: open_metal, native: empty, metal: a0038}
     - {id: a0050, kind: terminal, native: OH}      # added (illustrative ID)
   ```

   - Delete an entry to drop a site.
   - `kind`: `terminal` (an O on one metal), `bridge` (on two), `mu3` (on three or more),
     `framework` (a lattice O made reactive) or `open_metal` (a bare metal).
   - `native`: what the site holds in the slab: `O`, `OH` or `H2O` for an oxygen, as many H as
     sit on it; `empty` for an open metal site.
   - An open metal site points where its missing ligand would be; `direction: [0, 0, 1]` points
     it elsewhere.

3. Build the campaign again. A campaign is never overwritten: if nothing has run in the old one,
   move it away first; otherwise build into another folder with `mechanet generate --out DIR`.

   ```bash
   mv campaign campaign_before
   mechanet generate
   ```

4. Check `campaign/sites.csv`: every site with its kind, its state and the metals it binds.

## If it goes wrong

| What you see | What it means | What to do |
|---|---|---|
| `Site a0050: native state 'O' disagrees with the slab (1 H)` | The slab has an H on that O | `native: OH` |
| `Site a0016: kind 'terminal' needs 1 metal neighbour(s), found 2` | The O bridges two metals | `kind: bridge` |
| `Open metal site m0016: a0016 is O, not a metal` | The ID names a ligand | Use the ID of the metal |
| `Output directory is not empty: ...; a campaign is never overwritten` | The folder holds a campaign | Step 3 |

Related: [Tutorial 2](../../tutorials/own-slab.md#4-correct-what-was-detected) · [the reference surface and its sites](../../science/sites.md) · [project.yaml](../../reference/project-yaml.md)
