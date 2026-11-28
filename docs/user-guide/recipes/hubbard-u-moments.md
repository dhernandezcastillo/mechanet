# Hubbard U and starting moments

When your oxide needs DFT+U, or its metals should start from other magnetic moments than `init`
proposed.

MechaNet writes MAGMOM, atom by atom, and the LDAU tags into the INCAR of every stage, from the
`vasp:` section of project.yaml. Set them before `mechanet generate`.

## Steps

1. Read what `init` proposed. For RuO2(110): `magmom_by_element: {O: 0.0, Ru: 1.0, H: 0.0}` and
   `dft_u: null`. `init` offers the Materials Project U (on d, LDAUTYPE 2) for Co, Cr, Fe, Mn,
   Mo, Ni, V and W in oxides and fluorides, and asks first; it has none for Ru or Ir. Starting
   moments come from a high-spin table, 0.6 μB for a metal not in it, 0 for O and H.

2. Change them in project.yaml (illustrative values):

   ```yaml
   vasp:
     dft_u: {Ru: {L: 2, U: 2.0, J: 0}}   # elements not listed get no U
     magmom_by_element: {O: 0.0, Ru: 1.5, H: 0.0}
     magmom_default: 0.0                 # elements missing from the map
   ```

   `magmom_by_id: {a0038: 1.0}` sets one atom and wins over its element. At `init`,
   `--dft-u Ru=2.0` sets U from the start (`Ru=2.0:2:0.5` also L and J; `none` for no U).

3. Build the campaign and check what the jobs will use:

   ```bash
   mechanet generate
   mechanet plan
   ```

   `campaign/method_card.json` lists `hubbard_u` and `starting_moments`.

A campaign reads project.yaml only at `generate`, and the first `prepare` or `submit`, a
preview too, fixes these settings in the plan of each state. To try other values, build a new
campaign, `mechanet generate --out campaign_u2`, and name it in later commands
(`mechanet plan campaign_u2`).

## If it goes wrong

| What you see | What it means | What to do |
|---|---|---|
| `Explicit MAGMOM map has no value for ... (H); add it to vasp.magmom_by_element or set vasp.magmom_default` | An element has no starting moment | Add it, or set `magmom_default` |
| `MAGMOM of the 01_loose template has 48 values for the 49 atoms of ...` | Your own INCAR templates give MAGMOM as a list (one value per atom of the bare slab) and project.yaml sets no moments: a project that an older `init` wrote before it read such lists, or a list that does not match the slab; `generate` warns about it | Set `magmom_by_element` (or `magmom_by_id`), then build again |
| `Prepared protocol changed for STATE; use a new campaign to preserve provenance` | The campaign's settings changed after preparation | Restore them, or build a new campaign |
| `a lattice translation of the slab (...) is not used: vasp.magmom_by_id ...` from `generate` | Two atoms it relates start differently; more intermediates are computed | Give both one moment, or accept it |

Related: [project.yaml](../../reference/project-yaml.md) · [the method card](../writing-it-up.md#the-method-card)
