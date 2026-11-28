# UMA with a Hugging Face token

When `mechanet models uma` says that UMA's model file is missing and needs an account.

**What the token is for.** UMA's model file is gated: Hugging Face gives it only to accounts
that have been granted access. In a web browser, being logged in shows who you are; a program
that downloads the file, such as fairchem or `mechanet models uma --download`, shows your token
instead. The token only serves to get the file from Hugging Face. UMA always runs on your own
computer, never on Hugging Face, so the calculations themselves never use the token. Downloading
the file in your browser while logged in (way A) needs no token at all.

UMA's own documentation sets the token up this way. Do it once:

1. Log in to Hugging Face and ask for access on the
   [model page](https://huggingface.co/facebook/UMA). Requests are reviewed: wait for the
   e-mail that grants it.
2. Create a token at <https://huggingface.co/settings/tokens>. UMA's documentation asks for the
   permission "Read access to contents of all public gated repos you can access": a token of
   type **Read** has it; for a **Fine-grained** token, tick it.
3. Give the token to the computer that downloads (on an HPC system, the login node). `hf` comes with
   fairchem, so run this in the UMA environment:

   ```bash
   hf auth login
   ```

   and paste the token when asked (`huggingface-cli login` in older versions). Recent versions
   first ask how to log in: choose "Paste an access token". If asked whether to add the token
   as a git credential, answer no. The token is saved in your home folder
   (`~/.cache/huggingface/token`), where later downloads find it.

   Or set the `HF_TOKEN` variable for this session only. This line reads it without showing it
   or keeping it in the shell's history (paste the token, then press Enter):

   ```bash
   read -rs HF_TOKEN && export HF_TOKEN
   ```

Then either:

- **download UMA into the models folder** (way B): `mechanet models uma --download`. Best on an
  HPC system: jobs then need neither the internet nor the token;
- or **let fairchem download it on the first run**, as UMA's documentation does: when the
  computer that runs `mechanet prescreen --calculator uma` has internet, nothing more is needed,
  and the model goes to fairchem's cache (`~/.cache/fairchem`, or the folder in
  `FAIRCHEM_CACHE_DIR`). Fine on your own computer; on an HPC system, many jobs starting together
  would each download 2.3 GB, and nodes without internet cannot.

`mechanet models uma` says whether a token is found, and where: in `HF_TOKEN`, or in the file
that `hf auth login` saved. Only Hugging Face can tell whether the token gives access to UMA:
`--download` finds out.

**Keep the token to yourself.** It works like a password to your Hugging Face account:

- never put it in job scripts, shared folders, notebooks you share, or MechaNet's options;
- a token of type Read can only read: it cannot change anything on your account;
- if it may have leaked, or you no longer need it, delete it at
  <https://huggingface.co/settings/tokens>; `hf auth logout` removes it from the computer.

MechaNet never shows, stores or records the token: huggingface_hub reads it, and results record
only the model file's name and SHA-256.

**When Hugging Face refuses**, MechaNet says which case it is:

- no token found here (401): steps 1 to 3;
- a token that Hugging Face did not accept (401), mistyped, expired or deleted: create a new
  one and log in again with it (recent versions need `hf auth login --force` to replace a saved
  token);
- no access yet (403): the request of step 1 is still waiting, or a fine-grained token lacks
  the permission of step 2;
- "HF_HUB_OFFLINE is set": run `unset HF_HUB_OFFLINE` for the download; jobs may keep it.

## UMA's two reference files

fairchem's own download also fetches two small files from the model page,
`references/iso_atom_elem_refs.yaml` and `references/form_elem_refs.yaml`. fairchem uses them
only for an isolated single atom (one atom alone in a box, without periodic boundaries) and in
its formation-energy wrapper. The energies and forces of slabs and molecules come from the model
file, which carries its own element references. MechaNet uses neither, so the model file alone
gives the same results (read in fairchem-core 2.24's source).

Related: [model files without internet](model-files.md) · [pre-screening](../prescreening.md)
