# Contributing and building the docs

:::{admonition} In one paragraph
:class: mn-summary
A change to MechaNet comes with its tests and passes the checks that run on every pull
request: the test suite on Linux with Python 3.10 to 3.13 and on Windows and macOS, ruff, and
a build of these pages in which any warning is an error. Three tests guard what must not move:
the public surface of every version, the agreement between the open design questions and the
code, and a frozen build of an example project (its network, states and coordinates). The pages are Markdown in `docs/`, much of
the reference is written from the code at every build, and two scripts make the numbers and
figures of the RuO2(110) example.
:::

## Tests

From a clone of the repository:

```bash
$ pip install -e ".[test]" ruff
$ python -m pytest -q
```

The checks of a pull request (`.github/workflows/tests.yml`, also run on every push to `main`)
are three jobs: on Linux, ruff and the test suite with Python 3.10, 3.11, 3.12 and 3.13; on
Windows and macOS, the test suite with Python 3.12, where the tests of the SLURM side that need
POSIX signals or shell scripts are skipped on Windows; and the build of these pages. The test
suite needs neither VASP nor SLURM: it runs stand-ins for both (`tests/support.py`). If the
checkout lies in a synchronised folder (OneDrive, Dropbox), run the suite from a copy outside
it.

## Style

ruff checks and formats `src` and `tests` with the settings of `pyproject.toml`: lines of up to
120 characters, the rules E, F, W and B (but B905), and long lines allowed in the two test files
that hold whole VASP and sbatch programs.

```bash
$ ruff check src tests
$ ruff format --check src tests
```

The pages follow their own rules: **MechaNet** in titles and sentences and `mechanet` only for
the command, the package and code; examples on RuO2(110), IrO2(110) and Pt(111); and nothing
about a particular HPC system, unpublished work or people. `docs/_skeletons` has one skeleton per
kind of page (tutorial, recipe, explanation, reference) with these rules in its `README.md`,
and a page opens with an "In one paragraph" summary.

## Building these pages

```bash
$ pip install -r docs/requirements.txt -e .
$ python -m sphinx -E -W --keep-going -b html docs docs/_build/html
```

`docs/requirements.txt` pins the tools that Read the Docs and the checks install (Sphinx 9.2,
MyST-Parser, the PyData Sphinx Theme, sphinx-design, sphinx-copybutton); Sphinx 9.2 needs
Python 3.13 or newer, the Python of both. The extra `docs` of `pyproject.toml` asks for the
same tools without pinning them and needs Python 3.11 or newer. `-W` turns every warning into
an error, as on Read the Docs, `--keep-going` reports all of them at once, and `-E` reads every
page again. Open `docs/_build/html/index.html`.

At every build, `docs/conf.py` writes the command reference, the settings of `project.yaml`,
the plugin catalog, the literature list and its BibTeX file and the family pages from MechaNet
itself, with the descriptions in `docs/_data`, and what's new, the citation and the table of
the [compatibility promise](compatibility.md) from the files of the repository. A command, a
setting or a family that the code has and `docs/_data` does not describe stops the build, and
so does a description of one the code does not have.

## The example numbers and figures

The pages quote the RuO2(110) example as MechaNet builds it, and show figures made with
illustrative numbers. Two scripts in `docs/data` make them. Run them from the checkout when a
change to MechaNet changes what they show, and commit what they write:

```bash
$ python -B docs/data/make_snapshot.py
$ python -B docs/data/make_demo.py
```

**`make_snapshot.py`** (about 6 minutes) builds the example in a temporary folder and writes
`docs/data/ruo2_snapshot.json`: the counts, the network, the cycles and the starts of the
example as `mechanet generate` builds it, what other scopes and the example projects cost, and
the text `mechanet show-cycle` prints for one cycle. It also copies the site map that
`mechanet init` writes to `docs/_extra/site-map-ruo2.html`, after checking that neither names
anything of the machine it ran on. Run it when a change alters the network, the starts or the
printed cycles of the example: every count of the example in these pages comes from this file.

**`make_demo.py`** (about 2.5 minutes) runs MechaNet with the stand-in for VASP of the test
suite and one for SLURM, so every energy in its figures is made up and says so. It writes the
figures in `docs/images` (the screenshots with headless Edge or Chrome, if it finds one), the
example status page `docs/_extra/status-example.html`, and in `docs/data/demo` what each
command printed. Run it when a change alters the status page, the analysis or the figures of
tutorials 4 and 6.

## A new version

The version is set in `pyproject.toml`, in `src/mechanet/__init__.py` and in `CITATION.cff`
(with its date); the build of these pages stops when `CITATION.cff` names another version than
the package. The changelog gets an entry whose first paragraph sums up the version, since
[What's new](whats-new.md) shows that paragraph. The install line of
[Install](../get-started/install.md#with-pip) names the tag of the version. In the commit that
sets the version, write the list of what it offers:

```bash
$ python tests/test_public_surface.py --write
```

It writes `tests/data/public_surface_<version>.json` (it does not replace a list that exists)
and prints the line to add to `VERSIONS` in `tests/test_public_surface.py`; without both, the
test fails ([compatibility promise](compatibility.md)).

## Open design questions

A question left open on purpose is an entry of `docs/pending.md`, and its ID is in a
`PENDING(<id>)` comment where a fix would go; `tests/test_pending.py` fails when the two
disagree. Settling one removes the entry, its comments and its ID from the list in that test;
a decided change waits in `docs/planned.md` under the same ID until it is built
([roadmap and open questions](roadmap.md)).
