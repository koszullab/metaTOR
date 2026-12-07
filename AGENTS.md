# Working on metaTOR

The instructions for coding agents, here and nowhere else (CONVENTIONS.md
§ 21): Copilot and Claude Code read this file. Do not add a `CLAUDE.md`, which
would switch Claude Code off reading it; a personal one holding the line
`@AGENTS.md` is ignored by git.

metaTOR clusters the contigs of a metagenome assembly into MAGs from the Hi-C
contacts between them (metaHiC), clusters the contigs of mobile genetic
elements, and finds their host MAGs. Read [README.md](README.md) and the
[documentation](https://koszullab.github.io/metaTOR/) first; the project's
conventions are
[koszullab/.github's CONVENTIONS.md](https://github.com/koszullab/.github/blob/main/CONVENTIONS.md).

## Commands

```bash
uv sync                                         # the environment
uv run pytest                                   # the tests, with coverage
uv run ruff check . && uv run ruff format .     # lint and format
uv run ty check src                             # types
uv run pre-commit install                       # the hooks
uv run --only-group docs zensical serve         # the documentation, at http://localhost:8000
uv run bump-my-version bump minor               # a release (docs/contributing.md)
```

## Layout

```text
src/metator/cli.py              the command line: one click command per step, and pipeline
src/metator/<module>.py         the steps (network, partition, validation, markers, mge, host) and
                                the outputs (dump, outputs, figures)
src/metator/metacool.py         the map (.metacool), read and written through metacooler
src/metator/report.py           the report of a run (metator report), with templates/report.html.j2
src/metator/_report/            chromokit's report kit: never edited (chromokit sync replaces it)
src/metator/_micomplete.py      miComplete, patched, run as `python -m metator._micomplete`
tests/                          pytest; tests/synthetic.py, the mock community most tests run on
tests_data/                     the test data (28 MB, left out of the sdist); its paths stay
docs/                           the site's pages: cli.md the command line, formats.md the files
```

## Rules

- **A pull request is reviewed as a whole, and tested at its head**: the
  maintainer squash-merges it, so a pull request is one change, whatever its
  commits. A review says how the whole change affects the package: its
  behaviour, outputs, command line, Python API and docs. This applies to the
  brief given to an independent reviewer too. The test suite runs on the head
  of the pull request only, not at every commit.
- **A change a user can notice carries its changelog entry**, under
  `## Unreleased` in `docs/changelog.md`, ending with a link to its pull
  request.
- **Every commit is a Conventional Commit:** `type(scope): summary`, and a body
  that says why.
- **Coverage stays at 80 %**, overall and on the lines a pull request changes:
  `uv run diff-cover coverage.xml --compare-branch=origin/master --fail-under=80`.
- **The command line is tested in-process**, with click's `CliRunner`; a
  subprocess is for third-party programs only.
- **Diagnostics go through logging** (`from metator.log import logger`, the
  logger `metator_logger`), never `print`.
- **Nothing a user calls is renamed** (commands, options, output files,
  modules, the test data's paths): an alias is added instead.
- **The map is the interface between the steps:** a step reads the
  `.metacool` map and stores its results in it, through metacooler
  (`metator.metacool`); only the tests read it object by object, with h5py
  (`tests/hdf5.py`).
- **The report's format is interface** (CONVENTIONS.md § 12, § 18): a key,
  a column, a unit or a MultiQC id of `report.txt` or `report_mqc.yaml` that
  changes or goes raises `FORMAT_VERSION` (`metator/report.py`) and is a
  breaking change; one that comes does not. `docs/formats.md` documents every
  key.
- **The logs:** `metator pipeline` writes `<name>.metator_<date>.log` beside
  its outputs, with hicstuff's header. The single commands write one too, as
  they did before CONVENTIONS.md § 11: they keep it, and a new command writes
  none (it logs to stderr).
- **chromokit's files are never edited**: `overrides/`,
  `docs/stylesheets/chromokit.css`, `docs/javascripts/chromokit.js` and
  `src/metator/_report/`, which `chromokit.json` lists and `npx
  github:js2264/chromokit check` verifies. The template's files take their
  changes from `uvx copier update`.

## Procedures

- **Adding a command:** its code, its tests (in-process), its section in
  `docs/cli.md` (`tests/test_docs.py` fails without it), and its changelog
  entry.
- **Changing the report:** `collect` in `metator/report.py` gathers it,
  `MQC_COLUMNS` are its MultiQC columns, and `templates/report.html.j2`, which
  extends the kit's base, is its page; `docs/formats.md`, "The report of a
  run", documents it. The writers are the kit's.
- **The test data:** most tests run on the mock community of
  `tests/synthetic.py`, drawn from a seed (`METATOR_TEST_SEED` draws
  another); `tests_data/` holds the quickstart's library, which the install
  job of CI runs the pipeline on.
- **Reviewing a pull request:** as a whole, against these rules; run the tests
  at its head.
- **Releasing:** see [docs/contributing.md](docs/contributing.md).
