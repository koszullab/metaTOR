# Contributing

Bug reports, suggestions, documentation and pull requests are welcome on
[GitHub](https://github.com/koszullab/metaTOR). We follow the
[fork and pull model](https://docs.github.com/en/pull-requests/collaborating-with-pull-requests/getting-started/about-collaborative-development-models),
[conventional commits](https://www.conventionalcommits.org/en/v1.0.0/) and
[semantic versioning](https://semver.org), and the project's
[conventions](https://github.com/koszullab/.github/blob/main/CONVENTIONS.md).

## Development set-up

The environment is managed by [uv](https://docs.astral.sh/uv/); `uv.lock`
pins every dependency. Install uv, then, from a clone of your fork:

```bash
git clone https://github.com/koszullab/metaTOR.git
cd metaTOR
uv sync                       # Python 3.13 (.python-version), the dev tools, metator in editable mode
uv run pre-commit install     # the hooks: ruff, and the checks of the files, on every commit
```

`uv run metator --version` runs the version in the repository.

## Tests, lint and format

```bash
uv run pytest                                   # the tests, with coverage
uv run ruff check . && uv run ruff format .     # lint and format (line length 130)
uv run ty check src                             # types
```

- New functions come with tests in `tests/`. The command line is tested
  in-process, with click's `CliRunner`; a subprocess is for third-party
  programs only.
- Coverage stays at 80 %, overall and on the lines a pull request changes
  (Codecov checks both). Before pushing:

    ```bash
    uv run pytest
    uv run diff-cover coverage.xml --compare-branch=origin/master --fail-under=80
    ```

- [CI](https://github.com/koszullab/metaTOR/blob/master/.github/workflows/ci.yml)
  runs on every pull request and push to `master`, and weekly:
    - `lint`: the lock file, ruff, ty, and the workflows (actionlint, zizmor);
    - `test`: the tests on each supported Python on Linux, and on the newest
      on macOS, the next Python allowed to fail; the report of a run through
      MultiQC;
    - `bounds`: the tests at the oldest versions the dependencies allow
      (Python 3.11) and at the newest (Python 3.14), ignoring `uv.lock`;
    - `install`: the wheel installed with pip on Linux and macOS, x86-64
      and arm64, then the quickstart's pipeline with nothing on `PATH`;
    - `wheels`: a wheel for every dependency, on every platform and Python;
    - and, weekly, the tests against metacooler's default branch, allowed to
      fail.
- Docstrings follow the [numpydoc standard](https://numpydoc.readthedocs.io/en/latest/format.html):
  they make the [Python API reference](api/network.md).

## Documentation

The site is built from `docs/` by [Zensical](https://zensical.org) and served
at <https://koszullab.github.io/metaTOR/>.

```bash
uv run --only-group docs zensical serve     # live preview at http://localhost:8000
uv run --only-group docs zensical build     # the site, in site/
```

The docs group (zensical and mkdocstrings) needs neither metaTOR nor its
dependencies: the Python API pages are read from the sources.

- **Pages**: the Markdown files of `docs/`, listed in order by `nav` in
  `zensical.toml`. A new page goes in both.
- **Python API reference**: the pages of `docs/api/` hold
  `::: metator.<module>` directives, which
  [mkdocstrings](https://mkdocstrings.github.io) expands from the docstrings.
- **CLI reference**: `docs/cli.md`, written by hand. `tests/test_docs.py`
  fails when it misses a command or option of the CLI, or documents one the
  CLI lacks.
- **Diagrams**: [Mermaid](https://mermaid.js.org) code blocks. **Images**:
  `docs/images/`.
- **Look**: [chromokit](https://github.com/js2264/chromokit), the UI kit of
  metacooler's documentation. Do not edit its files (`overrides/`,
  `docs/stylesheets/chromokit.css`, `docs/javascripts/chromokit.js`, listed
  in `chromokit.json`); put metaTOR's own styles in
  `docs/stylesheets/site.css`. To update the kit, and check that no kit file
  was edited:

    ```bash
    npx github:js2264/chromokit sync
    npx github:js2264/chromokit check
    ```

Every push to `master` builds and deploys the site
([docs.yml](https://github.com/koszullab/metaTOR/blob/master/.github/workflows/docs.yml));
pull requests build it without deploying. The build is strict: any warning,
such as a broken link, fails it.

## Changelog and commits

- Every user-visible change gets an entry under `## Unreleased` in
  `docs/changelog.md`, in its section (*Breaking changes*, *Added*,
  *Changed*, *Deprecated*, *Removed*, *Fixed*, *Performance*, *Security*),
  ending with a link to its pull request. A pull request that changes
  `src/` without the changelog fails `changelog.yml`, unless it is labelled
  `no-changelog`.
- Every commit is a [Conventional Commit](https://www.conventionalcommits.org/en/v1.0.0/):
  `type(scope): summary`, and a body that says why.
- A pull request is reviewed as a whole, tested at its head, and
  squash-merged.

## Releasing

Releases use [bump-my-version](https://github.com/callowayproject/bump-my-version),
configured in `pyproject.toml`. From an up-to-date `master` with green CI,
the release's only test: it does not run CI on the tag again, as macOS
runners are sometimes too scarce for it to finish.

```bash
uv run bump-my-version bump patch   # or minor / major
git push --follow-tags
```

The bump sets `__version__` in `src/metator/version.py` (the single source of
the version), `release` in `zensical.toml` (the version the site shows) and
the version and date of `CITATION.cff`, turns `## Unreleased` in
`docs/changelog.md` into a dated section, commits as
`chore(release): vX.Y.Z` and tags `vX.Y.Z`. Preview it with
`uv run bump-my-version bump patch --dry-run -vv`.

Pushing the tag starts
[release.yml](https://github.com/koszullab/metaTOR/blob/master/.github/workflows/release.yml),
which:

- builds the sdist and wheel, checks that the tag is `v` and the wheel's
  version, that `docs/changelog.md` has a section for it, and that
  `metator` runs from the wheel in a clean environment;
- publishes them to PyPI through
  [trusted publishing](https://docs.pypi.org/trusted-publishers/);
- creates the GitHub release from the version's section of
  `docs/changelog.md`;
- builds the Docker image from the wheel, checks it, and pushes it to
  [ghcr.io/koszullab/metator](https://ghcr.io/koszullab/metator), for
  linux/amd64 and linux/arm64, tagged `X.Y.Z`, `vX.Y.Z` and `latest`.

Run by hand on an existing tag, it builds and checks everything again, and
publishes nothing.

A release can have candidates first, to try what it changes from PyPI or as
an image before everyone gets it:

```bash
uv run bump-my-version bump --new-version X.Y.Zrc1   # the first candidate for X.Y.Z
git push --follow-tags
```

`uv run bump-my-version bump pre_n` makes the next candidate (X.Y.Zrc2), and
`uv run bump-my-version bump pre_l` the release (X.Y.Z), each pushed the same
way. A candidate sets the version everywhere a release does, but leaves
`## Unreleased` to the release, which is the section `release.yml` checks for
it. PyPI has it, and pip and uv install it only when asked
(`pip install --pre metator`, or `metator==X.Y.Zrc1`); its image is tagged
`X.Y.ZrcN` and `vX.Y.ZrcN`, never `latest`. It makes no GitHub release:
Zenodo archives every published one, pre-releases too, for good.

The release commit on `master` deploys the site with the new version.
Bioconda picks up the PyPI release itself, but its recipe lists the run
dependencies by hand: update them in
[bioconda-recipes](https://github.com/bioconda/bioconda-recipes/tree/master/recipes/metator)
when they change.

This guide is based on the
[guidelines of the sparse project](https://github.com/pydata/sparse/blob/master/docs/contributing.rst).
