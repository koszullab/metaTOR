# Installation

metaTOR needs Python 3.11 to 3.14, and nothing outside PyPI.

## With conda (recommended)

```bash
conda create -n metator bioconda::metator
conda activate metator
```

!!! tip "Check it worked"

    ```bash
    metator --version
    ```

## With pip

```bash
pip install metator
```

pip installs metaTOR's Python dependencies, among them
[metacooler](https://github.com/js2264/metacooler),
[cooler](https://github.com/open2c/cooler),
[miComplete](https://pypi.org/project/micomplete/),
[pyrodigal](https://pypi.org/project/pyrodigal/),
[pyhmmer](https://pypi.org/project/pyhmmer/) and
[instaGRAAL](https://github.com/koszullab/instaGRAAL), whose refine
scaffolds the MAGs ([`metator scaffolds`](cli.md#scaffolds), and the step
`scaffolds` of `metator pipeline`). Install it in its own environment, so
that it does not change the versions other tools rely on.

To make the contact map from the reads, install
[hicstuff](https://koszullab.github.io/hicstuff/) (4.0.0 or later) beside it:

```bash
pip install metator hicstuff
```

That is all the reads need: with `-a bwa`, hicstuff aligns them in-process
with [pybwa](https://pypi.org/project/pybwa/), one of its dependencies (the
`bwa` program instead, if it is on `PATH`), so everything comes from PyPI.
Use its cutsite mode too, which cuts the reads at their ligation junctions:

```bash
hicstuff pipeline -g assembly.fa -e DpnII -m cutsite -a bwa -M metacool -o hicstuff -P sample R1.fq.gz R2.fq.gz
```

bowtie2, hicstuff's default aligner, is not on PyPI: it needs its programs
on `PATH`. metaTOR can also make the map from pairs or BAM files: see
[Quickstart](quickstart.md).

## With Docker

Images are published to the GitHub Container Registry for each release,
for linux/amd64 and linux/arm64:

```bash
docker pull ghcr.io/koszullab/metator:latest
docker pull ghcr.io/koszullab/metator:<version>     # or v<version>, as before 2.0
```

## Development version

The development version is managed with [uv](https://docs.astral.sh/uv/):

```bash
git clone https://github.com/koszullab/metator.git
cd metator
uv sync
uv run metator --help
```

`uv run --only-group docs zensical serve` builds and serves this
documentation; see [Contributing](contributing.md).

## Licence

metaTOR is distributed under the GNU General Public License, version 3 or
later (GPL-3.0-or-later).
