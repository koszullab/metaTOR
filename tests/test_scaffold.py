# Tests of the step scaffolds (metator.scaffold, metator scaffolds): the contacts
# of the MAGs that refine reads, from the map or from the pairs of the run, in
# bins of 5 kb or in the restriction fragments of the enzymes of the library;
# their scaffolds, as refine writes them, named after the MAGs; the MAGs it
# skips or that refine stops on, and why; and what it refuses. Most of them run
# a stand-in for instaGRAAL's refine (fake_refine), which needs no instaGRAAL;
# where it is installed (the dev group installs it), test_refine_joins_neighbours
# runs instaGRAAL's own, and the restriction fragments and their contacts are
# held to those of instagraal-pre.

import contextlib
import hashlib
import io
import itertools
import logging
import os
import re
from pathlib import Path
from types import SimpleNamespace

import cooler
import h5py
import metacooler
import numpy as np
import pandas as pd
import pytest

import metator.metacool as mtmc
import metator.outputs as mto
import metator.report as mtr
import metator.scaffold as mtsc
from metator.version import __version__
from tests import alignments, synthetic
from tests.ansi import squeezed
from tests.conftest import SYNTHETIC_SEED
from tests.logs import logs

# A community whose contigs refine can join: two genomes (one circular above
# 500 kb, which refine closes when its contacts show it), cut into contigs of
# 4 to 70 kb, and a third of a single contig under MIN_CONTIG_LENGTH, which the
# step skips.
GENOMES = (
    synthetic.GenomeSpec("genome_1", gc=0.35, abundance=1.0, length=520_000),
    synthetic.GenomeSpec("genome_2", gc=0.55, abundance=1.5, length=240_000),
    synthetic.GenomeSpec("genome_3", gc=0.65, abundance=1.0, length=10_000),
)

SKIPPED_SHORT = f"no contig of {mtsc.MIN_CONTIG_LENGTH:,} bp or more, which refine joins"


def _tiles(lengths, size):
    """Bins of size along each contig (lengths: by name), the last one of a
    contig shorter, as hicstuff pipeline --binning bins them."""
    rows = [(name, start, min(start + size, length)) for name, length in lengths.items() for start in range(0, length, size)]
    return pd.DataFrame(rows, columns=["chrom", "start", "end"])


def _map(path, metagenome, pairs, binsize=None, genomes=True, metadata=None):
    """The map of the clusters of a run on the community, its genomes those of
    the community (genomes; else every contig in __unbinned__): one bin per
    contig (binsize None), as metator pipeline makes it from pairs or BAM
    files, or bins of binsize along the contigs, as hicstuff pipeline -M
    metacool --binning makes it; metadata: that of the map, as the program
    that made it stored it (hicstuff stores the enzymes of the library)."""
    lengths = {contig.name: contig.length for contig in sorted(metagenome.contigs, key=lambda contig: -contig.length)}
    bins = (
        pd.DataFrame({"chrom": list(lengths), "start": 0, "end": list(lengths.values())})
        if binsize is None
        else _tiles(lengths, binsize)
    )
    metacooler.from_pairs(
        str(path),
        bins=bins,
        pairs=[str(pairs)],
        contig_genome_map=metagenome.genome_of() if genomes else None,
        metadata=metadata,
        qc=False,
        ps=False,
        keep_partial=False,
    )
    return path


@pytest.fixture(scope="session")
def community(tmp_path_factory):
    """The community (GENOMES), its assembly and its pairs, and the map of its
    clusters, each contig in its genome: of one bin per contig (contig_map),
    and of 1 kb bins (fine_map). The tests read them, and write none."""
    metagenome = synthetic.make_metagenome(
        seed=SYNTHETIC_SEED,
        genomes=GENOMES,
        mges=(),
        n_pairs=250_000,
        contig_median=30_000,
        contig_sigma=0.5,
        contig_bounds=(4_000, 70_000),
        p_noise=0.01,
        intra_uniform=0.05,
    )
    directory = tmp_path_factory.mktemp("scaffold_community")
    pairs = metagenome.write_pairs(directory / "community.pairs")
    return SimpleNamespace(
        metagenome=metagenome,
        assembly=metagenome.write_fasta(directory / "assembly.fa"),
        pairs=pairs,
        contig_map=_map(directory / "contigs.metacool", metagenome, pairs),
        fine_map=_map(directory / "fine.metacool", metagenome, pairs, binsize=1_000),
    )


def _layout(records, turned=False):
    """The scaffolds that fake_refine makes of the contigs of a MAG (records:
    name -> sequence, in the order of its FASTA file), each a list of parts of
    contigs, (contig, orientation, start, end): the first two contigs joined,
    as they are, and each other contig a scaffold of its own; turned, the
    second of the two reverse complemented, then two circular scaffolds cut as
    refine cuts them at their origin (see instagraal.refine.rotate): the third
    and the fourth contigs, the fourth turned, read from a third of the third,
    which ends the scaffold; and the fifth, turned, read from a third of it."""
    parts = [[(name, 1, 0, len(seq))] for name, seq in records.items()]
    if not turned or len(parts) < 5:
        return [parts[0] + parts[1], *parts[2:]] if len(parts) > 1 else parts
    (one, two, three, four, five), lengths = list(records)[:5], {name: len(seq) for name, seq in records.items()}
    cut, end = lengths[three] // 3, lengths[five] - lengths[five] // 3
    return [
        [(one, 1, 0, lengths[one]), (two, -1, 0, lengths[two])],
        [(three, 1, cut, lengths[three]), (four, -1, 0, lengths[four]), (three, 1, 0, cut)],
        [(five, -1, 0, end), (five, -1, end, lengths[five])],
        *parts[5:],
    ]


def _scaffold_sequence(records, parts, junction):
    """The sequence of a scaffold of parts of contigs (see _layout), as refine
    writes it: the parts, reverse complemented where they are turned, a
    junction between two parts of different contigs."""
    pieces, previous = [], None
    for name, orientation, start, end in parts:
        if previous is not None and name != previous:
            pieces.append(junction)
        seq = records[name][start:end]
        pieces.append(seq if orientation == 1 else synthetic.reverse_complement(seq))
        previous = name
    return "".join(pieces)


def fake_refine(calls, errors=None, circular=(), turned=False):
    """A stand-in for metator.scaffold.run_refine, instaGRAAL's refine: records
    what it is given (calls), its contact map read; stops on the MAGs of errors
    (MAG -> the exception it raises); else writes the files of refine, as
    refine names them: the first two contigs of the MAG joined in a scaffold,
    as they are in its FASTA file, by the junction, and each other contig a
    scaffold of its own; the first scaffold circular for the MAGs of circular.
    turned: the scaffolds of turned contigs and of circular ones cut in a
    contig (see _layout), the second and third circular."""
    errors = errors or {}

    def run_refine(cool, fasta, outdir, junction=mtsc.JUNCTION):
        mag = Path(fasta).name.removesuffix(".fa")
        clr = cooler.Cooler(cool)
        calls.append(
            {
                "mag": mag,
                "cool": cool,
                "fasta": fasta,
                "outdir": outdir,
                "junction": junction,
                "chroms": list(clr.chromnames),
                "bins": clr.bins()[:][["chrom", "start", "end"]].astype({"chrom": str, "start": "int64", "end": "int64"}),
                "contacts": int(clr.pixels()[:]["count"].sum()),
                "records": synthetic.read_fasta(fasta),
            }
        )
        if mag in errors:
            raise errors[mag]
        records = synthetic.read_fasta(fasta)
        layout = _layout(records, turned)
        names = [f"{mtsc.REFINED_PREFIX}{number}" for number in range(1, len(layout) + 1)]
        os.makedirs(outdir)
        with open(os.path.join(outdir, "refined_genome.fa"), "w") as handle:
            for name, parts in zip(names, layout, strict=True):
                handle.write(f">{name}\n{_scaffold_sequence(records, parts, junction)}\n")
        with open(os.path.join(outdir, "refined_info_frags.txt"), "w") as handle:
            for name, parts in zip(names, layout, strict=True):
                handle.write(f">{name}\ninit_contig\tid_frag\torientation\tstart\tend\n")
                handle.writelines(
                    f"{contig}\t{i}\t{orientation}\t{start}\t{end}\n" for i, (contig, orientation, start, end) in enumerate(parts)
                )
        first = list(records)
        with open(os.path.join(outdir, "junctions.tsv"), "w") as handle:
            handle.write("layout\tscaffold\tend_a\tend_b\tscore\tobs_exp\tcontacts\tstatus\n")
            if len(records) > 1:
                handle.write(f"refined\t{names[0]}\t{first[0]}:R\t{first[1]}:L\t100.00\t1.000\t10\tjoined\n")
        with open(os.path.join(outdir, "refine_report.txt"), "w") as handle:
            handle.write(f"instagraal-refine (a stand-in)\nRefined: {len(records) > 1:d} joins, {len(names)} scaffolds\n")
            handle.writelines(f"  {name}\n" for name in names)
        closed = names[1:3] if turned and len(records) >= 5 else names[:1] if mag in circular else []
        return {"scaffolds": len(names), "circular": closed}

    return run_refine


@pytest.fixture
def refine(monkeypatch):
    """instaGRAAL's refine, taken as installed (of no version, as a stand-in has
    none), replaced by fake_refine: what it was given, a call per MAG."""
    calls = []
    monkeypatch.setattr("metator.scaffold.has_refine", lambda: True)
    monkeypatch.setattr("metator.scaffold.instagraal_version", lambda: None)
    monkeypatch.setattr("metator.scaffold.run_refine", fake_refine(calls))
    return calls


@pytest.fixture
def turning_refine(monkeypatch):
    """As refine, refine's stand-in turning contigs and cutting circular
    scaffolds in them (fake_refine, turned)."""
    calls = []
    monkeypatch.setattr("metator.scaffold.has_refine", lambda: True)
    monkeypatch.setattr("metator.scaffold.instagraal_version", lambda: None)
    monkeypatch.setattr("metator.scaffold.run_refine", fake_refine(calls, turned=True))
    return calls


def _contacts_within(metagenome, mag, pairs=None):
    """The pairs of the community with both mates on contigs of a genome (mag)."""
    pairs = metagenome.pairs if pairs is None else pairs
    genome_of = metagenome.genome_of()
    return int((pairs["chr1"].map(genome_of).eq(mag) & pairs["chr2"].map(genome_of).eq(mag)).sum())


def _map_order(metacool, mag):
    """The contigs of a genome of a map, in the order of the map."""
    mc = metacooler.MetaCooler(str(metacool))
    genome_id = mc.genomes.index[mc.genomes["name"].astype(str) == mag][0]
    return mc.contigs["name"].astype(str)[mc.contigs["genome_id"] == genome_id].tolist()


# ---------------------------------------------------------------------------
# The functions of the step
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("lengths", "expected"),
    [([], 0), ([10], 10), ([5, 3, 2], 5), ([4, 3, 3], 3), ([1, 1, 1, 1], 1), ([5, 5], 5), ([2, 9, 1, 8], 8)],
)
def test_n50(lengths, expected):
    """The N50: the length from which the longest make half of their sum."""
    assert mtsc.n50(lengths) == expected


def test_row_of_a_mag_without_contigs():
    """A MAG of the genomes table that no contig of the map is in, which
    mags_and_contigs gives no length, is skipped as one of no contig: no
    length, no N50, nothing for refine."""
    row = mtsc._row("genome_0", np.array([], dtype=np.int64))
    assert (row["status"], row["reason"]) == (mtsc.SKIPPED, "no contig")
    assert (row["contigs"], row["length"], row["contig_N50"]) == (0, 0, 0)


def test_tiled_bins():
    """Bins of BINSIZE along each contig, in the order given, the last one of a
    contig shorter."""
    bins = mtsc.tiled_bins(pd.Series({"a": 12_000, "b": 5_000, "c": 1}))
    assert bins.values.tolist() == [
        ["a", 0, 5_000],
        ["a", 5_000, 10_000],
        ["a", 10_000, 12_000],
        ["b", 0, 5_000],
        ["c", 0, 1],
    ]


def test_restriction_enzymes():
    """The enzymes of a library, as Biopython names them, separated by commas; a
    name that Biopython does not know (as it writes them: no space, no lower
    case) is refused, and named."""
    assert sorted(str(enzyme) for enzyme in mtsc.restriction_enzymes("DpnII,HinfI")) == ["DpnII", "HinfI"]
    for enzyme, unknown in [
        ("DpnIII", "'DpnIII'"),
        ("dpnii", "'dpnii'"),
        ("DpnII, HinfI", "' HinfI'"),
        ("DpnII,", "''"),
        ("Foo,DpnII,Bar", "'Foo', 'Bar'"),
    ]:
        with pytest.raises(mtsc.ScaffoldError) as refusal:
            mtsc.restriction_enzymes(enzyme)
        assert str(refusal.value) == (
            f"Biopython knows no restriction enzyme named {unknown}: give the enzymes of the library as Biopython "
            "names them, separated by commas, such as DpnII or DpnII,HinfI."
        )
        # The names that it refuses, in their order (what the enzymes of the
        # metadata of a map are checked with: see metator.metacool.map_enzymes).
        assert ", ".join(map(repr, mtsc.unknown_enzymes(enzyme.split(",")))) == unknown
    assert mtsc.unknown_enzymes(["DpnII", "HinfI"]) == []


def test_restriction_fragments(tmp_path):
    """The restriction fragments of each contig of a FASTA file, in its order,
    as instagraal-pre cuts them: where any of the enzymes cuts, whatever the
    case of the bases (DpnII before GATC, HinfI after the G of GANTC); a contig
    without a site, or with one at an end only, where Biopython reads no cut, is
    one fragment; a file of no contig has none."""
    fasta = tmp_path / "a.fa"
    fasta.write_text(">a\nAAAAGATCAAAAAAGAATCaaaagatcTT\n>b desc\nACGTACGTAC\n>c\nGATCAAAAAA\n")
    assert mtsc.restriction_fragments(fasta, mtsc.restriction_enzymes("DpnII,HinfI")).values.tolist() == [
        ["a", 0, 4],
        ["a", 4, 15],
        ["a", 15, 23],
        ["a", 23, 29],
        ["b", 0, 10],
        ["c", 0, 10],
    ]
    assert mtsc.restriction_fragments(fasta, mtsc.restriction_enzymes("HinfI")).values.tolist() == [
        ["a", 0, 15],
        ["a", 15, 29],
        ["b", 0, 10],
        ["c", 0, 10],
    ]
    (tmp_path / "empty.fa").write_text("")
    empty = mtsc.restriction_fragments(tmp_path / "empty.fa", mtsc.restriction_enzymes("DpnII"))
    assert empty.empty and list(empty.columns) == ["chrom", "start", "end"]
    assert [str(empty[column].dtype) for column in ("start", "end")] == ["int64", "int64"]


def test_restriction_fragments_as_instagraal_pre_cuts_them(community):
    """The fragments are those of instaGRAAL's own digestion (instagraal-pre),
    where instaGRAAL is installed: of every contig of the community, for one
    enzyme, for two, and for two of other sites."""
    pre = pytest.importorskip("instagraal.pre")
    # instagraal-pre's own functions, private to it: the reference.
    records = pre._parse_fasta(community.assembly)
    for enzyme in ("DpnII", "DpnII,HinfI", "HpaII,MluCI"):
        fragments = mtsc.restriction_fragments(community.assembly, mtsc.restriction_enzymes(enzyme))
        expected = pre._multi_enzyme_digest(records, enzyme.split(","))
        assert fragments.values.tolist() == expected[["chrom", "start", "end"]].values.tolist(), enzyme


def test_pair_bins():
    """The bins of the pairs of a run: along the contigs of the MAGs to
    scaffold, their restriction fragments (in any order), or bins of BINSIZE
    without them; a bin for each other contig; in the order of the contigs of
    the map."""
    contigs = pd.DataFrame({"genome": ["g1", "g2", "g1"], "length": [12_000, 7_000, 3_000]}, index=["a", "x", "b"])
    chosen = contigs["genome"].eq("g1")
    assert mtsc.pair_bins(contigs, chosen).values.tolist() == [
        ["a", 0, 5_000],
        ["a", 5_000, 10_000],
        ["a", 10_000, 12_000],
        ["x", 0, 7_000],
        ["b", 0, 3_000],
    ]
    fragments = pd.DataFrame({"chrom": ["b", "b", "a", "a"], "start": [0, 1_000, 0, 400], "end": [1_000, 3_000, 400, 12_000]})
    assert mtsc.pair_bins(contigs, chosen, fragments).values.tolist() == [
        ["a", 0, 400],
        ["a", 400, 12_000],
        ["x", 0, 7_000],
        ["b", 0, 1_000],
        ["b", 1_000, 3_000],
    ]


def test_fasta_lengths(tmp_path):
    """The length of each record of a FASTA file, its lines summed."""
    fasta = tmp_path / "a.fa"
    fasta.write_text(">a\nACGT\nAC\n>b\n>c desc\nNNNNNN\n")
    assert mtsc.fasta_lengths(fasta) == [6, 0, 6]


@pytest.mark.parametrize(("binsize", "resolved"), [(None, False), (1_000, True), (5_000, True), (10_000, False)])
def test_resolves_contigs(binsize, resolved, community, tmp_path):
    """A map resolves its contigs for refine when it has more bins than contigs,
    at most BINSIZE wide on median: a map of 1 kb or 5 kb bins does; one of a
    bin per contig, as metator pipeline makes it from pairs, does not, nor one
    of bins of 10 kb."""
    path = _map(tmp_path / "m.metacool", community.metagenome, community.pairs, binsize=binsize)
    assert mtsc.resolves_contigs(mtmc.open_map(str(path))) is resolved


def test_has_refine(monkeypatch):
    """Whether instagraal.refine can be imported: not without the package
    instagraal (find_spec imports the parent of a submodule, and raises), nor
    without its module refine (instaGRAAL 0.2.0)."""

    def no_package(name):
        raise ModuleNotFoundError(f"No module named {name.split('.')[0]!r}")

    monkeypatch.setattr("importlib.util.find_spec", no_package)
    assert mtsc.has_refine() is False
    monkeypatch.setattr("importlib.util.find_spec", lambda name: None)
    assert mtsc.has_refine() is False
    monkeypatch.setattr("importlib.util.find_spec", lambda name: object())
    assert mtsc.has_refine() is True


def test_instagraal_version(monkeypatch):
    """The version of the package instagraal that is installed, or None."""
    import importlib.metadata

    def version(name):
        raise importlib.metadata.PackageNotFoundError(name)

    monkeypatch.setattr("importlib.metadata.version", version)
    assert mtsc.instagraal_version() is None
    monkeypatch.setattr("importlib.metadata.version", lambda name: "0.2.0")
    assert mtsc.instagraal_version() == "0.2.0"


@pytest.mark.parametrize(
    ("version", "installed"), [(None, "instaGRAAL is not installed"), ("0.2.0", "instaGRAAL 0.2.0 is, without refine")]
)
def test_check_refine(version, installed, monkeypatch):
    """Without instaGRAAL's refine, the step is refused, and the refusal says how
    to install it: whether instaGRAAL is not installed, or is, without refine."""
    monkeypatch.setattr("metator.scaffold.has_refine", lambda: False)
    monkeypatch.setattr("metator.scaffold.instagraal_version", lambda: version)
    with pytest.raises(mtsc.ScaffoldError) as refusal:
        mtsc.check_refine()
    assert str(refusal.value) == f"The step scaffolds needs instaGRAAL's refine, and {installed}: {mtsc.INSTALL}."
    assert 'pip install "instagraal>=0.3.0"' in str(refusal.value)
    monkeypatch.setattr("metator.scaffold.has_refine", lambda: True)
    mtsc.check_refine()


# ---------------------------------------------------------------------------
# metator.scaffold.scaffold
# ---------------------------------------------------------------------------


def test_scaffold_from_the_map(community, refine, tmp_path, logged):
    """From a map whose bins are within its contigs (1 kb), with no pairs: refine
    reads, for each MAG, its contigs, as the assembly has them, in the order of
    the map, and its contact map, extracted from the map: its contigs, at the
    bins of the map, with the contacts of the pairs with both mates on them.
    Its scaffolds are written in the output directory, named after the MAG, in
    the four files of refine; the MAG of no contig of 15 kb is skipped; the
    table of the MAGs says so, and what refine made of the others; the parts
    of the contigs of the scaffolds, the circular ones and how they were
    made are returned for the map of the clusters, which is only read."""
    out, tmp = tmp_path / "out" / "scaffolds", tmp_path / "tmp"
    before = community.fine_map.stat().st_mtime_ns
    scaffolded = mtsc.scaffold(str(community.fine_map), str(community.assembly), str(out), str(tmp))
    table = scaffolded.table
    contigs = {contig.name: contig for contig in community.metagenome.contigs}
    assert [call["mag"] for call in refine] == ["genome_1", "genome_2"]
    for call in refine:
        order = _map_order(community.fine_map, call["mag"])
        assert call["chroms"] == order and list(call["records"]) == order
        assert all(call["records"][name] == contigs[name].seq for name in order)
        assert call["bins"].equals(_tiles({name: contigs[name].length for name in order}, 1_000))
        assert call["contacts"] == _contacts_within(community.metagenome, call["mag"])
        assert call["junction"] == mtsc.JUNCTION and call["outdir"] == str(tmp / "refined" / call["mag"])
        # refine's files, in the temporary directory, are the step's now.
        assert not os.path.exists(call["outdir"])
    # The files of each MAG scaffolded, the table and the map of the scaffolds,
    # named after the map, nothing else.
    written = sorted(path.name for path in out.iterdir())
    assert written == sorted(
        [
            mtsc.SUMMARY_FILE,
            f"fine{mtsc.MAP_SUFFIX}",
            *(f"{mag}{suffix}" for mag in ("genome_1", "genome_2") for suffix in mtsc.REFINE_FILES.values()),
        ]
    )
    for mag in ("genome_1", "genome_2"):
        order = _map_order(community.fine_map, mag)
        records = synthetic.read_fasta(out / f"{mag}.fa")
        assert list(records) == [f"{mag}_scaffold_{number}" for number in range(1, len(order))]
        assert records[f"{mag}_scaffold_1"] == contigs[order[0]].seq + mtsc.JUNCTION + contigs[order[1]].seq
        for suffix in mtsc.REFINE_FILES.values():
            text = (out / f"{mag}{suffix}").read_text()
            assert mtsc.REFINED_PREFIX not in text and f"{mag}_scaffold_1" in text
    # The table, as written and as returned.
    written = pd.read_csv(out / mtsc.SUMMARY_FILE, sep="\t", dtype=str, keep_default_na=False)
    assert list(written.columns) == list(table.columns) == mtsc.SUMMARY_COLUMNS
    assert written.values.tolist() == [
        ["" if pd.isna(value) else str(value) for value in row] for row in table.itertuples(index=False)
    ]
    assert table["MAG"].tolist() == ["genome_1", "genome_2", "genome_3"]
    assert table["status"].tolist() == [mtsc.SCAFFOLDED, mtsc.SCAFFOLDED, mtsc.SKIPPED]
    assert table["reason"].tolist() == ["", "", SKIPPED_SHORT]
    for row in table.itertuples():
        lengths = [contig.length for contig in community.metagenome.molecule(row.MAG).contigs]
        assert (row.contigs, row.length, row.contig_N50) == (len(lengths), sum(lengths), mtsc.n50(lengths))
        if row.status == mtsc.SCAFFOLDED:
            scaffolds = mtsc.fasta_lengths(out / f"{row.MAG}.fa")
            assert (row.scaffolds, row.scaffold_N50, row.largest_scaffold, row.circular) == (
                len(scaffolds),
                mtsc.n50(scaffolds),
                max(scaffolds),
                0,
            )
        else:
            assert pd.isna(row.scaffolds) and pd.isna(row.scaffold_N50) and pd.isna(row.circular)
    # The parts of the contigs of the scaffolds: refine's stand-in joins the
    # first two contigs of a MAG, whole, as they are, and leaves each other one
    # a scaffold of its own; the contigs of genome_3, skipped, are in none.
    expected = []
    for mag in ("genome_1", "genome_2"):
        order = _map_order(community.fine_map, mag)
        scaffolds = [f"{mag}_scaffold_1", *(f"{mag}_scaffold_{number}" for number in range(1, len(order)))]
        expected += [[scaffold, name, 1, 0, contigs[name].length] for name, scaffold in zip(order, scaffolds, strict=True)]
    assert list(scaffolded.layout.columns) == list(mtsc.LAYOUT_COLUMNS)
    assert scaffolded.layout.values.tolist() == expected
    assert scaffolded.circular == []
    assert scaffolded.settings == {
        "instagraal": None,
        "contacts": "map",
        "enzyme": None,
        "junction": mtsc.JUNCTION,
        "binsize": mtsc.BINSIZE,
    }
    assert community.fine_map.stat().st_mtime_ns == before
    messages = logged()
    assert ("INFO", "Scaffolding the 2 MAG(s) with instaGRAAL's refine, as its CPU mode runs it.") in messages
    assert ("INFO", f"The contacts of the 2 MAG(s) to scaffold, from the bins of {community.fine_map}.") in messages
    assert ("INFO", f"1 MAG(s) skipped, {SKIPPED_SHORT}: genome_3.") in messages
    assert ("INFO", f"The scaffolds of 2 of the 3 MAG(s) of {community.fine_map}, and their table: {out}") in messages
    assert messages[-1] == (
        "INFO",
        "The map of the scaffolds, 25 sequence(s) (24 scaffold(s)), 250,000 contact(s), and the bases of its sequences: "
        f"{out / f'fine{mtsc.MAP_SUFFIX}'}",
    )
    assert not [level for level, _ in messages if level != "INFO"]


def test_scaffold_from_pairs(community, refine, tmp_path, logged):
    """From a map of one bin per contig, with the pairs files of the run (two
    libraries here): refine reads, for each MAG, the contacts of the pairs of
    both libraries with both mates on its contigs, in bins of BINSIZE along
    them, without the enzymes of the library, and the log says so; the map of
    the run is left as it was."""
    lines = community.pairs.read_text().splitlines(keepends=True)
    head, body = [line for line in lines if line.startswith("#")], [line for line in lines if not line.startswith("#")]
    pairs = [tmp_path / "L1.pairs", tmp_path / "L2.pairs"]
    pairs[0].write_text("".join(head + body[: len(body) // 3]))
    pairs[1].write_text("".join(head + body[len(body) // 3 :]))
    before = community.contig_map.stat().st_mtime_ns
    table = mtsc.scaffold(
        str(community.contig_map),
        str(community.assembly),
        str(tmp_path / "out"),
        str(tmp_path / "tmp"),
        pairs=[str(path) for path in pairs],
    ).table
    contigs = {contig.name: contig for contig in community.metagenome.contigs}
    assert [call["mag"] for call in refine] == ["genome_1", "genome_2"]
    for call in refine:
        order = _map_order(community.contig_map, call["mag"])
        assert call["chroms"] == order
        assert call["bins"].equals(mtsc.tiled_bins(pd.Series({name: contigs[name].length for name in order})))
        assert call["contacts"] == _contacts_within(community.metagenome, call["mag"])
    assert table["status"].tolist() == [mtsc.SCAFFOLDED, mtsc.SCAFFOLDED, mtsc.SKIPPED]
    assert community.contig_map.stat().st_mtime_ns == before
    assert (
        "INFO",
        "The contacts of the 2 MAG(s) to scaffold, from 2 pairs file(s), in bins of 5,000 bp along their contigs "
        "(instaGRAAL counts them in their restriction fragments, with the enzymes of the library: see --enzyme).",
    ) in logged()


def _fragments(records, enzyme, tmp_path):
    """The restriction fragments of records (name -> sequence) for the enzymes
    of enzyme (see restriction_fragments), from a FASTA file of them."""
    fasta = tmp_path / "records.fa"
    fasta.write_text("".join(f">{name}\n{seq}\n" for name, seq in records.items()))
    return mtsc.restriction_fragments(fasta, mtsc.restriction_enzymes(enzyme))


def test_scaffold_from_pairs_in_restriction_fragments(community, refine, tmp_path, logged):
    """With the enzymes of the library, refine reads, for each MAG, the contacts
    of the pairs with both mates on its contigs, counted in their restriction
    fragments (see restriction_fragments), each mate in the fragment it falls
    in, as instagraal-pre counts them; the log says so."""
    mtsc.scaffold(
        str(community.contig_map),
        str(community.assembly),
        str(tmp_path / "out"),
        str(tmp_path / "tmp"),
        pairs=[str(community.pairs)],
        enzyme="DpnII,HinfI",
    )
    assert [call["mag"] for call in refine] == ["genome_1", "genome_2"]
    fragments = 0
    for call in refine:
        expected = _fragments(call["records"], "DpnII,HinfI", tmp_path)
        assert call["chroms"] == list(call["records"]) == _map_order(community.contig_map, call["mag"])
        assert call["bins"].values.tolist() == expected.values.tolist()
        assert call["contacts"] == _contacts_within(community.metagenome, call["mag"])
        fragments += len(expected)
    assert (
        "INFO",
        f"The contacts of the 2 MAG(s) to scaffold, from 1 pairs file(s), in the {fragments:,} restriction fragments "
        "of their contigs, as instaGRAAL counts them.",
    ) in logged()


def test_scaffold_counts_the_pairs_as_instagraal_pre_counts_them(community, refine, tmp_path):
    """With the enzymes of the library, the contact map of each MAG that refine
    reads is the one that instagraal-pre makes from the pairs of the MAG, where
    instaGRAAL is installed: the same fragments, the same counts, which refine
    scaffolds the MAG from as instagraal-endtoend --mode cpu does."""
    pre = pytest.importorskip("instagraal.pre")
    mtsc.scaffold(
        str(community.contig_map),
        str(community.assembly),
        str(tmp_path / "out"),
        str(tmp_path / "tmp"),
        pairs=[str(community.pairs)],
        enzyme="DpnII,HinfI",
    )
    lines = community.pairs.read_text().splitlines(keepends=True)
    assert [call["mag"] for call in refine] == ["genome_1", "genome_2"]
    for call in refine:
        mag, contigs = call["mag"], set(call["chroms"])
        # The pairs of the MAG, as instagraal-endtoend is given them.
        pairs = tmp_path / f"{mag}.pairs"
        pairs.write_text(
            "".join(line for line in lines if line.startswith("#") or {line.split("\t")[1], line.split("\t")[3]} <= contigs)
        )
        with contextlib.redirect_stdout(io.StringIO()):
            pre.run_pre(Path(call["fasta"]), pairs, ["DpnII", "HinfI"], tmp_path / "pre", cool_name=mag)
        theirs, ours = cooler.Cooler(str(tmp_path / "pre" / f"{mag}.cool")), cooler.Cooler(call["cool"])
        assert ours.chromnames == theirs.chromnames
        assert (
            ours.bins()[["chrom", "start", "end"]][:].values.tolist()
            == theirs.bins()[["chrom", "start", "end"]][:].values.tolist()
        )
        assert (
            ours.pixels()[:][["bin1_id", "bin2_id", "count"]].values.tolist()
            == theirs.pixels()[:][["bin1_id", "bin2_id", "count"]].values.tolist()
        )
        assert ours.pixels()[:]["count"].sum() == call["contacts"] == _contacts_within(community.metagenome, mag)


def test_scaffold_refuses_a_map_of_one_bin_per_contig_without_pairs(community, refine, tmp_path):
    """A map of one bin per contig, without the pairs of the run, is refused
    before anything is written: it tells nothing of where the contacts of a
    contig are."""
    out = tmp_path / "out"
    with pytest.raises(mtsc.ScaffoldError, match=re.escape(f"{community.contig_map} has one bin per contig")):
        mtsc.scaffold(str(community.contig_map), str(community.assembly), str(out), str(tmp_path / "tmp"))
    assert not refine and not out.exists() and not (tmp_path / "tmp").exists()
    # Nor can contact_maps make anything of it.
    mc = mtmc.open_map(str(community.contig_map))
    mags, contigs = mtsc.mags_and_contigs(mc)
    with pytest.raises(mtsc.ScaffoldError, match="one bin per contig"):
        mtsc.contact_maps(str(community.contig_map), mc, list(mags), contigs, [], str(tmp_path / "tmp"))


def test_scaffold_skips_the_mags_of_too_many_contigs(community, refine, tmp_path, monkeypatch, logged):
    """A MAG of more contigs than MAX_CONTIGS is skipped, as refine compares
    them two by two, in memory: refine does not see it, and the log groups the
    MAGs skipped by reason. With every MAG skipped, nothing is given to
    refine, and the table is written."""
    counts = {mag: len(community.metagenome.molecule(mag).contigs) for mag in ("genome_1", "genome_2")}
    monkeypatch.setattr("metator.scaffold.MAX_CONTIGS", counts["genome_2"])
    many = f"more than {counts['genome_2']:,} contigs, which refine compares two by two, in memory"
    table = mtsc.scaffold(str(community.fine_map), str(community.assembly), str(tmp_path / "out"), str(tmp_path / "tmp")).table
    assert [call["mag"] for call in refine] == ["genome_2"]
    assert table["status"].tolist() == [mtsc.SKIPPED, mtsc.SCAFFOLDED, mtsc.SKIPPED]
    assert table["reason"].tolist() == [many, "", SKIPPED_SHORT]
    assert ("INFO", f"1 MAG(s) skipped, {many}: genome_1.") in logged()
    monkeypatch.setattr("metator.scaffold.MAX_CONTIGS", 0)
    out = tmp_path / "none"
    scaffolded = mtsc.scaffold(str(community.fine_map), str(community.assembly), str(out), str(tmp_path / "tmp2"))
    table = scaffolded.table
    assert len(refine) == 1 and (table["status"] == mtsc.SKIPPED).all()
    assert scaffolded.layout.empty and list(scaffolded.layout.columns) == list(mtsc.LAYOUT_COLUMNS)
    assert scaffolded.circular == []
    assert sorted(path.name for path in out.iterdir()) == [mtsc.SUMMARY_FILE]
    assert not (tmp_path / "tmp2").exists()
    assert (
        "INFO",
        "3 MAG(s) skipped, more than 0 contigs, which refine compares two by two, in memory: genome_1, genome_2, genome_3.",
    ) in logged()


@pytest.mark.parametrize(
    ("error", "reason"),
    [
        (
            ValueError("Not enough contacts inside contigs to measure how contacts decay with distance."),
            "refine stopped: Not enough contacts inside contigs to measure how contacts decay with distance",
        ),
        (RuntimeError("boom"), "refine stopped: RuntimeError: boom"),
    ],
    ids=["refused", "unexpected"],
)
def test_scaffold_goes_on_after_a_mag_that_refine_stops_on(error, reason, community, tmp_path, monkeypatch, logged):
    """A MAG that refine stops on fails: the table says why (refine's message,
    and the type of an error it does not raise on purpose), the log warns of
    it, and the other MAGs are scaffolded."""
    calls = []
    monkeypatch.setattr("metator.scaffold.has_refine", lambda: True)
    monkeypatch.setattr("metator.scaffold.run_refine", fake_refine(calls, errors={"genome_1": error}, circular=("genome_2",)))
    out = tmp_path / "out"
    scaffolded = mtsc.scaffold(str(community.fine_map), str(community.assembly), str(out), str(tmp_path / "tmp"))
    table = scaffolded.table
    assert [call["mag"] for call in calls] == ["genome_1", "genome_2"]
    assert set(scaffolded.layout["contig"]) == set(_map_order(community.fine_map, "genome_2"))
    assert scaffolded.circular == ["genome_2_scaffold_1"]
    assert table["status"].tolist() == [mtsc.FAILED, mtsc.SCAFFOLDED, mtsc.SKIPPED]
    assert table["reason"].tolist() == [reason, "", SKIPPED_SHORT]
    assert table["circular"].tolist()[1] == 1
    assert not list(out.glob("genome_1*")) and (out / "genome_2.fa").exists()
    assert ("WARNING", f"1 MAG(s) failed, {reason}: genome_1.") in logged()
    assert any(message.startswith("genome_2: ") and message.endswith(", 1 circular") for _, message in logged())


def test_scaffold_of_a_map_without_mags(community, refine, tmp_path):
    """A map of no MAG, its contigs in no cluster: an empty table, refine never
    run."""
    path = _map(tmp_path / "m.metacool", community.metagenome, community.pairs, binsize=1_000, genomes=False)
    scaffolded = mtsc.scaffold(str(path), str(community.assembly), str(tmp_path / "out"), str(tmp_path / "tmp"))
    assert scaffolded.table.empty and scaffolded.layout.empty and not refine
    assert (tmp_path / "out" / mtsc.SUMMARY_FILE).read_text() == "\t".join(mtsc.SUMMARY_COLUMNS) + "\n"


def test_scaffold_without_instagraal(community, tmp_path, monkeypatch):
    """Without instaGRAAL's refine, the step is refused before anything is
    written."""
    monkeypatch.setattr("metator.scaffold.has_refine", lambda: False)
    with pytest.raises(mtsc.ScaffoldError, match="needs instaGRAAL's refine"):
        mtsc.scaffold(str(community.fine_map), str(community.assembly), str(tmp_path / "out"), str(tmp_path / "tmp"))
    assert not (tmp_path / "out").exists()


# ---------------------------------------------------------------------------
# The map of the scaffolds
# ---------------------------------------------------------------------------

# Contigs of two MAGs and __unbinned__: G1's a, b and c, which refine lays out
# as two scaffolds, a then b turned, and c in two parts, cut where refine cut
# it, its circular scaffold; G2's e, which it leaves a scaffold of its own;
# and d, of no MAG.
CONTIGS = pd.DataFrame(
    {"genome": ["G1", "G1", "G1", "__unbinned__", "G2"], "length": [100, 300, 200, 50, 70]}, index=list("abcde")
)
LAYOUT = pd.DataFrame(
    [("S1", "a", 1, 0, 100), ("S1", "b", -1, 0, 300), ("S2", "c", 1, 50, 200), ("S2", "c", 1, 0, 50), ("S3", "e", 1, 0, 70)],
    columns=["sequence", "contig", "orientation", "start", "end"],
)


def test_read_info_frags(tmp_path):
    """An info_frags file of refine, its scaffolds and their parts of contigs,
    in order."""
    path = tmp_path / "MAG.info_frags.txt"
    path.write_text(
        ">MAG_scaffold_1\ninit_contig\tid_frag\torientation\tstart\tend\na\t1\t1\t0\t100\nb\t2\t-1\t0\t300\n"
        ">MAG_scaffold_2\ninit_contig\tid_frag\torientation\tstart\tend\nc\t3\t1\t50\t200\nc\t3\t1\t0\t50\n"
    )
    layout = mtsc.read_info_frags(path)
    assert layout.values.tolist() == [
        ["MAG_scaffold_1", "a", 1, 0, 100],
        ["MAG_scaffold_1", "b", -1, 0, 300],
        ["MAG_scaffold_2", "c", 1, 50, 200],
        ["MAG_scaffold_2", "c", 1, 0, 50],
    ]
    assert mtsc.read_info_frags(tmp_path / "MAG.info_frags.txt").dtypes["start"] == "int64"


def test_sequence_pieces():
    """The sequences: the scaffolds, then each other contig, whole, in the order
    of the map; a junction between two parts of different contigs (a, b), none
    between the two parts of c, the ends of its circular scaffold; each
    sequence in the genome of its contigs."""
    pieces, sequences = mtsc.sequence_pieces(CONTIGS, LAYOUT, "NNNNNN")
    assert pieces[["sequence", "contig", "orientation", "start", "end", "offset"]].values.tolist() == [
        ["S1", "a", 1, 0, 100, 0],
        ["S1", "b", -1, 0, 300, 106],
        ["S2", "c", 1, 50, 200, 0],
        ["S2", "c", 1, 0, 50, 150],
        ["S3", "e", 1, 0, 70, 0],
        ["d", "d", 1, 0, 50, 0],
    ]
    assert sequences.to_dict("index") == {
        "S1": {"length": 406, "genome": "G1"},
        "S2": {"length": 200, "genome": "G1"},
        "S3": {"length": 70, "genome": "G2"},
        "d": {"length": 50, "genome": "__unbinned__"},
    }
    # No junction: the parts end to end.
    _, sequences = mtsc.sequence_pieces(CONTIGS, LAYOUT, "")
    assert sequences["length"].tolist() == [400, 200, 70, 50]


@pytest.mark.parametrize(
    ("layout", "message"),
    [
        (
            LAYOUT.assign(contig=["a", "b", "c", "c", "z"]),
            "The layout of the scaffolds names contigs that are not of the map: 'z'.",
        ),
        (LAYOUT.drop(index=3), "does not cover each of these contigs once, end to end: 'c'."),
        (LAYOUT.assign(end=[100, 300, 200, 60, 70]), "does not cover each of these contigs once, end to end: 'c'."),
        (pd.concat([LAYOUT, LAYOUT.iloc[[0]]]), "does not cover each of these contigs once, end to end: 'a'."),
        (LAYOUT.assign(sequence=["S1", "S1", "S2", "S2", "d"]), "Scaffolds are named as contigs of the map: 'd'."),
    ],
    ids=["unknown contig", "a part missing", "parts overlapping", "a contig twice", "a scaffold named as a contig"],
)
def test_sequence_pieces_refuses_a_layout_that_is_not_of_the_contigs(layout, message):
    """A layout that does not cover each of its contigs once, end to end, that
    names contigs not of the map, or a scaffold as a contig of its own."""
    with pytest.raises(mtsc.ScaffoldError, match=re.escape(message)):
        mtsc.sequence_pieces(CONTIGS, layout)


def test_junctions():
    """The junction comes before a part of a contig that follows a part of
    another contig in its sequence (b, after a): not before the first part
    of a sequence, nor between the two parts of c, the ends of its circular
    scaffold."""
    assert mtsc.junctions(LAYOUT).tolist() == [False, True, False, False, False]
    assert mtsc.junctions(LAYOUT.iloc[:0]).tolist() == []


def test_map_scaffolds():
    """What the map of the clusters stores of a run: the parts of the contigs of
    the scaffolds, in order, with the junction of the run before b, which
    follows a, and none between the two parts of c, the ends of its circular
    scaffold; the circular scaffolds; the status of each MAG, and why the run
    did not scaffold it; and the entry of the run."""
    table = pd.DataFrame(
        [
            ["G1", 3, 600, 400, 2, 400, 400, 1, mtsc.SCAFFOLDED, ""],
            ["G2", 1, 70, 70, pd.NA, pd.NA, pd.NA, pd.NA, mtsc.SKIPPED, SKIPPED_SHORT],
        ],
        columns=mtsc.SUMMARY_COLUMNS,
    )
    stored = mtsc.map_scaffolds(mtsc.Scaffolded(table, LAYOUT, ["S2"], {"junction": "NNNNNN"}), {"version": "x"})
    assert list(stored.pieces.columns) == ["scaffold", "contig", "start", "end", "orientation", "gap"]
    assert stored.pieces.values.tolist() == [
        ["S1", "a", 0, 100, 1, 0],
        ["S1", "b", 0, 300, -1, 6],
        ["S2", "c", 50, 200, 1, 0],
        ["S2", "c", 0, 50, 1, 0],
        ["S3", "e", 0, 70, 1, 0],
    ]
    assert stored.circular == ["S2"] and stored.entry == {"version": "x"}
    assert stored.genomes.values.tolist() == [["G1", mtsc.SCAFFOLDED, ""], ["G2", mtsc.SKIPPED, SKIPPED_SHORT]]
    # No junction: the parts end to end; a reason that the table lacks, empty.
    table.loc[1, "reason"] = pd.NA
    stored = mtsc.map_scaffolds(mtsc.Scaffolded(table, LAYOUT, [], {"junction": ""}), {})
    assert stored.pieces["gap"].tolist() == [0] * 5
    assert stored.genomes["reason"].tolist() == ["", ""]
    # No scaffold: no part.
    empty = mtsc.map_scaffolds(mtsc.Scaffolded(table.iloc[:0], LAYOUT.iloc[:0], [], {"junction": "N"}), {})
    assert empty.pieces.empty and empty.genomes.empty


def test_contig_bins_each_within_a_bin_of_the_sequences():
    """The bins of the contigs that the pairs are counted in tile every contig,
    in the order of the map, and each is within one bin of the sequences, to
    which lifted_bin_ids moves it: both of its ends are in it, whichever way
    its part is turned (b), or cut (c)."""
    pieces, sequences = mtsc.sequence_pieces(CONTIGS, LAYOUT)
    bins = mtsc.contig_bins(pieces, CONTIGS, binsize=40)
    for name, group in bins.groupby("chrom", sort=False):
        assert group["start"].tolist() == [0, *group["end"].tolist()[:-1]] and group["end"].iloc[-1] == CONTIGS.length[name]
    assert list(pd.unique(bins["chrom"])) == list(CONTIGS.index)
    ids = mtsc.lifted_bin_ids(bins, pieces, sequences, binsize=40)
    first = bins.assign(end=bins["start"] + 1)
    last = bins.assign(start=bins["end"] - 1)
    assert (mtsc.lifted_bin_ids(first, pieces, sequences, 40) == ids).all()
    assert (mtsc.lifted_bin_ids(last, pieces, sequences, 40) == ids).all()
    # b, turned, from 106 to 406 on S1: its first base is the last of S1.
    assert mtsc.lifted_bin_ids(pd.DataFrame({"chrom": ["b"], "start": [0], "end": [1]}), pieces, sequences, 40).tolist() == [10]
    # c from 0 to 50 is the end of S2 (bins 11 to 15): its base 0 at 150.
    assert mtsc.lifted_bin_ids(pd.DataFrame({"chrom": ["c"], "start": [0], "end": [1]}), pieces, sequences, 40).tolist() == [14]
    # The sequences in bins of 40 along each: S1, 11 bins; S2, 5; S3, 2; d, 2.
    assert sorted(set(ids.tolist())) == list(range(20))
    with pytest.raises(mtsc.ScaffoldError, match=re.escape("1 bin(s) of the map are on no contig of the scaffolds, such as z.")):
        mtsc.lifted_bin_ids(pd.DataFrame({"chrom": ["a", "z"], "start": [0, 0], "end": [1, 1]}), pieces, sequences)


def test_scaffold_tables():
    """The contigs table of the map of the scaffolds: each sequence, its genome,
    the contigs of the assembly in it, and whether refine closed it; the mean
    gc of its contigs, by their length (c has none), and the sum of their
    n_restriction_sites (the two parts of c sharing it); the other columns of
    the contigs not carried. Its genomes table: the columns of the genomes of the
    map but those metacooler computes, and the scaffolds of each MAG."""
    pieces, sequences = mtsc.sequence_pieces(CONTIGS, LAYOUT)
    mc = SimpleNamespace(
        contigs=pd.DataFrame(
            {
                "name": list("abcde"),
                "length": CONTIGS["length"].tolist(),
                "gc": [40.0, 60.0, float("nan"), 50.0, 30.0],
                "n_restriction_sites": [10, 30, 20, 5, 7],
                "markers_Bact105": ["x", "", "", "", ""],
            }
        ),
        genomes=pd.DataFrame(
            {
                "name": ["__unbinned__", "G1", "G2"],
                "length": [50, 600, 70],
                "n_contigs": [1, 3, 1],
                "n_bins": [1, 3, 1],
                "Completeness": [float("nan"), 0.9, 0.5],
                "parent": ["", "G0", "G0"],
                "qc_inter_genome": [1, 2, 3],
            }
        ),
    )
    table = pd.DataFrame(
        [["G1", 3, 600, 300, 2, 406, 406, 1, mtsc.SCAFFOLDED, ""], ["G2", 1, 70, 70, 1, 70, 70, 0, mtsc.SCAFFOLDED, ""]],
        columns=mtsc.SUMMARY_COLUMNS,
    )
    contigs, genomes = mtsc.scaffold_tables(mc, pieces, sequences, table, ["S2"])
    assert list(contigs.columns) == ["contig_name", "genome_name", "assembly_contigs", "circular", "gc", "n_restriction_sites"]
    assert contigs.drop(columns="gc").values.tolist() == [
        ["S1", "G1", 2, 0, 40.0],
        ["S2", "G1", 1, 1, 20.0],
        ["S3", "G2", 1, 0, 7.0],
        ["d", "__unbinned__", 1, 0, 5.0],
    ]
    assert contigs["gc"].tolist()[0] == pytest.approx(55.0)
    assert pd.isna(contigs["gc"].tolist()[1]) and contigs["gc"].tolist()[2:] == [30.0, 50.0]
    assert list(genomes.columns) == [
        "genome_name", "Completeness", "parent", "scaffolds", "scaffold_N50", "largest_scaffold", "circular_scaffolds",
        "scaffold_status",
    ]  # fmt: skip
    assert genomes["genome_name"].tolist() == ["__unbinned__", "G1", "G2"]
    assert genomes["scaffolds"].tolist()[1:] == [2, 1] and pd.isna(genomes["scaffolds"].tolist()[0])
    assert genomes["scaffold_status"].tolist()[1:] == [mtsc.SCAFFOLDED] * 2


def _contig_map(tmp_path, pixels):
    """The map of the contigs of CONTIGS, in their genomes, in bins of 25 bp,
    with pixels (bin1_id, bin2_id and count)."""
    cool = tmp_path / "contigs.cool"
    cooler.create_cooler(str(cool), mtsc.tiled_bins(CONTIGS["length"], 25), pixels)
    genomes = tmp_path / "genomes.tsv"
    pd.DataFrame({"contig_name": CONTIGS.index, "genome_name": CONTIGS["genome"]}).to_csv(genomes, sep="\t", index=False)
    metacool = tmp_path / "contigs.metacool"
    metacooler.from_cool(str(cool), str(metacool), contig_genome_map=str(genomes), keep_partial=False)
    return metacool


def test_write_scaffold_cool_of_a_map_without_contacts(tmp_path):
    """A map without a contact gives a map of the scaffolds without one: the
    bins along its sequences, and no pixel."""
    empty = pd.DataFrame({"bin1_id": [], "bin2_id": [], "count": []}, dtype="int64")
    metacool = _contig_map(tmp_path, empty)
    pieces, sequences = mtsc.sequence_pieces(CONTIGS, LAYOUT)
    path = tmp_path / "scaffolds.cool"
    assert mtsc.write_scaffold_cool(str(metacool), pieces, sequences, str(path), binsize=40) == 0
    written = cooler.Cooler(str(path))
    assert (written.chromnames, written.info["nbins"], written.info["nnz"]) == (["S1", "S2", "S3", "d"], 20, 0)


def test_write_scaffold_cool_writes_its_sequences_as_integers(tmp_path):
    """The map of the scaffolds is written by metacooler's writer, from chunks
    of the pixels of the map, which it merges: the sequence of each bin as an
    integer, not as the HDF5 enum of their names that cooler builds in a time
    that grows as the square of their number, and cooler reads their names
    from the chroms table all the same. It holds every contact of the map."""
    one, two = np.triu_indices(len(mtsc.tiled_bins(CONTIGS["length"], 25)))
    pixels = pd.DataFrame({"bin1_id": one, "bin2_id": two, "count": np.ones(len(one), dtype="int64")})
    metacool = _contig_map(tmp_path, pixels)
    pieces, sequences = mtsc.sequence_pieces(CONTIGS, LAYOUT)
    path = tmp_path / "scaffolds.cool"
    # 435 pixels, read 100 at a time: five chunks to merge.
    total = mtsc.write_scaffold_cool(str(metacool), pieces, sequences, str(path), binsize=40, chunksize=100)
    assert total == len(pixels) == 435
    written = cooler.Cooler(str(path))
    assert written.pixels()[:]["count"].sum() == total
    assert pd.unique(written.bins()[:]["chrom"].astype(str)).tolist() == ["S1", "S2", "S3", "d"]
    with h5py.File(path, "r") as handle:
        assert h5py.check_enum_dtype(handle["bins/chrom"].dtype) is None
        assert handle["bins/chrom"].attrs["enum_path"] == "/chroms/name"


def _placed(layouts, junction, binsize=mtsc.BINSIZE):
    """Where a base of a contig is on the sequences of the map of the scaffolds,
    computed by hand: a function of the contig and the position of the base,
    from 1, as a pairs file gives it, which returns its sequence and the start
    of its bin of binsize there. layouts: the scaffolds, each a list of parts
    of contigs (contig, orientation, start, end); a contig of none is a
    sequence of its own."""
    where = {}
    for name, parts in layouts.items():
        offset, previous = 0, None
        for contig, orientation, start, end in parts:
            offset += len(junction) if previous not in (None, contig) else 0
            where.setdefault(contig, []).append((start, end, orientation, name, offset))
            offset, previous = offset + end - start, contig

    def place(contig, position):
        base = position - 1
        for start, end, orientation, name, offset in where.get(contig, [(0, float("inf"), 1, contig, 0)]):
            if start <= base < end:
                at = offset + (base - start if orientation == 1 else end - 1 - base)
                return name, at // binsize * binsize
        raise AssertionError((contig, position))

    return place


def _pixels(metacool):
    """The contacts of a map, by pair of bins, each named by its sequence and its
    start, the two in order."""
    pixels = metacooler.MetaCooler(str(metacool)).pixels(join=True)
    counted = {}
    for chrom1, start1, chrom2, start2, count in zip(
        pixels["chrom1"].astype(str),
        pixels["start1"],
        pixels["chrom2"].astype(str),
        pixels["start2"],
        pixels["count"],
        strict=True,
    ):
        key = tuple(sorted([(chrom1, int(start1)), (chrom2, int(start2))]))
        counted[key] = counted.get(key, 0) + int(count)
    return counted


def _all_layouts(out, mags):
    """The scaffolds of the MAGs that the step wrote in out, each a list of its
    parts of contigs (see _layouts)."""
    return {name: parts for mag in mags for name, parts in _layouts(out / f"{mag}.info_frags.txt").items()}


def test_scaffold_map_from_pairs(community, turning_refine, tmp_path, logged):
    """From the pairs of the run, the map of the scaffolds holds every contact,
    each read counted in the bin of 5 kb of the scaffolds that it falls in,
    turned contigs and circular scaffolds cut in a contig as well: those of the
    pairs moved onto the scaffolds by hand. Its sequences are the scaffolds, as
    in the FASTA files, then the other contigs; its genomes are those of the
    map, with the scaffolds of each MAG; it records the command and the step."""
    out = tmp_path / "out"
    scaffolded = mtsc.scaffold(
        str(community.contig_map),
        str(community.assembly),
        str(out),
        str(tmp_path / "tmp"),
        pairs=[str(community.pairs)],
        command="metator scaffolds contigs.metacool",
    )
    table = scaffolded.table
    path = out / f"contigs{mtsc.MAP_SUFFIX}"
    assert metacooler.validate(str(path)) is None
    mc = metacooler.MetaCooler(str(path))
    assert (mc.info["bin-size"], mc.info["bin-type"]) == (mtsc.BINSIZE, "fixed")
    # The sequences: the scaffolds of each MAG, as their FASTA files have them,
    # and the contigs of genome_3, which the step skipped.
    records = {name: seq for mag in ("genome_1", "genome_2") for name, seq in synthetic.read_fasta(out / f"{mag}.fa").items()}
    others = {contig.name: contig.length for contig in community.metagenome.molecule("genome_3").contigs}
    assert dict(zip(mc.contigs["name"].astype(str), mc.contigs["length"].tolist(), strict=True)) == {
        **{name: len(seq) for name, seq in records.items()},
        **others,
    }
    layouts = _all_layouts(out, ("genome_1", "genome_2"))
    contigs = {contig.name: contig.seq for contig in community.metagenome.contigs}
    assert all(records[name] == _scaffold_sequence(contigs, parts, mtsc.JUNCTION) for name, parts in layouts.items())
    # The contacts: every pair, moved onto the sequences by hand.
    place = _placed(layouts, mtsc.JUNCTION)
    expected = {}
    for chrom1, pos1, chrom2, pos2 in community.metagenome.pairs[["chr1", "pos1", "chr2", "pos2"]].itertuples(index=False):
        key = tuple(sorted([place(chrom1, pos1), place(chrom2, pos2)]))
        expected[key] = expected.get(key, 0) + 1
    assert _pixels(path) == expected
    assert mc.info["sum"] == len(community.metagenome.pairs)
    # The genomes, and the sequences: their contigs, and those refine closed.
    assert mc.genomes["name"].astype(str).tolist() == ["genome_1", "genome_2", "genome_3"]
    assert mc.genomes["scaffolds"].tolist()[:2] == table["scaffolds"].tolist()[:2]
    assert mc.genomes["scaffold_status"].astype(str).tolist() == table["status"].tolist()
    assert mc.genomes["circular_scaffolds"].tolist()[:2] == [2, 2]
    sequences = mc.contigs.set_index(mc.contigs["name"].astype(str))
    assert {name: sequences.loc[name, "assembly_contigs"] for name in layouts} == {
        name: len({contig for contig, *_ in parts}) for name, parts in layouts.items()
    }
    assert sorted(sequences.index[sequences["circular"] == 1]) == [
        f"{mag}_scaffold_{number}" for mag in ("genome_1", "genome_2") for number in (2, 3)
    ]
    assert mc.metadata["commands"] == ["metator scaffolds contigs.metacool"]
    assert mc.metadata["metator"]["scaffolds"] == {"map": str(community.contig_map), **scaffolded.settings}
    # The map gives no enzymes of its library: nor does the map of the
    # scaffolds.
    assert mtmc.ENZYMES_KEY not in mc.metadata
    assert scaffolded.settings == {
        "instagraal": None,
        "contacts": "pairs",
        "enzyme": None,
        "junction": mtsc.JUNCTION,
        "binsize": mtsc.BINSIZE,
    }
    # The scaffolds that the map of the clusters stores: where metacooler reads
    # each contig in them, turned ones turned, and the contig cut at the
    # origin of a circular scaffold where its first part is; and, written from
    # the assembly, the sequences of refine's FASTA files, base for base.
    stored = tmp_path / "stored.metacool"
    stored.write_bytes(community.contig_map.read_bytes())
    mtmc.write_map(str(stored), str(stored), scaffolds=mtsc.map_scaffolds(scaffolded, {}), force=True)
    held = metacooler.MetaCooler(str(stored)).scaffolds
    places = held.contigs.set_index("contig")[["scaffold", "rank", "orientation"]]
    for mag in ("genome_1", "genome_2"):
        one, two, three, four, five, *rest = _map_order(community.contig_map, mag)
        scaffold = [f"{mag}_scaffold_{number}" for number in (1, 1, 2, 2, 3)]
        scaffold += [f"{mag}_scaffold_{number}" for number in range(4, 4 + len(rest))]
        assert places.loc[[one, two, three, four, five, *rest]].values.tolist() == [
            [name, rank, orientation]
            for rank, (name, orientation) in enumerate(zip(scaffold, [1, -1, 1, -1, -1, *([1] * len(rest))], strict=True), 1)
        ]
    assert sorted(held.sequences["name"][held.sequences["circular"]]) == sorted(
        f"{mag}_scaffold_{number}" for mag in ("genome_1", "genome_2") for number in (2, 3)
    )
    scaffolds = held.sequences["name"].astype(str).tolist()
    metacooler.export_sequences(str(stored), tmp_path / "exported.fa", scaffolds=scaffolds, fasta=str(community.assembly))
    assert synthetic.read_fasta(tmp_path / "exported.fa") == records
    # The map of the scaffolds stores its sequences, from the assembly: each
    # scaffold as refine's FASTA file holds it, turned contigs and circular
    # scaffolds cut in a contig as well, then the other contigs, whole.
    assert mc.sequences.has_bases
    assert mc.sequences.fetch() == {**records, **{name: contigs[name] for name in others}}
    assert (
        "INFO",
        f"The map of the scaffolds, {len(records) + len(others)} sequence(s) ({len(records)} scaffold(s)), 250,000 "
        f"contact(s), and the bases of its sequences: {path}",
    ) in logged()


def test_scaffold_map_from_the_sequences_that_the_map_stores(community, turning_refine, tmp_path, logged):
    """Without the assembly, the step reads the bases of the contigs that the
    map stores: the FASTA files of the MAGs that refine reads, and the
    sequences of the map of the scaffolds, are those that the assembly gives;
    with sequences False, the map of the scaffolds stores the md5 of each of
    its sequences alone. A map that stores no bases is refused."""
    stored = tmp_path / "stored.metacool"
    stored.write_bytes(community.fine_map.read_bytes())
    metacooler.write_sequences(str(stored), str(community.assembly))
    given = tmp_path / "given"
    mtsc.scaffold(str(community.fine_map), str(community.assembly), str(given), str(tmp_path / "tmp-given"))
    out = tmp_path / "out"
    mtsc.scaffold(str(stored), None, str(out), str(tmp_path / "tmp"))
    for mag in ("genome_1", "genome_2"):
        assert (out / f"{mag}.fa").read_text() == (given / f"{mag}.fa").read_text()
    expected = metacooler.MetaCooler(str(given / f"fine{mtsc.MAP_SUFFIX}")).sequences.fetch()
    assert metacooler.MetaCooler(str(out / f"stored{mtsc.MAP_SUFFIX}")).sequences.fetch() == expected
    md5 = tmp_path / "md5"
    mtsc.scaffold(str(stored), None, str(md5), str(tmp_path / "tmp-md5"), sequences=False)
    sequences = metacooler.MetaCooler(str(md5 / f"stored{mtsc.MAP_SUFFIX}")).sequences
    assert not sequences.has_bases
    assert sequences.contigs["md5"].tolist() == [hashlib.md5(bases.upper().encode()).hexdigest() for bases in expected.values()]
    assert any(
        message.endswith(f"and the md5 of each of its sequences: {md5 / f'stored{mtsc.MAP_SUFFIX}'}") for _, message in logged()
    )
    with pytest.raises(mtmc.MetacoolError, match="holds no sequences"):
        mtsc.scaffold(str(community.fine_map), None, str(tmp_path / "none"), str(tmp_path / "tmp-none"))


def test_scaffold_map_from_the_map(community, turning_refine, tmp_path, logged):
    """From a map whose bins are within its contigs, the map of the scaffolds
    holds every contact of the map, each bin of the map counted in the bin of 5
    kb of the scaffolds that holds its middle."""
    out = tmp_path / "out"
    mtsc.scaffold(str(community.fine_map), str(community.assembly), str(out), str(tmp_path / "tmp"))
    path = out / f"fine{mtsc.MAP_SUFFIX}"
    place = _placed(_all_layouts(out, ("genome_1", "genome_2")), mtsc.JUNCTION)
    pixels = metacooler.MetaCooler(str(community.fine_map)).pixels(join=True)
    expected = {}
    columns = ["chrom1", "start1", "end1", "chrom2", "start2", "end2", "count"]
    for chrom1, start1, end1, chrom2, start2, end2, count in pixels[columns].itertuples(index=False, name=None):
        middle1, middle2 = start1 + (end1 - start1 - 1) // 2, start2 + (end2 - start2 - 1) // 2
        key = tuple(sorted([place(str(chrom1), middle1 + 1), place(str(chrom2), middle2 + 1)]))
        expected[key] = expected.get(key, 0) + int(count)
    assert _pixels(path) == expected
    assert metacooler.MetaCooler(str(path)).metadata["metator"]["scaffolds"]["contacts"] == "map"
    assert any(
        message.startswith(f"The map of the scaffolds: the contacts of the bins of {community.fine_map}")
        for _, message in logged()
    )


def test_scaffold_map_has_dendrograms_when_the_map_has(community, refine, tmp_path):
    """The map of the scaffolds has the dendrograms of its genomes and of their
    sequences when the map of the clusters has some, and none when it has
    none."""
    with_trees = tmp_path / "trees.metacool"
    with_trees.write_bytes(community.fine_map.read_bytes())
    metacooler.compute_dendrograms(str(with_trees))
    for metacool, out in ((with_trees, tmp_path / "with"), (community.fine_map, tmp_path / "without")):
        mtsc.scaffold(str(metacool), str(community.assembly), str(out), str(out.with_name(f"{out.name}-tmp")))
        dendrograms = metacooler.MetaCooler(str(out / f"{metacool.stem}{mtsc.MAP_SUFFIX}")).dendrograms
        if metacool == with_trees:
            assert {tree.level for tree in dendrograms} == {"genome", "contig"}
        else:
            assert not dendrograms


def test_scaffold_writes_no_map_without_scaffolds(community, tmp_path, monkeypatch, logged):
    """A run that scaffolds no MAG, refine stopping on each, writes no map of
    the scaffolds, and says so."""
    errors = {mag: ValueError("Not enough contacts.") for mag in ("genome_1", "genome_2")}
    monkeypatch.setattr("metator.scaffold.has_refine", lambda: True)
    monkeypatch.setattr("metator.scaffold.run_refine", fake_refine([], errors=errors))
    out = tmp_path / "out"
    mtsc.scaffold(str(community.fine_map), str(community.assembly), str(out), str(tmp_path / "tmp"))
    assert sorted(path.name for path in out.iterdir()) == [mtsc.SUMMARY_FILE]
    assert logged()[-1] == ("INFO", f"No MAG scaffolded: no map of the scaffolds ({mtsc.MAP_SUFFIX}).")


# ---------------------------------------------------------------------------
# instaGRAAL's own refine
# ---------------------------------------------------------------------------


def _layouts(path):
    """The scaffolds of an info_frags file, each its contigs and their
    orientation, in order."""
    layouts, current = {}, None
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            current = layouts.setdefault(line[1:], [])
        elif line and not line.startswith("init_contig"):
            name, _, orientation, start, end = line.split("\t")
            current.append((name, int(orientation), int(start), int(end)))
    return layouts


@pytest.mark.parametrize("source", ["pairs", "fragments", "map"])
def test_refine_joins_neighbours(source, community, tmp_path):
    """instaGRAAL's refine, where it is installed, from the pairs of the run (in
    bins of 5 kb, or in restriction fragments, with the enzymes of the library)
    or from a map of 1 kb bins: it scaffolds both genomes of contigs of 15 kb or
    more, and joins only contigs that are neighbours in their genome, in the
    order of the genome, those of 15 kb or more as the genome orients them (a
    contig under a bin of 5 kb tells nothing of its orientation), each contig
    whole, once (or in two pieces, where refine cuts a circular chromosome at
    its origin); each scaffold
    is its contigs, as refine orients them, joined by the junction; and the
    table counts the scaffolds of the FASTA files, junctions included, and the
    circular ones that the report of refine lists."""
    pytest.importorskip("instagraal.refine")
    out = tmp_path / "out"
    metacool, pairs = (community.fine_map, None) if source == "map" else (community.contig_map, [str(community.pairs)])
    enzyme = "DpnII,HinfI" if source == "fragments" else None
    table = mtsc.scaffold(
        str(metacool), str(community.assembly), str(out), str(tmp_path / "tmp"), pairs=pairs, enzyme=enzyme
    ).table
    assert table["status"].tolist() == [mtsc.SCAFFOLDED, mtsc.SCAFFOLDED, mtsc.SKIPPED]
    contigs = {contig.name: contig for contig in community.metagenome.contigs}
    for row in table[table["status"] == mtsc.SCAFFOLDED].itertuples():
        molecule = community.metagenome.molecule(row.MAG)
        order = [contig.name for contig in molecule.contigs]
        records = synthetic.read_fasta(out / f"{row.MAG}.fa")
        layouts = _layouts(out / f"{row.MAG}.info_frags.txt")
        assert list(layouts) == list(records) and row.scaffolds == len(records) < row.contigs
        # Every contig, whole, once: in two pieces where refine cuts a circular
        # chromosome that it closed at its origin, at both ends of it.
        covered = {}
        for name, _, start, end in (part for layout in layouts.values() for part in layout):
            covered[name] = covered.get(name, 0) + end - start
        assert covered == {name: contigs[name].length for name in order}
        for scaffold, layout in layouts.items():
            # Which way the scaffold reads its genome: as its long contigs do.
            ways = {
                orientation * (-1 if contigs[name].reverse else 1)
                for name, orientation, *_ in layout
                if contigs[name].length >= mtsc.MIN_CONTIG_LENGTH
            }
            assert len(ways) <= 1, scaffold
            way = ways.pop() if ways else 1
            for (first, *_), (second, *_) in itertools.pairwise(layout):
                step = order.index(second) - order.index(first)
                assert (step % len(order) if molecule.circular else step) == (
                    way if way == 1 or not molecule.circular else len(order) - 1
                ), (scaffold, first, second)
            pieces = []
            for name, orientation, start, end in layout:
                seq = contigs[name].seq[start:end]
                pieces.append(seq if orientation == 1 else synthetic.reverse_complement(seq))
            assert records[scaffold] == mtsc.JUNCTION.join(pieces), scaffold
        lengths = [len(seq) for seq in records.values()]
        assert (row.scaffold_N50, row.largest_scaffold) == (mtsc.n50(lengths), max(lengths))
        report = (out / f"{row.MAG}.report.txt").read_text()
        circular = re.search(r"^Circular scaffolds \([^)]*\): (\w+)", report, re.MULTILINE).group(1)
        assert row.circular == (0 if circular == "none" else int(circular))
    # The map of the scaffolds: the scaffolds as refine wrote them, every
    # contact of the run.
    mc = metacooler.MetaCooler(str(out / f"{Path(metacool).stem}{mtsc.MAP_SUFFIX}"))
    lengths = dict(zip(mc.contigs["name"].astype(str), mc.contigs["length"].tolist(), strict=True))
    for mag in table["MAG"][table["status"] == mtsc.SCAFFOLDED]:
        assert all(lengths[name] == len(seq) for name, seq in synthetic.read_fasta(out / f"{mag}.fa").items())
    assert mc.info["sum"] == len(community.metagenome.pairs)


# ---------------------------------------------------------------------------
# metator scaffolds
# ---------------------------------------------------------------------------


def _scaffolds(metacool):
    """The scaffolds that a map of the clusters holds, as metacooler reads them
    (a metacooler.Scaffolds, None without), and the scaffolds entry of its
    metator metadata."""
    mc = metacooler.MetaCooler(str(metacool))
    return mc.scaffolds, mc.metadata.get("metator", {}).get(mtmc.SCAFFOLD_ENTRY)


def test_metator_scaffold(community, refine, tmp_path, run_cli):
    """metator scaffolds MAP -a ASSEMBLY -o DIR writes the scaffolds of the MAGs
    of the map in DIR/scaffolds, with their table and the map of the
    scaffolds, which records the command line, and no log file; its temporary
    directory is removed. It stores them in the map of the run, DIR/NAME.metacool,
    in its order, and leaves MAP as it was: in its /scaffolds group, the parts
    of the contigs of each scaffold, from which metacooler reads where each
    contig of a scaffolded MAG is in its scaffolds, and the status of each
    MAG; and the run, under its metator metadata. No column of the map."""
    out = tmp_path / "out"
    before = community.fine_map.read_bytes()
    run_cli("scaffolds", community.fine_map, "-a", community.assembly, "-o", out, "-T", tmp_path / "tmp")
    assert sorted(path.name for path in out.iterdir()) == ["fine.metacool", mtsc.SCAFFOLDS_DIR]
    table = pd.read_csv(out / mtsc.SCAFFOLDS_DIR / mtsc.SUMMARY_FILE, sep="\t", keep_default_na=False)
    assert table["status"].tolist() == [mtsc.SCAFFOLDED, mtsc.SCAFFOLDED, mtsc.SKIPPED]
    command = f"metator scaffolds {community.fine_map} -a {community.assembly} -o {out} -T {tmp_path / 'tmp'}"
    mc = metacooler.MetaCooler(str(out / mtsc.SCAFFOLDS_DIR / f"fine{mtsc.MAP_SUFFIX}"))
    assert mc.metadata["commands"] == [command]
    assert [call["junction"] for call in refine] == [mtsc.JUNCTION] * 2
    assert not logs(out) and not (tmp_path / "tmp").exists()
    # The map of the run: that of MAP, in its order, with the scaffolds.
    assert community.fine_map.read_bytes() == before
    metacool = out / "fine.metacool"
    assert metacooler.validate(str(metacool)) is None
    run, original = metacooler.MetaCooler(str(metacool)), metacooler.MetaCooler(str(community.fine_map))
    assert run.contigs["name"].tolist() == original.contigs["name"].tolist()
    assert run.info["sum"] == original.info["sum"]
    held, entry = _scaffolds(metacool)
    layouts = _all_layouts(out / mtsc.SCAFFOLDS_DIR, ("genome_1", "genome_2"))
    places = held.contigs.set_index("contig")
    for mag in ("genome_1", "genome_2"):
        order = _map_order(metacool, mag)
        assert places.loc[order, "rank"].tolist() == list(range(1, len(order) + 1))
        assert places.loc[order, "orientation"].tolist() == [1] * len(order)
        assert [places.loc[name, "scaffold"] for name in order] == [
            scaffold for scaffold, parts in layouts.items() if scaffold.startswith(f"{mag}_") for _ in parts
        ]
    # The scaffolds of each MAG, as the table has them; genome_3, skipped, has
    # none, and its contigs are in none, but its status says why.
    assert not set(_map_order(metacool, "genome_3")) & set(places.index)
    genomes = held.genomes
    assert genomes["genome"].tolist() == table["MAG"].tolist()
    assert genomes[["status", "reason"]].values.tolist() == table[["status", "reason"]].values.tolist()
    assert genomes["n_scaffolds"].tolist() == [*(int(value) for value in table["scaffolds"][:2]), 0]
    assert genomes["n50"].tolist()[:2] == [int(value) for value in table["scaffold_N50"][:2]]
    assert genomes["largest"].tolist()[:2] == [int(value) for value in table["largest_scaffold"][:2]]
    assert genomes["n_circular"].tolist() == [0, 0, 0] and pd.isna(genomes["n50"].iloc[2])
    # Found from the contacts, by metator scaffolds, which an edit that drops
    # them names.
    assert held.depends_on == ["genome_id", *mtmc.SCAFFOLD_DEPENDS_ON]
    assert held.parameters == {"tool": mtmc.SCAFFOLD_TOOL, "version": __version__}
    assert entry == {
        "version": __version__,
        "command": command,
        "parameters": entry["parameters"],
        "instagraal": None,
        "contacts": "map",
        "enzyme": None,
        "junction": mtsc.JUNCTION,
        "binsize": mtsc.BINSIZE,
    }
    assert entry["parameters"]["map"] == str(community.fine_map) and entry["parameters"]["inplace"] is False
    # The tables of the map are those of MAP: no column of the scaffolds.
    assert list(run.contigs.columns) == list(original.contigs.columns)
    assert list(run.genomes.columns) == list(original.genomes.columns)
    assert run.labels == original.labels


def test_metator_scaffold_with_pairs(community, refine, tmp_path, run_cli):
    """--pairs: the pairs files of the run, a glob pattern here, which the
    contacts are counted from, for a map of one bin per contig; -e, the
    enzymes of the library, in whose restriction fragments they are counted;
    -j, the junction; -N keeps the temporary directory, with the FASTA file
    and the contact map of each MAG."""
    (tmp_path / "pairs").mkdir()
    lines = community.pairs.read_text().splitlines(keepends=True)
    (tmp_path / "pairs" / "L1.pairs").write_text("".join(lines))
    out = tmp_path / "out"
    run_cli("scaffolds", community.contig_map, "-a", community.assembly, "--pairs", tmp_path / "pairs" / "L*.pairs",
            "-e", "DpnII,HinfI", "-j", "N" * 100, "-o", out, "-T", tmp_path / "tmp", "-N")  # fmt: skip
    assert [call["junction"] for call in refine] == ["N" * 100] * 2
    assert [call["contacts"] for call in refine] == [
        _contacts_within(community.metagenome, mag) for mag in ("genome_1", "genome_2")
    ]
    for call in refine:
        assert call["bins"].values.tolist() == _fragments(call["records"], "DpnII,HinfI", tmp_path).values.tolist()
    (kept,) = (tmp_path / "tmp").iterdir()
    for mag in ("genome_1", "genome_2"):
        assert (kept / "mags" / f"{mag}.fa").exists() and (kept / f"contacts_{mag}.cool").exists()


# The enzymes of the library, as hicstuff stores them in the metadata of the
# maps that it makes (see metator.metacool.map_enzymes).
ENZYMES = {"enzymes": ["DpnII", "HinfI"]}


@pytest.mark.parametrize("given", [None, "HinfI"], ids=["the enzymes of the map", "-e"])
def test_metator_scaffold_with_pairs_takes_the_enzymes_of_its_map(given, community, refine, tmp_path, run_cli, logged):
    """metator scaffolds MAP --pairs PAIRS without -e, from a map whose metadata
    gives the enzymes of the library, as hicstuff stores them: the contacts of
    the pairs are counted in their restriction fragments, as with -e, and the
    map of the scaffolds and the map of the run record them; the log says
    where they come from. -e wins over them, for the run: the map of the
    scaffolds keeps the key of the map, as it is."""
    metacool = _map(tmp_path / "contigs.metacool", community.metagenome, community.pairs, metadata=ENZYMES)
    out = tmp_path / "out"
    options = ["-e", given] if given else []
    run_cli("scaffolds", metacool, "-a", community.assembly, "--pairs", community.pairs, *options, "-o", out,
            "-T", tmp_path / "tmp")  # fmt: skip
    enzymes = given or "DpnII,HinfI"
    assert [call["mag"] for call in refine] == ["genome_1", "genome_2"]
    for call in refine:
        assert call["bins"].values.tolist() == _fragments(call["records"], enzymes, tmp_path).values.tolist()
    scaffolds = metacooler.MetaCooler(str(out / mtsc.SCAFFOLDS_DIR / f"contigs{mtsc.MAP_SUFFIX}"))
    assert scaffolds.metadata["metator"]["scaffolds"]["enzyme"] == enzymes
    assert scaffolds.metadata["enzymes"] == ["DpnII", "HinfI"]
    _, entry = _scaffolds(out / "contigs.metacool")
    assert (entry["contacts"], entry["enzyme"], entry["parameters"]["enzyme"]) == ("pairs", enzymes, enzymes)
    line = ("INFO", f"The enzymes of the library: DpnII,HinfI, from the metadata of {metacool}.")
    assert (line in logged()) == (given is None)


@pytest.mark.parametrize("enzymes", [["DpnII", "HinfI"], ["DpnII", "Dpn2"]], ids=["enzymes", "a name Biopython does not know"])
def test_metator_scaffold_without_pairs_leaves_the_enzymes_of_its_map(enzymes, community, refine, tmp_path, run_cli, logged):
    """Without --pairs, the contacts are those of the bins of the map, and the
    enzymes that its metadata gives go unused: nothing is refused, read or
    logged of them, and the map of the run and the map of the scaffolds keep
    them, as they are."""
    metacool = _map(tmp_path / "fine.metacool", community.metagenome, community.pairs, binsize=1_000,
                    metadata={"enzymes": enzymes})  # fmt: skip
    out = tmp_path / "out"
    run_cli("scaffolds", metacool, "-a", community.assembly, "-o", out, "-T", tmp_path / "tmp")
    assert [call["mag"] for call in refine] == ["genome_1", "genome_2"]
    _, entry = _scaffolds(out / "fine.metacool")
    assert (entry["contacts"], entry["enzyme"], entry["parameters"]["enzyme"]) == ("map", None, None)
    assert metacooler.MetaCooler(str(out / "fine.metacool")).metadata["enzymes"] == enzymes
    scaffolds = metacooler.MetaCooler(str(out / mtsc.SCAFFOLDS_DIR / f"fine{mtsc.MAP_SUFFIX}"))
    assert scaffolds.metadata["enzymes"] == enzymes
    assert not [message for _, message in logged() if "enzymes" in message]


def test_metator_scaffold_from_the_sequences_that_the_map_stores(community, refine, tmp_path, run_cli, logged):
    """Without -a, metator scaffolds reads the bases of the contigs that the map
    stores: its scaffolds are those of a run given the assembly, and so are the
    sequences that the map of the scaffolds stores; --no-sequences stores the
    md5 of each alone. A map that stores no bases is refused without -a, and
    an assembly of other bases than those whose md5s the map records with it,
    before any work."""
    stored = tmp_path / "fine.metacool"
    stored.write_bytes(community.fine_map.read_bytes())
    metacooler.write_sequences(str(stored), str(community.assembly))
    given = tmp_path / "given"
    run_cli("scaffolds", community.fine_map, "-a", community.assembly, "-o", given, "-T", tmp_path / "tmp")
    out = tmp_path / "out"
    run_cli("scaffolds", stored, "-o", out, "-T", tmp_path / "tmp")
    for mag in ("genome_1", "genome_2"):
        assert (out / mtsc.SCAFFOLDS_DIR / f"{mag}.fa").read_text() == (given / mtsc.SCAFFOLDS_DIR / f"{mag}.fa").read_text()
    name = f"fine{mtsc.MAP_SUFFIX}"
    expected = metacooler.MetaCooler(str(given / mtsc.SCAFFOLDS_DIR / name)).sequences.fetch()
    assert metacooler.MetaCooler(str(out / mtsc.SCAFFOLDS_DIR / name)).sequences.fetch() == expected
    # The map of the run keeps the sequences of its contigs.
    assert metacooler.MetaCooler(str(out / "fine.metacool")).sequences.has_bases
    md5 = tmp_path / "md5"
    run_cli("scaffolds", stored, "--no-sequences", "-o", md5, "-T", tmp_path / "tmp")
    sequences = metacooler.MetaCooler(str(md5 / mtsc.SCAFFOLDS_DIR / name)).sequences
    assert not sequences.has_bases
    assert sequences.contigs["md5"].tolist() == [hashlib.md5(bases.upper().encode()).hexdigest() for bases in expected.values()]
    calls = len(refine)
    # Refused: a map that stores no bases, without -a.
    with pytest.raises(mtmc.MetacoolError) as error:
        run_cli("scaffolds", community.fine_map, "-o", tmp_path / "none", "-T", tmp_path / "tmp")
    assert str(error.value) == (
        f"{community.fine_map} holds no sequences of its contigs: give the assembly that the map was made from (-a), or "
        f"store the sequences of its contigs in it first ({mtmc.ADD_SEQUENCES})."
    )
    # Refused: an assembly of other bases than those of the map.
    records = metacooler.MetaCooler(str(stored)).sequences.fetch()
    contig = next(iter(records))
    other = tmp_path / "other.fa"
    other.write_text("".join(f">{n}\n{bases[::-1] if n == contig else bases}\n" for n, bases in records.items()))
    with pytest.raises(mtmc.MetacoolError, match=r"1 of its contig\(s\) have other bases in it than those whose md5s"):
        run_cli("scaffolds", stored, "-a", other, "-o", tmp_path / "other", "-T", tmp_path / "tmp")
    assert len(refine) == calls
    assert not (tmp_path / "none" / mtsc.SCAFFOLDS_DIR).exists() and not (tmp_path / "other" / mtsc.SCAFFOLDS_DIR).exists()
    assert [level for level, message in logged() if "have other bases in it" in message] == ["ERROR"]


def test_metator_scaffold_replaces_its_scaffolds_with_force(community, refine, tmp_path, run_cli):
    """An earlier run's scaffolds/ is refused without -F, and replaced with
    it."""
    out = tmp_path / "out"
    earlier = out / mtsc.SCAFFOLDS_DIR / "earlier.fa"
    earlier.parent.mkdir(parents=True)
    earlier.write_text(">old\nA\n")
    with pytest.raises(ValueError):
        run_cli("scaffolds", community.fine_map, "-a", community.assembly, "-o", out, "-T", tmp_path / "tmp")
    assert earlier.exists() and not refine
    run_cli("scaffolds", community.fine_map, "-a", community.assembly, "-o", out, "-T", tmp_path / "tmp", "-F")
    assert not earlier.exists() and (out / mtsc.SCAFFOLDS_DIR / mtsc.SUMMARY_FILE).exists()


def test_metator_scaffold_in_place(community, refine, tmp_path, run_cli, logged):
    """--inplace stores the scaffolds in MAP itself, and so does a run whose
    output directory holds MAP; a run in place on a map that holds scaffolds
    warns, before any work, that it replaces them, and replaces them: the
    scaffolds, and the entry of the run."""
    metacool = tmp_path / "fine.metacool"
    metacool.write_bytes(community.fine_map.read_bytes())
    run_cli("scaffolds", metacool, "-a", community.assembly, "--inplace", "-o", tmp_path / "out", "-T", tmp_path / "tmp")
    assert sorted(path.name for path in (tmp_path / "out").iterdir()) == [mtsc.SCAFFOLDS_DIR]
    held, entry = _scaffolds(metacool)
    scaffolded = _map_order(metacool, "genome_1") + _map_order(metacool, "genome_2")
    assert sorted(held.contigs["contig"]) == sorted(scaffolded)
    assert entry["parameters"]["inplace"] is True
    assert not [message for level, message in logged() if level == "WARNING"]
    run_cli("scaffolds", metacool, "-a", community.assembly, "-o", tmp_path, "-T", tmp_path / "tmp")
    assert (
        "WARNING",
        f"{metacool} holds the scaffolds of its MAGs (metator scaffolds), which this run replaces, in place: give the "
        f"run another output directory with -o to write the map of this run to another file, and leave {metacool} as "
        "it is.",
    ) in logged()
    again, entry_again = _scaffolds(metacool)
    pd.testing.assert_frame_equal(again.pieces, held.pieces)
    pd.testing.assert_frame_equal(again.genomes, held.genomes)
    assert entry_again["parameters"]["inplace"] is False and entry_again["parameters"]["outdir"] == str(tmp_path)
    assert metacooler.validate(str(metacool)) is None


def test_the_scaffolds_of_another_tool(community, refine, tmp_path, run_cli, logged):
    """Scaffolds that another tool stored in the map (metacooler scaffolds add,
    from an AGP file, say) are not those of metator scaffolds: the map holds
    none of these (holds_scaffolds), and a run of metator scaffolds in place
    warns, before any work, that it replaces them, naming the tool (or
    "another tool", for scaffolds that name none), and replaces them."""
    metacool = tmp_path / "fine.metacool"
    metacool.write_bytes(community.fine_map.read_bytes())
    contig = _map_order(metacool, "genome_1")[0]
    metacooler.write_scaffolds(str(metacool), pd.DataFrame({"scaffold": ["s1"], "contig": [contig]}))
    assert mtmc.scaffolds_tool(metacooler.MetaCooler(str(metacool))) == "another tool"
    metacooler.write_scaffolds(str(metacool), pd.DataFrame({"scaffold": ["s1"], "contig": [contig]}), parameters={"tool": "yahs"})
    mc = metacooler.MetaCooler(str(metacool))
    assert mtmc.scaffolds_tool(mc) == "yahs" and not mtmc.holds_scaffolds(mc)
    run_cli("scaffolds", metacool, "-a", community.assembly, "-o", tmp_path, "-T", tmp_path / "tmp")
    assert (
        "WARNING",
        f"{metacool} holds the scaffolds of its MAGs (yahs), which this run replaces, in place: give the run another "
        f"output directory with -o to write the map of this run to another file, and leave {metacool} as it is.",
    ) in logged()
    held, _ = _scaffolds(metacool)
    assert held.parameters["tool"] == mtmc.SCAFFOLD_TOOL and "s1" not in set(held.pieces["scaffold"])
    assert mtmc.holds_scaffolds(metacooler.MetaCooler(str(metacool)))


def _of(pieces, *mags):
    """The rows of pieces (Scaffolds.pieces) of the scaffolds of mags."""
    held = pieces["scaffold"].str.startswith(tuple(f"{mag}_" for mag in mags))
    return pieces[held].reset_index(drop=True)


def test_the_runs_that_regroup_the_contigs_keep_the_scaffolds_of_the_mags_they_keep(community, refine, tmp_path, run_cli, logged):
    """The scaffolds of a MAG are of its contigs as they were: a run that
    regroups the contigs (a validation, here) keeps those of each MAG whose
    contigs it keeps together, and metacooler drops the others, and warns once
    the map is written, naming them and metator scaffolds to find them again;
    not when the run finds them again (scaffolds_follow). The scaffolds entry
    goes with the last of them."""
    metacool = tmp_path / "fine.metacool"
    metacool.write_bytes(community.fine_map.read_bytes())
    run_cli("scaffolds", metacool, "-a", community.assembly, "--inplace", "-o", tmp_path / "out", "-T", tmp_path / "tmp")
    held, entry = _scaffolds(metacool)
    names, of = mtmc.map_assignment(metacooler.MetaCooler(str(metacool)))
    same = {name: genome for name, genome in zip(names, of, strict=True) if genome != mtmc.UNBINNED_GENOME}
    # Into the same genomes: all kept, without a word.
    mtmc.write_map(str(metacool), str(metacool), clusters=mtmc.FinalClusters(same, None, {}), force=True)
    kept, kept_entry = _scaffolds(metacool)
    pd.testing.assert_frame_equal(kept.pieces, held.pieces)
    pd.testing.assert_frame_equal(kept.genomes, held.genomes)
    assert kept_entry == entry
    assert not [message for level, message in logged() if level == "WARNING"]
    # genome_1 without one of its contigs: the scaffolds of genome_2 and the
    # status of genome_3 kept, and the entry; those of genome_1 dropped.
    left = _map_order(metacool, "genome_1")[0]
    partial = mtmc.FinalClusters({name: genome for name, genome in same.items() if name != left}, None, {})
    written = tmp_path / "partial.metacool"
    mtmc.write_map(str(metacool), str(written), clusters=partial, force=True)
    part, part_entry = _scaffolds(written)
    pd.testing.assert_frame_equal(part.pieces, _of(held.pieces, "genome_2"))
    assert part.genomes["genome"].tolist() == ["genome_2", "genome_3"] and part_entry == entry
    dropped = (
        "Dropped the scaffolds of {} genome(s) whose contigs this edit changed: {}. Find them again with the tool that "
        f"found them ({mtmc.SCAFFOLD_TOOL})."
    )
    assert [message for level, message in logged() if level == "WARNING"] == [dropped.format(1, "genome_1")]
    # Into other genomes: all dropped, and the entry, from the map that the run
    # writes.
    other = mtmc.FinalClusters({names[0]: "metator_00001_00000"}, None, {})
    written = tmp_path / "other.metacool"
    mtmc.write_map(str(metacool), str(written), clusters=other, force=True)
    mc = metacooler.MetaCooler(str(written))
    assert mtmc.SCAFFOLD_ENTRY not in mc.metadata["metator"] and not mtmc.holds_scaffolds(mc)
    warnings = [message for level, message in logged() if level == "WARNING"]
    assert warnings[1:] == [dropped.format(3, "genome_1, genome_2, genome_3")]
    assert mtmc.holds_scaffolds(metacooler.MetaCooler(str(metacool)))
    # In place, by a run that finds them again: dropped, without a word.
    mtmc.write_map(str(metacool), str(metacool), clusters=other, force=True, scaffolds_follow=True)
    assert not mtmc.holds_scaffolds(metacooler.MetaCooler(str(metacool)))
    assert len([message for level, message in logged() if level == "WARNING"]) == 2


def test_an_edit_of_metacooler_drops_the_scaffolds_of_the_mags_it_changes(community, refine, tmp_path, run_cli, caplog):
    """metacooler reassign, which moves a contig into another genome, drops the
    scaffolds of the two MAGs whose contigs it changes, and names them, and
    metator scaffolds to find them again. It keeps the rest: the status of
    genome_3, which metator scaffolds skipped, and the scaffolds entry."""
    metacool = tmp_path / "fine.metacool"
    metacool.write_bytes(community.fine_map.read_bytes())
    run_cli("scaffolds", metacool, "-a", community.assembly, "--inplace", "-o", tmp_path / "out", "-T", tmp_path / "tmp")
    held, entry = _scaffolds(metacool)
    names, of = mtmc.map_assignment(metacooler.MetaCooler(str(metacool)))
    moved = dict(zip(names, of, strict=True))
    moved[_map_order(metacool, "genome_1")[0]] = "genome_2"
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        metacooler.reassign(str(metacool), moved, inplace=True, layout="keep")
    kept, kept_entry = _scaffolds(metacool)
    assert kept.pieces.empty and kept_entry == entry
    pd.testing.assert_frame_equal(kept.genomes, held.genomes.iloc[2:].reset_index(drop=True))
    assert mtmc.holds_scaffolds(metacooler.MetaCooler(str(metacool)))
    warnings = [record.getMessage() for record in caplog.records if record.levelno == logging.WARNING]
    assert (
        "Dropped the scaffolds of 2 genome(s) whose contigs this edit changed: genome_1, genome_2. Find them again "
        f"with the tool that found them ({mtmc.SCAFFOLD_TOOL})."
    ) in warnings


def test_a_map_of_no_mag_holds_the_entry_of_its_scaffolds(community, refine, tmp_path, run_cli, caplog):
    """metator scaffolds on a map of no MAG stores scaffolds of none and its
    entry: the map holds its scaffolds, none, while it has no MAG. Once an
    edit of metacooler makes one, metacooler drops them, and the entry is that
    of the map as it was."""
    metacool = _map(tmp_path / "m.metacool", community.metagenome, community.pairs, binsize=1_000, genomes=False)
    run_cli("scaffolds", metacool, "-a", community.assembly, "--inplace", "-o", tmp_path / "out", "-T", tmp_path / "tmp")
    held, entry = _scaffolds(metacool)
    assert held.pieces.empty and held.genomes.empty and entry is not None and not refine
    assert mtmc.holds_scaffolds(metacooler.MetaCooler(str(metacool)))
    names, of = mtmc.map_assignment(metacooler.MetaCooler(str(metacool)))
    moved = dict(zip(names, of, strict=True))
    moved[names[0]] = "genome_1"
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        metacooler.reassign(str(metacool), moved, inplace=True, layout="keep")
    mc = metacooler.MetaCooler(str(metacool))
    assert mtmc.SCAFFOLD_ENTRY in mc.metadata["metator"] and not mtmc.holds_scaffolds(mc)
    assert any(
        record.getMessage().startswith("Dropped the scaffolds of the genomes, which held none") for record in caplog.records
    )


def test_write_map_stores_the_scaffolds_alone(community, refine, tmp_path, run_cli):
    """write_map stores the scaffolds of metator scaffolds alone; those of a run
    that scaffolds no MAG, none, in place of the scaffolds of an earlier
    run."""
    nothing = mtsc.Scaffolded(pd.DataFrame(columns=["MAG", "status", "reason"]), LAYOUT.iloc[:0], [], {"junction": "N"})
    empty = mtsc.map_scaffolds(nothing, {"version": __version__})
    metacool = tmp_path / "fine.metacool"
    metacool.write_bytes(community.fine_map.read_bytes())
    with pytest.raises(ValueError, match="write_map stores the scaffolds of the MAGs of metator scaffolds alone"):
        mtmc.write_map(str(metacool), str(metacool), scaffolds=empty, markers=mtmc.Markers(*[pd.DataFrame()] * 3, {}), force=True)
    run_cli("scaffolds", metacool, "-a", community.assembly, "--inplace", "-o", tmp_path / "out", "-T", tmp_path / "tmp")
    mtmc.write_map(str(metacool), str(metacool), scaffolds=empty, force=True)
    held, entry = _scaffolds(metacool)
    assert held.pieces.empty and held.genomes.empty and entry == {"version": __version__}


@pytest.mark.parametrize("case", ["one bin per contig", "a map as --pairs", "pairs as the map", "no instaGRAAL"])
def test_metator_scaffold_refused_before_any_work(case, community, refine, tmp_path, monkeypatch, run_cli, logged):
    """What the step would refuse, refused before any work, the reason logged as
    an error: a map of one bin per contig without --pairs, a --pairs that is
    not pairs files (a map), a MAP that is no map (pairs, as 1.x's scaffold
    took them), and a run without instaGRAAL's refine."""
    arguments = [community.fine_map]
    if case == "one bin per contig":
        arguments = [community.contig_map]
        message = f"{community.contig_map} has one bin per contig (or bins wider than 5,000 bp), which tells nothing"
    elif case == "pairs as the map":
        arguments = [community.pairs]
        message = (
            f"{community.pairs} is not a .metacool contact map: give the map of the clusters of the run as the first "
            "argument of scaffolds, and its pairs files with --pairs."
        )
    elif case == "a map as --pairs":
        arguments = [community.contig_map, "--pairs", community.fine_map]
        message = f"--pairs takes the pairs files of the run, and {community.fine_map} is a map: give its pairs files"
    else:
        monkeypatch.setattr("metator.scaffold.has_refine", lambda: False)
        message = "The step scaffolds needs instaGRAAL's refine"
    out = tmp_path / "out"
    with pytest.raises(mtmc.MetacoolError):
        run_cli("scaffolds", *arguments, "-a", community.assembly, "-o", out, "-T", tmp_path / "tmp")
    assert not refine and not out.exists() and not (tmp_path / "tmp").exists()
    errors = [text for level, text in logged() if level == "ERROR"]
    assert len(errors) == 1 and errors[0].startswith(message)


@pytest.mark.parametrize("case", ["without --pairs", "an enzyme that Biopython does not know"])
def test_metator_scaffold_refuses_an_enzyme_without_pairs_or_unknown(case, community, refine, tmp_path, run_cli):
    """-e/--enzyme counts the contacts of --pairs in restriction fragments:
    without --pairs, or with an enzyme that Biopython does not know, it is a
    usage error, before anything is made."""
    if case == "without --pairs":
        arguments = [community.fine_map, "-e", "DpnII"]
        message = (
            "--enzyme counts the contacts of the pairs files of --pairs in the restriction fragments of the contigs, "
            "and no --pairs is given: give them, or leave out --enzyme to read the contacts of the bins of the map."
        )
    else:
        arguments = [community.contig_map, "--pairs", community.pairs, "-e", "DpnII,DpnIII"]
        message = (
            "Biopython knows no restriction enzyme named 'DpnIII': give the enzymes of the library as Biopython names "
            "them, separated by commas, such as DpnII or DpnII,HinfI."
        )
    result = run_cli(
        "scaffolds", *arguments, "-a", community.assembly, "-o", tmp_path / "out", "-T", tmp_path / "tmp", exit_code=2
    )
    assert squeezed(f"Invalid value for '-e' / '--enzyme': {message}") in squeezed(result.output)
    assert not refine and not (tmp_path / "out").exists() and not (tmp_path / "tmp").exists()


@pytest.mark.parametrize("junctions", ["N N", "NNN>", "NNNÑ"])
def test_metator_scaffold_refuses_a_junction_that_is_not_a_sequence(junctions, community, refine, tmp_path, run_cli):
    """A junction of anything but letters, written in the FASTA files of the
    scaffolds, is a usage error; an empty one joins the contigs end to end."""
    result = run_cli(
        "scaffolds", community.fine_map, "-a", community.assembly, "-j", junctions, "-o", tmp_path / "out", exit_code=2
    )
    assert "Invalid value for '-j' / '--junctions'" in result.output and "is not a sequence: give letters only" in result.output
    assert not (tmp_path / "out").exists()
    run_cli("scaffolds", community.fine_map, "-a", community.assembly, "-j", "", "-o", tmp_path / "out", "-T", tmp_path / "tmp")
    assert [call["junction"] for call in refine] == ["", ""]


# ---------------------------------------------------------------------------
# metator pipeline, its step scaffolds
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("inputs", "enzyme", "given"), [("pairs", "DpnII", []), ("bam", None, ["--scaffold"])], ids=["pairs", "bam"]
)
def test_pipeline_with_scaffold_from_pairs_or_bam_files(
    inputs, enzyme, given, metagenome, metagenome_inputs, refine, tmp_path, monkeypatch, run_cli
):
    """pipeline from the pairs files or the BAM files of a run (one library
    here), which can scaffold, by default (from pairs here) as with --scaffold
    (from BAM files): its step scaffolds, before export, gives refine the
    contacts of each MAG of the map of its clusters from the pairs of the run
    (those that it writes from the BAM files, in its temporary directory), in
    the restriction fragments of its contigs with the enzymes of the run (-e),
    or else in bins of BINSIZE along them, and writes its scaffolds in
    scaffolds/ of the output directory, one row per MAG in their table."""
    import random

    monkeypatch.setattr("metator.validation.micomplete_quality", synthetic.fake_micomplete(metagenome))
    if inputs == "pairs":
        arguments = [metagenome_inputs["pairs"]]
    else:
        arguments = [tmp_path / "L1.bam"]
        alignments.both_mates(arguments[0], metagenome.pairs, {contig.name: contig.length for contig in metagenome.contigs})
    out = tmp_path / "out"
    random.seed(0)
    if enzyme is not None:
        arguments += ["-e", enzyme]
    run_cli("pipeline", *arguments, "-a", metagenome_inputs["assembly"], "-d", metagenome_inputs["depth"],
            "-s", "50000", "-i", "10", "-j", "5", "-p", "sample", "--no-markers", *given, "-o", out,
            "-T", tmp_path / "tmp")  # fmt: skip
    metacool = out / "sample.metacool"
    mags = mto.map_mags(mtmc.open_map(str(metacool)))
    table = pd.read_csv(out / mtsc.SCAFFOLDS_DIR / mtsc.SUMMARY_FILE, sep="\t", keep_default_na=False)
    assert table["MAG"].tolist() == mags and refine
    assert [call["mag"] for call in refine] == table["MAG"][table["status"] == mtsc.SCAFFOLDED].tolist()
    contigs = {contig.name: contig.length for contig in metagenome.contigs}
    for call in refine:
        order = _map_order(metacool, call["mag"])
        assert call["chroms"] == order
        if enzyme is None:
            assert call["bins"].equals(mtsc.tiled_bins(pd.Series({name: contigs[name] for name in order})))
        else:
            assert call["bins"].values.tolist() == _fragments(call["records"], enzyme, tmp_path).values.tolist()
        within = metagenome.pairs["chr1"].isin(order) & metagenome.pairs["chr2"].isin(order)
        assert call["contacts"] == int(within.sum())
    (log,) = logs(out, "pipeline")
    steps = re.findall(r" :: INFO :: \[([0-9])/([0-9])\] ([a-z]+): ", log.read_text())
    assert [name for *_, name in steps] == ["map", "network", "partition", "validation", "dendrogram", "scaffolds", "export"]
    assert not (tmp_path / "tmp").exists()
    # The map of the scaffolds: the genomes of the map, every pair of the run,
    # and the dendrograms, as the map has them.
    scaffolds = metacooler.MetaCooler(str(out / mtsc.SCAFFOLDS_DIR / f"sample{mtsc.MAP_SUFFIX}"))
    clusters = mtmc.open_map(str(metacool))
    assert scaffolds.genomes["name"].astype(str).tolist() == clusters.genomes["name"].astype(str).tolist()
    assert scaffolds.info["sum"] == clusters.info["sum"] == len(metagenome.pairs)
    assert {tree.level for tree in scaffolds.dendrograms} == {"genome", "contig"}
    assert scaffolds.metadata["metator"]["scaffolds"]["enzyme"] == enzyme
    # The map of the clusters stores the scaffolds, last of the run: where each
    # contig of a scaffolded MAG is in them, the status of each MAG, and the
    # run.
    held, entry = _scaffolds(metacool)
    places = held.contigs.set_index("contig")
    for call in refine:
        order = _map_order(metacool, call["mag"])
        assert places.loc[order, "rank"].tolist() == list(range(1, len(order) + 1))
    assert held.genomes["genome"].tolist() == mags
    assert held.genomes["status"].tolist() == table["status"].tolist()
    assert (entry["contacts"], entry["enzyme"], entry["command"]) == ("pairs", enzyme, entry["command"])
    assert entry["command"].startswith("metator pipeline ") and entry["parameters"]["scaffold"] is bool(given)
    # Its report, written last: the step scaffolds, last of the steps of the
    # map, and the scaffolds of the MAGs, as their table counts them.
    sections, _ = mtr.read_txt(out / mtr.report_files("sample")[0])
    assert sections["run"]["steps"].split(",")[-1] == "scaffolds" and sections["run"]["scaffold_contacts"] == "pairs"
    assert sections["commands"]["scaffolds"] == entry["command"]
    done = table[table["status"] == mtsc.SCAFFOLDED]
    counted = {"mags_scaffolded": len(done), "scaffolded_contigs": done["contigs"].sum(),
               "scaffolds": pd.to_numeric(done["scaffolds"]).sum(), "circular_scaffolds": pd.to_numeric(done["circular"]).sum()}  # fmt: skip
    assert {key: sections["scaffolds"][key] for key in counted} == {key: str(int(value)) for key, value in counted.items()}
