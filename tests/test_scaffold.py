# Tests of the step scaffold (metator.scaffold, metator scaffold): the contacts
# of the MAGs that refine reads, from the map or from the pairs of the run, in
# bins of 5 kb or in the restriction fragments of the enzymes of the library;
# their scaffolds, as refine writes them, named after the MAGs; the MAGs it
# skips or that refine stops on, and why; and what it refuses. Most of them run
# a stand-in for instaGRAAL's refine (fake_refine), as instaGRAAL installs on
# Python 3.10 to 3.12 only; where it is installed, test_refine_joins_neighbours
# runs instaGRAAL's own, and the restriction fragments and their contacts are
# held to those of instagraal-pre.

import contextlib
import io
import itertools
import os
import re
from pathlib import Path
from types import SimpleNamespace

import cooler
import metacooler
import pandas as pd
import pytest

import metator.metacool as mtmc
import metator.outputs as mto
import metator.scaffold as mtsc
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


def _map(path, metagenome, pairs, binsize=None, genomes=True):
    """The map of the clusters of a run on the community, its genomes those of
    the community (genomes; else every contig in __unbinned__): one bin per
    contig (binsize None), as metator pipeline makes it from pairs or BAM
    files, or bins of binsize along the contigs, as hicstuff pipeline -M
    metacool --binning makes it."""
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


def fake_refine(calls, errors=None, circular=()):
    """A stand-in for metator.scaffold.run_refine, instaGRAAL's refine: records
    what it is given (calls), its contact map read; stops on the MAGs of errors
    (MAG -> the exception it raises); else writes the files of refine, as
    refine names them: the first two contigs of the MAG joined in a scaffold,
    as they are in its FASTA file, by the junction, and each other contig a
    scaffold of its own; the first scaffold circular for the MAGs of
    circular."""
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
        records = list(synthetic.read_fasta(fasta).items())
        layout = [records[:2], *([record] for record in records[2:])]
        names = [f"{mtsc.REFINED_PREFIX}{number}" for number in range(1, len(layout) + 1)]
        os.makedirs(outdir)
        with open(os.path.join(outdir, "refined_genome.fa"), "w") as handle:
            for name, contigs in zip(names, layout, strict=True):
                handle.write(f">{name}\n{junction.join(seq for _, seq in contigs)}\n")
        with open(os.path.join(outdir, "refined_info_frags.txt"), "w") as handle:
            for name, contigs in zip(names, layout, strict=True):
                handle.write(f">{name}\ninit_contig\tid_frag\torientation\tstart\tend\n")
                handle.writelines(f"{contig}\t{i}\t1\t0\t{len(seq)}\n" for i, (contig, seq) in enumerate(contigs))
        with open(os.path.join(outdir, "junctions.tsv"), "w") as handle:
            handle.write("layout\tscaffold\tend_a\tend_b\tscore\tobs_exp\tcontacts\tstatus\n")
            if len(records) > 1:
                handle.write(f"refined\t{names[0]}\t{records[0][0]}:R\t{records[1][0]}:L\t100.00\t1.000\t10\tjoined\n")
        with open(os.path.join(outdir, "refine_report.txt"), "w") as handle:
            handle.write(f"instagraal-refine (a stand-in)\nRefined: {len(records) > 1:d} joins, {len(names)} scaffolds\n")
            handle.writelines(f"  {name}\n" for name in names)
        return {"scaffolds": len(names), "circular": names[:1] if mag in circular else []}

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
    assert str(refusal.value) == f"The step scaffold needs instaGRAAL's refine, and {installed}: {mtsc.INSTALL}."
    assert 'pip install "metator[scaffold]"' in str(refusal.value)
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
    table of the MAGs says so, and what refine made of the others."""
    out, tmp = tmp_path / "out" / "scaffolds", tmp_path / "tmp"
    table = mtsc.scaffold(str(community.fine_map), str(community.assembly), str(out), str(tmp))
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
    # The files of each MAG scaffolded, and the table, nothing else.
    written = sorted(path.name for path in out.iterdir())
    assert written == sorted(
        [mtsc.SUMMARY_FILE, *(f"{mag}{suffix}" for mag in ("genome_1", "genome_2") for suffix in mtsc.REFINE_FILES.values())]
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
    messages = logged()
    assert ("INFO", "Scaffolding the 2 MAG(s) with instaGRAAL's refine, as its CPU mode runs it.") in messages
    assert ("INFO", f"The contacts of the 2 MAG(s) to scaffold, from the bins of {community.fine_map}.") in messages
    assert ("INFO", f"1 MAG(s) skipped, {SKIPPED_SHORT}: genome_3.") in messages
    assert messages[-1] == ("INFO", f"The scaffolds of 2 of the 3 MAG(s) of {community.fine_map}, and their table: {out}")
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
    )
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
    table = mtsc.scaffold(str(community.fine_map), str(community.assembly), str(tmp_path / "out"), str(tmp_path / "tmp"))
    assert [call["mag"] for call in refine] == ["genome_2"]
    assert table["status"].tolist() == [mtsc.SKIPPED, mtsc.SCAFFOLDED, mtsc.SKIPPED]
    assert table["reason"].tolist() == [many, "", SKIPPED_SHORT]
    assert ("INFO", f"1 MAG(s) skipped, {many}: genome_1.") in logged()
    monkeypatch.setattr("metator.scaffold.MAX_CONTIGS", 0)
    out = tmp_path / "none"
    table = mtsc.scaffold(str(community.fine_map), str(community.assembly), str(out), str(tmp_path / "tmp2"))
    assert len(refine) == 1 and (table["status"] == mtsc.SKIPPED).all()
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
    table = mtsc.scaffold(str(community.fine_map), str(community.assembly), str(out), str(tmp_path / "tmp"))
    assert [call["mag"] for call in calls] == ["genome_1", "genome_2"]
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
    table = mtsc.scaffold(str(path), str(community.assembly), str(tmp_path / "out"), str(tmp_path / "tmp"))
    assert table.empty and not refine
    assert (tmp_path / "out" / mtsc.SUMMARY_FILE).read_text() == "\t".join(mtsc.SUMMARY_COLUMNS) + "\n"


def test_scaffold_without_instagraal(community, tmp_path, monkeypatch):
    """Without instaGRAAL's refine, the step is refused before anything is
    written."""
    monkeypatch.setattr("metator.scaffold.has_refine", lambda: False)
    with pytest.raises(mtsc.ScaffoldError, match="needs instaGRAAL's refine"):
        mtsc.scaffold(str(community.fine_map), str(community.assembly), str(tmp_path / "out"), str(tmp_path / "tmp"))
    assert not (tmp_path / "out").exists()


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
    table = mtsc.scaffold(str(metacool), str(community.assembly), str(out), str(tmp_path / "tmp"), pairs=pairs, enzyme=enzyme)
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


# ---------------------------------------------------------------------------
# metator scaffold
# ---------------------------------------------------------------------------


def test_metator_scaffold(community, refine, tmp_path, run_cli):
    """metator scaffold MAP -a ASSEMBLY -o DIR writes the scaffolds of the MAGs
    of the map in DIR/scaffolds, with their table, and no log file; its
    temporary directory is removed."""
    out = tmp_path / "out"
    run_cli("scaffold", community.fine_map, "-a", community.assembly, "-o", out, "-T", tmp_path / "tmp")
    assert sorted(path.name for path in out.iterdir()) == [mtsc.SCAFFOLDS_DIR]
    table = pd.read_csv(out / mtsc.SCAFFOLDS_DIR / mtsc.SUMMARY_FILE, sep="\t")
    assert table["status"].tolist() == [mtsc.SCAFFOLDED, mtsc.SCAFFOLDED, mtsc.SKIPPED]
    assert [call["junction"] for call in refine] == [mtsc.JUNCTION] * 2
    assert not logs(out) and not (tmp_path / "tmp").exists()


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
    run_cli("scaffold", community.contig_map, "-a", community.assembly, "--pairs", tmp_path / "pairs" / "L*.pairs",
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


def test_metator_scaffold_replaces_its_scaffolds_with_force(community, refine, tmp_path, run_cli):
    """An earlier run's scaffolds/ is refused without -F, and replaced with
    it."""
    out = tmp_path / "out"
    earlier = out / mtsc.SCAFFOLDS_DIR / "earlier.fa"
    earlier.parent.mkdir(parents=True)
    earlier.write_text(">old\nA\n")
    with pytest.raises(ValueError):
        run_cli("scaffold", community.fine_map, "-a", community.assembly, "-o", out, "-T", tmp_path / "tmp")
    assert earlier.exists() and not refine
    run_cli("scaffold", community.fine_map, "-a", community.assembly, "-o", out, "-T", tmp_path / "tmp", "-F")
    assert not earlier.exists() and (out / mtsc.SCAFFOLDS_DIR / mtsc.SUMMARY_FILE).exists()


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
            "argument of scaffold, and its pairs files with --pairs."
        )
    elif case == "a map as --pairs":
        arguments = [community.contig_map, "--pairs", community.fine_map]
        message = f"--pairs takes the pairs files of the run, and {community.fine_map} is a map: give its pairs files"
    else:
        monkeypatch.setattr("metator.scaffold.has_refine", lambda: False)
        message = "The step scaffold needs instaGRAAL's refine"
    out = tmp_path / "out"
    with pytest.raises(mtmc.MetacoolError):
        run_cli("scaffold", *arguments, "-a", community.assembly, "-o", out, "-T", tmp_path / "tmp")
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
        "scaffold", *arguments, "-a", community.assembly, "-o", tmp_path / "out", "-T", tmp_path / "tmp", exit_code=2
    )
    assert squeezed(f"Invalid value for '-e' / '--enzyme': {message}") in squeezed(result.output)
    assert not refine and not (tmp_path / "out").exists() and not (tmp_path / "tmp").exists()


@pytest.mark.parametrize("junctions", ["N N", "NNN>", "NNNÑ"])
def test_metator_scaffold_refuses_a_junction_that_is_not_a_sequence(junctions, community, refine, tmp_path, run_cli):
    """A junction of anything but letters, written in the FASTA files of the
    scaffolds, is a usage error; an empty one joins the contigs end to end."""
    result = run_cli(
        "scaffold", community.fine_map, "-a", community.assembly, "-j", junctions, "-o", tmp_path / "out", exit_code=2
    )
    assert "Invalid value for '-j' / '--junctions'" in result.output and "is not a sequence: give letters only" in result.output
    assert not (tmp_path / "out").exists()
    run_cli("scaffold", community.fine_map, "-a", community.assembly, "-j", "", "-o", tmp_path / "out", "-T", tmp_path / "tmp")
    assert [call["junction"] for call in refine] == ["", ""]


# ---------------------------------------------------------------------------
# metator pipeline --scaffold
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(("inputs", "enzyme"), [("pairs", "DpnII"), ("bam", None)])
def test_pipeline_with_scaffold_from_pairs_or_bam_files(
    inputs, enzyme, metagenome, metagenome_inputs, refine, tmp_path, monkeypatch, run_cli
):
    """pipeline --scaffold from the pairs files or the BAM files of a run (one
    library here): its step scaffold, before export, gives refine the contacts
    of each MAG of the map of its clusters from the pairs of the run (those
    that it writes from the BAM files, in its temporary directory), in the
    restriction fragments of its contigs with the enzymes of the run (-e), or
    else in bins of BINSIZE along them, and writes its scaffolds in scaffolds/
    of the output directory, one row per MAG in their table."""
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
            "-s", "50000", "-i", "10", "-j", "5", "-p", "sample", "--no-markers", "--scaffold", "-o", out,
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
    assert [name for *_, name in steps] == ["map", "network", "partition", "validation", "dendrogram", "scaffold", "export"]
    assert not (tmp_path / "tmp").exists()
