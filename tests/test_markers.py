# Tests of metator markers: the marker genes of the contigs of a map, found as
# miComplete finds those of a bin, stored in the /markers group of the map,
# and the four numbers of miComplete that metacooler computes again from them.
# miComplete itself, run as metaTOR runs it (python -m metator._micomplete,
# with pyrodigal and pyhmmer), is the oracle: on the bins of
# tests_data/micomplete, and on the genomes of a small map made of their
# contigs, written in the order of the map as metaTOR writes the FASTA file of
# a genome.

import itertools
import json
import math
import shutil
import subprocess
import sys
from pathlib import Path

import metacooler
import numpy as np
import pandas as pd
import pytest
from Bio import SeqIO

import metator.clusters as mtcl
import metator.markers as mtmk
import metator.metacool as mtmc
import metator.validation as mtv
from metator.version import __version__
from tests.hdf5 import walk
from tests.logs import logs

BINS = Path(__file__).resolve().parents[1] / "tests_data" / "micomplete"

# pyrodigal warns that a bin under 100 kb is short to train on, as prodigal
# does; contig_markers silences it, not group_markers, which the tests call.
pytestmark = pytest.mark.filterwarnings("ignore:sequence should be at least:UserWarning")

#: Two contigs of metator_00002_00000, 110 kb: miComplete sees a hit of
#: Cons_hypoth95 on Contig_413455 and drops it (its best domain is too weak),
#: and no other protein of the bin is one: the marker counts in the weighted
#: completeness of the bin, not in its completeness.
DROPPED = ("Contig_352019", "Contig_413455")

#: The genomes of the map of the tests (see marker_map): two bins of
#: tests_data, which pyrodigal trains on (38 and 37 kb); binC, two contigs of
#: metator_00009_00000 too short to train on (2 kb); and three of its contigs
#: in no genome. A contig of each of the last two holds a marker of Arch131.
MAP_GENOMES = {"binA": "metator_00063_00000", "binB": "metator_00082_00000"}
SMALL = ("Contig_23233", "Contig_241358")
UNBINNED = ("Contig_535749", "Contig_5196", "Contig_490599")


def _records(name):
    """The records of a bin of tests_data/micomplete."""
    return list(SeqIO.parse(BINS / f"{name}.fa", "fasta"))


def _write(records, path):
    SeqIO.write(records, path, "fasta")
    return path


def _first_contigs(length):
    """The first contigs of metator_00009_00000, as long as they total less than
    length bp (as tests/test_micomplete_shim.py makes them)."""
    contigs, total = [], 0
    for record in _records("metator_00009_00000"):
        if total + len(record) >= length:
            break
        contigs.append(record)
        total += len(record)
    return contigs


def _micomplete(fastas, directory):
    """miComplete's results on the FASTA files fastas, run as metaTOR runs it, with
    both marker sets: by set, then Markers (metaTOR's merge of the two, see
    metator.validation.merge_micomplete), a table of the rows of miComplete by
    bin name."""
    seq_tab = directory / "seq.tab"
    seq_tab.write_text("".join(f"{fasta}\tfna\n" for fasta in fastas))
    tables = {}
    for name in mtmk.MARKER_SETS:
        outfile = directory / f"{name}.tsv"
        cmd = [sys.executable, "-m", "metator._micomplete", str(seq_tab), "--hmms", name, "--weights", name,
               "--threads", "2", "--outfile", str(outfile)]  # fmt: skip
        subprocess.run(cmd, cwd=directory, check=True)
        tables[name] = pd.read_csv(outfile, sep="\t", comment="#", index_col=0)
    merged = directory / "merged.tsv"
    mtv.merge_micomplete(str(directory / "Bact105.tsv"), str(directory / "Arch131.tsv"), str(merged))
    tables["Markers"] = pd.read_csv(merged, sep="\t", comment="#", index_col=0)
    return tables


def marker_map(directory, contig_ordering="genome-then-length"):
    """A map of the contigs of tests_data/micomplete (one bin per contig), with its
    assembly: the genomes of MAP_GENOMES, each of the contigs of its bin;
    binC, the contigs SMALL (under 20 kb); and the contigs UNBINNED in no
    genome. The contigs of a genome come longest first, as in a map that
    metaTOR writes; with contig_ordering fasta, in the order of the FASTA file
    of their bin. Returns the map and the assembly."""
    genome_of, records = {}, []
    for genome, name in MAP_GENOMES.items():
        for record in _records(name):
            genome_of[record.id] = genome
            records.append(record)
    others = {record.id: record for record in _records("metator_00009_00000")}
    for genome, names in [("binC", SMALL), ("ND", UNBINNED)]:
        for name in names:
            genome_of[name] = genome
            records.append(others[name])
    # The assembly in another order than the map's.
    assembly = _write(records[::-1], directory / "assembly.fa")
    names = [record.id for record in records]
    pairs = directory / "contigs.pairs"
    # The order of the contigs, in the header, for contig_ordering fasta.
    sizes = "".join(f"#chromsize: {record.id} {len(record)}\n" for record in records) if contig_ordering == "fasta" else ""
    pairs.write_text(
        "## pairs format v1.0\n"
        + sizes
        + "".join(f"r{i}\t{first}\t10\t{second}\t20\t+\t-\n" for i, (first, second) in enumerate(itertools.pairwise(names)))
    )
    path = directory / "contigs.metacool"
    bins = pd.DataFrame({"chrom": names, "start": 0, "end": [len(record) for record in records]})
    metacooler.from_pairs(
        str(path),
        pairs=str(pairs),
        bins=bins,
        contig_genome_map=genome_of,
        contig_ordering=contig_ordering,
        ps=False,
        keep_partial=False,
    )
    pairs.unlink()
    return path, assembly


@pytest.fixture(scope="module")
def oracle(tmp_path_factory):
    """The bins checked against miComplete, the map of the tests (see marker_map)
    and miComplete's results on them all (see _micomplete): the bins of
    tests_data/micomplete; dropped, the two contigs of DROPPED; too_short and
    just_enough, the first contigs of metator_00009_00000 under 15 and 20 kb
    (prodigal trains on the second, its contigs joined with linkers); and the
    genomes binA and binB of the map, written in the order of the map, as
    metacooler sequences export --split writes the FASTA file of a genome."""
    directory = tmp_path_factory.mktemp("markers_oracle")
    fastas = {path.stem: path for path in sorted(BINS.glob("*.fa"))}
    records = {record.id: record for record in _records("metator_00002_00000") if record.id in DROPPED}
    fastas["dropped"] = _write([records[name] for name in DROPPED], directory / "dropped.fa")
    fastas["too_short"] = _write(_first_contigs(15_000), directory / "too_short.fa")
    fastas["just_enough"] = _write(_first_contigs(20_000), directory / "just_enough.fa")
    metacool, assembly = marker_map(directory)
    genomes = directory / "genomes"
    metacooler.export_sequences(str(metacool), str(genomes), genomes=list(MAP_GENOMES), split=True, fasta=str(assembly))
    fastas.update({name: genomes / f"{name}.fa" for name in MAP_GENOMES})
    return {"fastas": fastas, "map": metacool, "assembly": assembly, "micomplete": _micomplete(list(fastas.values()), directory)}


def _contigs(fasta):
    """The name and the sequence of each record of a FASTA file, in order, as
    metaTOR's miComplete reads them."""
    return [(record.id, bytes(record.seq)) for record in SeqIO.parse(fasta, "fasta")]


def _row(table, name):
    """The four numbers of miComplete in its row of a bin (Completeness...)."""
    row = table.loc[name]
    return tuple(float(row[column]) for column in ("Completeness", "Redundancy", "Weighted completeness", "Weighted redundancy"))


def _numbers(row):
    """The four numbers of a row of metacooler's statistics (completeness...)."""
    return tuple(float(row[column]) for column in ("completeness", "redundancy", "weighted_completeness", "weighted_redundancy"))


def _quality(markers, sets=mtmk.MARKER_SETS):
    """The quality that metacooler computes of a group of contigs from their
    markers (by set, the markers of each contig, see
    metator.markers.GroupMarkers), in the marker sets sets, as it computes that
    of a genome from the /markers group of a map (see
    metacooler.stats.marker_quality): the set kept (the higher weighted
    completeness, the first set on a tie), as metaTOR names its kingdom, and
    the four numbers in it."""
    from metacooler.stats import marker_quality

    contigs = list(dict.fromkeys(contig for name in sets for contig in markers.get(name, {})))
    table = mtmk.marker_sets(sets)
    marker_id = {(name, marker): index for index, (name, marker) in enumerate(zip(table["set"], table["marker"], strict=True))}
    rows = [
        (contigs.index(contig), marker_id[(name, marker)], count)
        for name in sets
        for contig, counts in markers.get(name, {}).items()
        for marker, count in counts.items()
    ]
    hits = pd.DataFrame(rows, columns=["contig_id", "marker_id", "count"])
    group = np.zeros(len(contigs), dtype=np.int64)
    marker_set = table["set"].map(list(sets).index).to_numpy()
    quality = marker_quality(
        group, np.arange(len(contigs)), 1, hits, marker_set, table["weight"], list(sets), max(len(contigs), 1)
    )
    row = quality.iloc[0]
    return mtmk.KINGDOMS[row["marker_set"]], _numbers(row)


# The markers of a bin, summed over its contigs, give the numbers of miComplete.


@pytest.mark.parametrize("name", ["metator_00002_00000", "metator_00009_00000", "metator_00063_00000",
                                  "metator_00082_00000", "dropped", "too_short", "just_enough"])  # fmt: skip
def test_the_markers_of_a_bin_give_the_numbers_of_micomplete(name, oracle):
    """The markers of each contig of a bin, found as miComplete finds those of the
    bin (trained on its contigs, in the order of its FASTA file, the E-values
    counted over its proteins), summed by metacooler as it sums those of a
    genome of a map, give the four numbers that miComplete gives the bin, in
    each marker set, and the set that metaTOR keeps; and as many proteins as
    miComplete finds (none in too_short)."""
    found = mtmk.group_markers(_contigs(oracle["fastas"][name]))
    tables = oracle["micomplete"]
    for markers in mtmk.MARKER_SETS:
        assert _quality(found.markers, [markers])[1] == _row(tables[markers], name), markers
    assert _quality(found.markers) == (tables["Markers"].loc[name, "Markers"], _row(tables["Markers"], name))
    assert (found.proteins or 0) == tables["Bact105"].loc[name, "CDs"] == sum(found.genes.values())


def test_a_marker_seen_and_dropped_counts_in_the_weighted_completeness(oracle):
    """In dropped, miComplete sees Cons_hypoth95 (a hit in the table of hmmsearch)
    but drops it: the marker counts in its weighted completeness, as miComplete
    counts the markers that it sees, but not in its completeness. The contig
    holds it with a count of 0, as the /markers group of a map stores it."""
    found = mtmk.group_markers(_contigs(oracle["fastas"]["dropped"]), sets=["Bact105"])
    by_contig = found.markers["Bact105"]
    assert by_contig["Contig_413455"]["Cons_hypoth95"] == 0
    _, seen = _quality(found.markers, ["Bact105"])
    present = {contig: {marker: n for marker, n in counts.items() if n} for contig, counts in by_contig.items()}
    _, without = _quality({"Bact105": present}, ["Bact105"])
    marker_set = mtmk.marker_set("Bact105")
    weight = dict(zip(marker_set.markers, marker_set.weights, strict=True))["Cons_hypoth95"]
    assert seen[:2] == without[:2] and seen[2] == pytest.approx(without[2] + weight, abs=1e-4)
    assert seen == _row(oracle["micomplete"]["Bact105"], "dropped")


def test_read_hits_as_micomplete():
    """The hits of a table of hmmsearch, as miComplete reads them: the numbers as
    the table writes them, a hit dropped when its score times the bias cutoff
    is no more than its bias (at equality too), or its best domain's E-value
    exceeds that of the protein by more than the domain cutoff; the header
    names no marker, and a line "#" (hmmsearch's footer) ends the table."""
    header = (
        "#                                                               --- full sequence ---- --- best 1 domain ----\n"
        "# target name        accession  query name           accession    E-value  score  bias   E-value  score  bias\n"
        "#------------------- ---------- -------------------- ---------- --------- ------ ----- --------- ------ -----\n"
    )
    rows = [
        "c_1 - SecY PF00344.15 1.2e-50 170.0 0.4 1.5e-50 169.0 0.4 1.0 1 0 0 1 1 1 1 # 1 # 900 # 1 # ID=1_1",
        # 10 * 0.3 = 3.0, above the bias 2.9: kept.
        "c_2 - SecY PF00344.15 1e-20 10.0 2.9 1e-20 9.0 2.9 1.0 1 0 0 1 1 1 1 # 1 # 900 # 1 # ID=1_2",
        # 20 * 0.3 = 6.0, no more than the bias 6.0: dropped.
        "c_3 - RecR PF02132.14 1e-20 20.0 6.0 1e-20 19.0 6.0 1.0 1 0 0 1 1 1 1 # 1 # 900 # 1 # ID=1_3",
        # The best domain 2e-5 above the protein: dropped.
        "c_4 - RecR PF02132.14 1e-12 50.0 0.1 2e-05 48.0 0.1 1.0 1 0 0 1 1 1 1 # 1 # 900 # 1 # ID=1_4",
        "#",
        "c_5 - RecR PF02132.14 1e-50 50.0 0.1 1e-50 48.0 0.1 1.0 1 0 0 1 1 1 1 # 1 # 900 # 1 # ID=1_5",
    ]
    assert mtmk.read_hits(header + "\n".join(rows) + "\n") == [
        ("c_1", "SecY", True),
        ("c_2", "SecY", True),
        ("c_3", "RecR", False),
        ("c_4", "RecR", False),
    ]
    assert mtmk.read_hits(header + rows[3], domain_cutoff=1e-4) == [("c_4", "RecR", True)]


def test_a_group_without_a_protein():
    """No contig, or no protein: no gene to train on, and no hit to search."""
    assert mtmk.find_proteins([]) is None
    assert mtmk.search_table(mtmk.Proteins("", []), mtmk.marker_set("Bact105")) == ""
    assert mtmk.group_markers([]) == mtmk.GroupMarkers(None)


def test_marker_sets_need_micomplete(monkeypatch):
    """The marker sets are miComplete's files: without miComplete, none."""
    import importlib.util

    monkeypatch.setattr(importlib.util, "find_spec", lambda name: None)
    with pytest.raises(ImportError, match="miComplete is not installed"):
        mtmk.marker_set.__wrapped__("Bact105")


def test_count_markers():
    """The markers of each contig, from the hits in its proteins: a protein counts
    for each marker that it is kept for, and a marker that a contig only has
    dropped hits of counts 0 there."""
    proteins = mtmk.Proteins(">a_1 # x\nMK*\n>a_2 # x\nMR\n>b_1 # x\nMA*\n", ["a", "a", "b"])
    hits = [("a_1", "SecY", True), ("a_2", "SecY", True), ("a_1", "RecR", True), ("b_1", "RecR", False)]
    assert mtmk.count_markers(proteins, hits) == {"a": {"SecY": 2, "RecR": 1}, "b": {"RecR": 0}}


def test_marker_sets():
    """The sets of miComplete: their markers, as miComplete names them, in the
    order of its HMMs, with their weights; 35 markers in both. As the /markers
    group of a map stores them: a row per marker, Bact105 first, the set that a
    tie keeps."""
    bacteria, archaea = mtmk.marker_set("Bact105"), mtmk.marker_set("Arch131")
    assert (len(bacteria.markers), len(archaea.markers)) == (105, 131)
    assert len(set(bacteria.markers) & set(archaea.markers)) == 35
    assert bacteria.markers[:2] == ("CoaE", "Cons_hypoth95")
    assert dict(zip(bacteria.markers, bacteria.weights, strict=True))["Ribosomal_L22"] == 1.0227835678392199e-05
    assert all(len(name) <= 15 and name.isascii() for name in bacteria.markers + archaea.markers)
    table = mtmk.marker_sets()
    assert list(table.columns) == ["set", "marker", "weight"] and list(dict.fromkeys(table["set"])) == ["Bact105", "Arch131"]
    for marker_set in (bacteria, archaea):
        rows = table[table["set"] == marker_set.name]
        assert tuple(rows["marker"]) == marker_set.markers and tuple(rows["weight"]) == marker_set.weights
    assert list(mtmk.marker_sets(["Arch131"])["set"].unique()) == ["Arch131"]


def test_metagenome_z():
    """The median number of proteins of the trained genomes; without one, the
    proteins searched; at least one."""
    assert mtmk.metagenome_z({"a": 10, "b": 30, "c": 25}, 7) == 25.0
    assert mtmk.metagenome_z({"a": 10, "b": 31}, 7) == 20.5
    assert mtmk.metagenome_z({}, 7) == 7.0
    assert mtmk.metagenome_z({}, 0) == 1.0


# metator markers: the markers stored in the map.


def _stored(metacool):
    """The markers that the map shows (see metacooler.MetaCooler.markers): the
    marker sets, the markers found on each contig, how the genes of each were
    found, and how the run found them (its parameters)."""
    return metacooler.MetaCooler(str(metacool)).markers


def _hits(metacool):
    """The markers found on the contigs of the map, as a set of rows (contig,
    set, marker, count)."""
    return set(_stored(metacool).hits.itertuples(index=False, name=None))


def _genome_contigs(metacool, genome):
    """The contigs of a genome of the map, by name, in its order."""
    names, genomes = mtmc.map_assignment(metacooler.MetaCooler(str(metacool)))
    return list(names[genomes == genome])


@pytest.fixture
def marker_run(oracle, tmp_path):
    """A private copy of the map of the tests, its assembly, and the output
    directory of a run (tmp_path/out)."""
    metacool = tmp_path / "contigs.metacool"
    shutil.copyfile(oracle["map"], metacool)
    return metacool, oracle["assembly"], tmp_path / "out"


@pytest.mark.parametrize("output", ["the output directory", "--inplace", "an entry"])
def test_markers_stores_the_markers_of_the_contigs(output, marker_run, oracle, tmp_path, run_cli):
    """markers MAP stores the markers of each contig in the /markers group of the
    map of its output directory (MAP itself with --inplace; for an entry of a
    collection, a map of its own), with the marker sets of miComplete: the
    quality that metacooler computes of a genome that pyrodigal trains on
    from them is the one that miComplete gives the FASTA file of the genome,
    in the order of the map, which metacooler says (markers_exact); the
    contigs of binC (under 20 kb) and of no genome get theirs in metagenome
    mode, searched over the median number of proteins of the genomes trained
    on. The run is recorded as the parameters of the group, with the binning
    that the genes were found in, and everything else is kept as it was."""
    metacool, assembly, out = marker_run
    before = walk(metacool)
    unchanged = metacool.read_bytes()
    source = metacool
    if output == "an entry":
        source = f"{tmp_path / 'maps.mmetacool'}::entries/lib1"
        metacooler.create_mmetacool(tmp_path / "maps.mmetacool", {"lib1": metacool})
    options = ["--inplace"] if output == "--inplace" else []
    written = metacool if output == "--inplace" else out / ("lib1.metacool" if output == "an entry" else metacool.name)
    arguments = [str(source), "-a", str(assembly), "-o", str(out), "-t", "2", "-T", str(tmp_path / "tmp"), *options]
    run_cli("markers", *arguments)
    metacooler.validate(str(written), full=True)
    tables = oracle["micomplete"]
    mc = metacooler.MetaCooler(str(written))
    stats = mc.genome_stats().set_index("genome")
    for genome in MAP_GENOMES:
        row = stats.loc[genome]
        assert (mtmk.KINGDOMS[row["marker_set"]], _numbers(row)) == (
            tables["Markers"].loc[genome, "Markers"],
            _row(tables["Markers"], genome),
        ), genome
        assert row["markers_exact"] and row["n_genes"] == tables["Bact105"].loc[genome, "CDs"]
    assert not stats.loc["binC", "markers_exact"]
    markers = mc.markers
    pd.testing.assert_frame_equal(markers.sets, mtmk.marker_sets())
    assert markers.formulas == dict.fromkeys(mtmk.MARKER_SETS, "micomplete")
    # The markers of Arch131 of the contigs in metagenome mode, as a bin of
    # metator_00009_00000 has them.
    hits = markers.hits[markers.hits["contig"].isin([*SMALL, *UNBINNED])]
    assert set(hits.itertuples(index=False, name=None)) == {
        (SMALL[1], "Arch131", "Adenylsucc_synt", 1),
        (UNBINNED[2], "Arch131", "ATP-synt_F", 1),
    }
    # How the genes of each contig were found: in the genome trained on (in
    # the order of the genomes table), or in metagenome mode (-1).
    genes = markers.contigs.set_index("contig")
    genome_of = dict(zip(*mtmc.map_assignment(mc), strict=True))
    batch = {"binA": 0, "binB": 1}
    assert genes["called_in"].to_dict() == {contig: batch.get(genome_of[contig], -1) for contig in genes.index}
    entry = markers.parameters
    assert entry["tool"] == mtmk.MARKERS_TOOL and entry["version"] == __version__
    assert entry["command"] == "metator markers " + " ".join(arguments)
    assert entry["parameters"]["evalue"] == 4e-10 and entry["parameters"]["threads"] == 2
    assert entry["thresholds"] == {"evalue": 4e-10, "bias": 0.3, "domain_cutoff": 1e-05}
    proteins = [int(tables["Bact105"].loc[genome, "CDs"]) for genome in MAP_GENOMES]
    found = entry["genes"]
    assert (found["trained_genomes"], found["metagenome_contigs"], found["min_training"]) == (["binA", "binB"], 5, 20_000)
    # How the genes were found, in words: the rules of the two modes.
    assert {mode: found[mode] for mode in ("single", "metagenome")} == mtmk.GENE_RULES
    assert found["metagenome_z"] == (proteins[0] + proteins[1]) / 2
    assert entry["read"] == {"genomes": ["name"]}
    # The binning that the genes were found in: that of the map, which the
    # markers do not predate.
    assert entry[mtmc.ASSIGNMENT_DIGEST] == mtmc.assignment_digest(*mtmc.map_assignment(mc))
    assert mtmc.markers_predate(mc) is False and mtmc.markers_tool(mc) == mtmk.MARKERS_TOOL
    # Everything else as it was: the map but its /markers group, and the
    # metadata, which only metacooler's record of the run changes.
    after = {path: value for path, value in walk(written).items() if path.split("/")[1] != "markers"}
    for state in (before, after):
        kind, keys, attributes = state["/"]
        keys = [key for key in keys if key != "markers"]
        state["/"] = (kind, keys, [(key, dtype, value) for key, dtype, value in attributes if key != "metadata"])
    assert after == before
    assert "markers" not in mc.metadata.get("metator", {})
    if output != "--inplace":
        assert metacool.read_bytes() == unchanged
    (log,) = logs(out, "markers")
    logged = log.read_text()
    assert "The genes of 2 genome(s) were found as miComplete finds those of a bin" in logged
    assert "those of 5 contig(s), in no genome or in 1 genome(s) too short to train on (under 20 kb)" in logged
    assert "Contact map with the marker genes of its contigs written after" in logged
    assert not list(tmp_path.glob("*.lock")) and not list(out.glob("*.lock"))
    assert not (tmp_path / "tmp").exists()


def _map_contigs(marker_run):
    """The map of the tests, opened, the genome of each of its contigs (by name,
    in the order of the map) and their sequences, from its assembly."""
    metacool, assembly, _ = marker_run
    mc = metacooler.MetaCooler(str(metacool))
    names, genomes = mtmc.map_assignment(mc)
    return mc, dict(zip(names, genomes, strict=True)), mtmk.read_contigs(str(metacool), mc, str(assembly))


@pytest.mark.parametrize("threads", [1, 3])
def test_a_genome_is_trained_on_in_the_order_of_the_map(threads, tmp_path, monkeypatch):
    """pyrodigal is trained on the contigs of each genome in the order of the
    map, the order of the FASTA file of the genome that metaTOR writes, not in
    that of the assembly (here the reverse), nor of their names, nor of their
    lengths (on a map whose contigs come in the order of the FASTA files of
    their bins): find_proteins gets them so, a genome at a time, in single
    genome mode; and the contigs in metagenome mode (of binC, under 20 kb, and
    of no genome) in the order of the map too."""
    metacool, assembly = marker_map(tmp_path, contig_ordering="fasta")
    mc, genome_of, sequences = _map_contigs((metacool, assembly, None))
    received = []
    find_proteins = mtmk.find_proteins

    def recorded(contigs, meta=False):
        received.append(([name for name, _ in contigs], meta))
        return find_proteins(contigs, meta=meta)

    monkeypatch.setattr(mtmk, "find_proteins", recorded)
    mtmk.contig_markers(str(metacool), mc, sequences, threads=threads)
    in_map = {genome: [name for name, of in genome_of.items() if of == genome] for genome in ("binA", "binB", "binC")}
    trained = [contigs for contigs, meta in received if not meta]
    assert sorted(trained) == sorted(in_map.values())
    # The order of the map is none of the others: the test tells them apart.
    in_assembly = [record.id for record in SeqIO.parse(assembly, "fasta")]
    for contigs in (in_map["binA"], in_map["binB"]):
        assert contigs != [name for name in in_assembly if name in contigs] and contigs != sorted(contigs)
        assert contigs != sorted(contigs, key=lambda name: -len(sequences[name]))
    # In metagenome mode, groups of contigs in the order of the map, searched
    # side by side.
    position = {name: index for index, name in enumerate(genome_of)}
    parts = [contigs for contigs, meta in received if meta]
    assert all(part == sorted(part, key=position.__getitem__) for part in parts)
    meta = sorted((name for part in parts for name in part), key=position.__getitem__)
    assert meta == [name for name, genome in genome_of.items() if genome in ("binC", mtmc.UNBINNED_GENOME)]


def test_a_genome_is_searched_over_its_own_proteins(marker_run, monkeypatch):
    """The E-values of the hits of a genome trained on in single mode are counted
    over its own proteins, as miComplete counts those of a bin over its
    proteins: search_table gets the proteins of the genome, as find_proteins
    finds them, and no z, which hmmsearch takes as the number of proteins
    searched (the table is that of z, their number); the E-values of the
    contigs in metagenome mode are counted over metagenome_z, the median
    number of proteins of the genomes trained on."""
    mc, genome_of, sequences = _map_contigs(marker_run)
    searched = []
    search_table = mtmk.search_table

    def recorded(proteins, markers, evalue=mtmk.EVALUE, z=None):
        searched.append((proteins.fasta, z))
        return search_table(proteins, markers, evalue, z)

    monkeypatch.setattr(mtmk, "search_table", recorded)
    found = mtmk.contig_markers(str(marker_run[0]), mc, sequences, threads=1)
    own = {
        genome: mtmk.find_proteins([(name, sequences[name]) for name, of in genome_of.items() if of == genome])
        for genome in ("binA", "binB")
    }
    # Each set searched in each genome, over its own proteins, and no z.
    single = sorted(fasta for fasta, z in searched if z is None)
    assert single == sorted(proteins.fasta for proteins in own.values() for _ in mtmk.MARKER_SETS)
    assert found.trained == {genome: len(proteins) for genome, proteins in own.items()}
    # No z: the E-values counted over the proteins searched, those of the genome.
    for proteins in own.values():
        for name in mtmk.MARKER_SETS:
            table = search_table(proteins, mtmk.marker_set(name))
            assert table == search_table(proteins, mtmk.marker_set(name), z=len(proteins))
    assert search_table(own["binA"], mtmk.marker_set("Bact105"), z=10 * len(own["binA"])) != search_table(
        own["binA"], mtmk.marker_set("Bact105")
    )
    # Metagenome mode: over the median number of proteins of the genomes trained on.
    meta = [z for fasta, z in searched if z is not None]
    assert meta and set(meta) == {found.z} and found.z == (len(own["binA"]) + len(own["binB"])) / 2


def test_markers_in_threads_or_not(marker_run, tmp_path):
    """The markers found by one thread are those found by several."""
    metacool, assembly, _ = marker_run
    mc = metacooler.MetaCooler(str(metacool))
    sequences = mtmk.read_contigs(str(metacool), mc, str(assembly))
    one = mtmk.contig_markers(str(metacool), mc, sequences, threads=1)
    several = mtmk.contig_markers(str(metacool), mc, sequences, threads=3)
    pd.testing.assert_frame_equal(one.hits, several.hits)
    pd.testing.assert_frame_equal(one.genes, several.genes)
    assert (one.trained, one.small, one.meta, one.z) == (several.trained, several.small, several.meta, several.z)
    assert list(one.trained) == ["binA", "binB"] and one.small == ["binC"]


def test_read_contigs_from_the_sequences_that_the_map_stores(marker_run, tmp_path):
    """Without the assembly, the sequences of the contigs are those that the
    map stores, the bases that the assembly gives; a map that stores none, or
    their md5s alone, is refused, with how to store them."""
    metacool, assembly, _ = marker_run
    stored = tmp_path / "stored.metacool"
    stored.write_bytes(Path(metacool).read_bytes())
    metacooler.write_sequences(str(stored), str(assembly))
    expected = mtmk.read_contigs(str(metacool), metacooler.MetaCooler(str(metacool)), str(assembly))
    assert mtmk.read_contigs(str(stored), metacooler.MetaCooler(str(stored)), None) == expected
    metacooler.write_sequences(str(stored), str(assembly), bases=False)
    for path, held in [(metacool, "no sequences of its contigs"), (stored, "the md5s of its contigs alone")]:
        with pytest.raises(mtmc.MetacoolError, match=f"holds {held}: give the assembly"):
            mtmk.read_contigs(str(path), metacooler.MetaCooler(str(path)), None)


def test_markers_of_a_map_without_genomes(oracle, tmp_path):
    """On a map whose contigs are all in __unbinned__ (before any binning), every
    contig is in metagenome mode, its E-values counted over the proteins of
    them all, searched as one bin: there is no genome to take the median of."""
    metacool = tmp_path / "unbinned.metacool"
    mc = metacooler.MetaCooler(str(oracle["map"]))
    names = mc.contigs["name"].astype(str).tolist()
    bins = pd.DataFrame({"chrom": names, "start": 0, "end": mc.contigs["length"].to_numpy()})
    pairs = tmp_path / "contigs.pairs"
    pairs.write_text(f"## pairs format v1.0\nr1\t{names[0]}\t10\t{names[1]}\t20\t+\t-\n")
    metacooler.from_pairs(str(metacool), pairs=str(pairs), bins=bins, contig_genome_map=None, ps=False, keep_partial=False)
    unbinned = metacooler.MetaCooler(str(metacool))
    sequences = mtmk.read_contigs(str(metacool), unbinned, str(oracle["assembly"]))
    found = mtmk.contig_markers(str(metacool), unbinned, sequences, threads=2)
    proteins = mtmk.find_proteins([(name, sequences[name]) for name in names], meta=True)
    assert (found.trained, found.small, found.meta, found.z) == ({}, [], len(names), float(len(proteins)))
    assert (found.hits["set"] == "Bact105").any() and (found.genes["called_in"] == mtmk.METAGENOME).all()


def test_markers_rerun_replaces_its_markers(marker_run, tmp_path, run_cli, logged):
    """A second run replaces the markers of the first, with its thresholds: in
    place, with a warning before any work. -T and -N, which the run no longer
    uses, are taken: it writes nothing in a temporary directory."""
    metacool, assembly, out = marker_run
    run_cli("markers", metacool, "-a", assembly, "--inplace", "-o", out, "-T", tmp_path / "tmp")
    first = _hits(metacool)
    run_cli("markers", metacool, "-a", assembly, "--inplace", "-o", out, "-T", tmp_path / "tmp", "-N", "--evalue", "1e-30")
    warning = (
        f"{metacool} holds the marker genes of its contigs (metator markers), which this run replaces, in place: leave "
        f"out --inplace to write the map of this run to another file, and leave {metacool} as it is."
    )
    assert ("WARNING", warning) in logged()
    assert _stored(metacool).parameters["thresholds"]["evalue"] == 1e-30
    # Fewer markers with a lower E-value, and none that the first run lacked.
    second = _hits(metacool)
    assert {row[:3] for row in second} < {row[:3] for row in first}
    assert not (tmp_path / "tmp").exists()


def test_a_run_that_finds_no_marker_stores_none(marker_run, tmp_path, run_cli, logged):
    """With an E-value that no hit reaches, no contig has a marker: the /markers
    group holds the sets and the genes of the contigs, and no marker; the
    quality of each genome is 0, in Bact105, the set that a tie keeps. A run
    that finds markers again stores them."""
    metacool, assembly, out = marker_run
    run_cli("markers", metacool, "-a", assembly, "--inplace", "-o", out, "--evalue", "1e-300")
    markers = _stored(metacool)
    assert markers.parameters["thresholds"]["evalue"] == 1e-300
    assert not len(markers.hits) and len(markers.sets) == 236 and (markers.contigs["n_genes"] > 0).any()
    stats = metacooler.MetaCooler(str(metacool)).genome_stats().set_index("genome").loc["binA"]
    assert (stats["marker_set"], _numbers(stats)) == ("Bact105", (0.0, 0.0, 0.0, 0.0))
    assert not [message for level, message in logged() if level in ("WARNING", "ERROR")]
    run_cli("markers", metacool, "-a", assembly, "--inplace", "-o", out)
    assert _hits(metacool)


@pytest.mark.parametrize("case", ["a contig missing", "another length", "two records of a contig", "not a FASTA file"])
def test_markers_refuses_an_assembly_that_is_not_that_of_the_map(case, marker_run, tmp_path, run_cli, logged):
    """An assembly that lacks a contig of the map, gives one another length, or
    names a contig by several records (or that is no FASTA file) is refused
    before anything is written, the reason logged as an error."""
    metacool, assembly, out = marker_run
    records = list(SeqIO.parse(assembly, "fasta"))
    name = records[0].id
    if case == "a contig missing":
        records = records[1:]
    elif case == "another length":
        records[0] = records[0][:-1]
    elif case == "two records of a contig":
        records.append(records[0])
    other = tmp_path / "other.fa"
    if case == "not a FASTA file":
        other.write_text("not a FASTA file\n")
    else:
        _write(records, other)
    before = metacool.read_bytes()
    with pytest.raises((mtmc.MetacoolError, ValueError)):
        run_cli("markers", metacool, "-a", other, "-o", out, "--inplace")
    assert metacool.read_bytes() == before
    message = {
        "a contig missing": f"{metacool} is not a contact map of the contigs of the assembly: 1 of its contig(s) are not "
        f"in the assembly {other}: '{name}'. Give the assembly that the map was made from.",
        "another length": f"{metacool} is not a contact map of the contigs of the assembly {other}: 1 contig(s) have "
        f"another length in it: '{name}' ({len(records[0]) + 1} bp in the map, {len(records[0])} bp in the assembly).",
        "two records of a contig": f"1 contig(s) are named by several records of the assembly {other}: '{name}'. A contig "
        "is read by its name, the first word of its header: give each record a name of its own.",
        "not a FASTA file": f"{other} is not a FASTA file: give the assembly that the map was made from.",
    }[case]
    assert ("ERROR", message) in logged()


def test_markers_of_a_gzip_compressed_assembly(marker_run, tmp_path, run_cli):
    """A gzip-compressed assembly gives the markers of the plain one."""
    import gzip

    metacool, assembly, _ = marker_run
    compressed = tmp_path / "assembly.fa.gz"
    with open(assembly, "rb") as plain, gzip.open(compressed, "wb") as handle:
        shutil.copyfileobj(plain, handle)
    run_cli("markers", metacool, "-a", assembly, "-o", tmp_path / "plain")
    run_cli("markers", metacool, "-a", compressed, "-o", tmp_path / "gzip")
    plain, compressed = _stored(tmp_path / "plain" / metacool.name), _stored(tmp_path / "gzip" / metacool.name)
    pd.testing.assert_frame_equal(plain.hits, compressed.hits)
    pd.testing.assert_frame_equal(plain.contigs, compressed.contigs)


#: What a run that keeps the markers says, once, when it regroups the contigs
#: into other genomes than those that the genes were found in.
PREDATE = "which predate its new genomes"


def _predate(logged):
    """What the run said of markers that predate its new genomes (see PREDATE)."""
    return [(level, message) for level, message in logged() if PREDATE in message]


def test_the_runs_that_regroup_the_contigs_keep_the_markers(marker_run, tmp_path, run_cli, logged):
    """The markers are facts about the contigs: a run that regroups them (the
    final clusters of a validation, the MGE genomes of mge --reassign) or stores
    the network keeps the /markers group. One that regroups the contigs into
    other genomes than those that the genes were found in says once that the
    markers predate them, which the map says then (markers_predate); a run
    of markers finds them in the genomes as they are."""
    metacool, assembly, out = marker_run
    run_cli("markers", metacool, "-a", assembly, "--inplace", "-o", out)
    found, entry = _hits(metacool), _stored(metacool).parameters
    contigs = list(metacooler.MetaCooler(str(metacool)).contigs["name"].astype(str))
    genomes = dict(zip(*mtmc.map_assignment(metacooler.MetaCooler(str(metacool))), strict=True))
    run_cli("network", metacool, "-a", assembly, "--inplace", "-o", out, "-n", "None")
    assert not _predate(logged) and mtmc.markers_predate(metacooler.MetaCooler(str(metacool))) is False
    clusters = mtmc.FinalClusters({name: "metator_00001_00000" for name in contigs[:10]}, None, {})
    mtmc.write_map(str(metacool), str(metacool), clusters=clusters, force=True)
    mc = metacooler.MetaCooler(str(metacool))
    assert set(mc.genomes["name"]) == {"__unbinned__", "metator_00001_00000"}
    assert _hits(metacool) == found and mc.markers.parameters == entry
    assert {"network", "validation"} <= set(mc.metadata["metator"])
    assert _predate(logged) == [
        (
            "INFO",
            f"{metacool} keeps the marker genes of its contigs (its /markers group), which predate its new genomes: each "
            "contig keeps its own, found in the genome that it was in then, but summed over a genome whose contigs "
            "changed, they give an estimate of miComplete's numbers, which miComplete's own run on that genome can "
            f"differ from. Run metator markers again on {metacool} to find them in its genomes as they are.",
        )
    ]
    assert mtmc.markers_predate(mc) is True
    # Written to another file, from the map: said of that file. Not by a write
    # that finds the markers again (a validation, in its final clusters).
    other = tmp_path / "other.metacool"
    mtmc.write_map(str(metacool), str(other), clusters=clusters, force=True)
    assert _predate(logged)[-1][1].startswith(f"{other} keeps, of {metacool}, the marker genes of its contigs")
    held = mc.markers
    again = mtmc.Markers(held.hits, held.contigs, held.sets, held.parameters)
    mtmc.write_map(str(metacool), str(metacool), clusters=clusters, markers=lambda path: again, force=True)
    assert len(_predate(logged)) == 2
    # Back in the genomes that the genes were found in: nothing to say.
    back = {name: genome for name, genome in genomes.items() if genome != mtmc.UNBINNED_GENOME}
    mtmc.write_map(str(metacool), str(metacool), clusters=mtmc.FinalClusters(back, None, {}), force=True)
    assert len(_predate(logged)) == 2 and mtmc.markers_predate(metacooler.MetaCooler(str(metacool))) is False
    # Found again in the genomes of the map once they moved.
    mtmc.write_map(str(metacool), str(metacool), clusters=clusters, force=True)
    run_cli("markers", metacool, "-a", assembly, "--inplace", "-o", out)
    assert mtmc.markers_predate(metacooler.MetaCooler(str(metacool))) is False


def test_assignment_digest():
    """The identity of a binning: the SHA-256 of the name of each contig and of
    its genome, the contigs by name, each field ended by a NUL; the same in any
    order of the contigs, another once a contig is in another genome, or a
    genome is renamed."""
    import hashlib

    digest = mtmc.assignment_digest(["c2", "c1", "c3"], ["g1", "g1", "__unbinned__"])
    assert digest == hashlib.sha256(b"c1\0g1\0c2\0g1\0c3\0__unbinned__\0").hexdigest()
    assert mtmc.assignment_digest(np.array(["c3", "c1", "c2"]), ["__unbinned__", "g1", "g1"]) == digest
    assert mtmc.assignment_digest(["c2", "c1", "c3"], ["g1", "g2", "__unbinned__"]) != digest
    assert mtmc.assignment_digest(["c2", "c1", "c3"], ["g0", "g0", "__unbinned__"]) != digest
    assert mtmc.assignment_digest([], []) == hashlib.sha256(b"").hexdigest()


def test_markers_that_record_no_binning(marker_run, run_cli, logged):
    """Markers whose /markers group records no binning (stored by another tool,
    or by hand): the map cannot tell whether they predate its genomes (None),
    and a run that regroups the contigs says so when it regroups them into
    other genomes than the map's, the last that they can have been found in."""
    metacool, assembly, out = marker_run
    run_cli("markers", metacool, "-a", assembly, "--inplace", "-o", out)
    held = _stored(metacool)
    parameters = {key: value for key, value in held.parameters.items() if key != mtmc.ASSIGNMENT_DIGEST}
    metacooler.write_markers(str(metacool), held.sets, held.hits, genes=held.contigs, parameters=parameters)
    mc = metacooler.MetaCooler(str(metacool))
    assert mtmc.markers_binning(mc) is None and mtmc.markers_predate(mc) is None
    names, genomes = mtmc.map_assignment(mc)
    found = {name: genome for name, genome in zip(names, genomes, strict=True) if genome != mtmc.UNBINNED_GENOME}
    mtmc.write_map(str(metacool), str(metacool), clusters=mtmc.FinalClusters(found, None, {}), force=True)
    assert not _predate(logged)
    other = mtmc.FinalClusters({names[0]: "metator_00001_00000"}, None, {})
    mtmc.write_map(str(metacool), str(metacool), clusters=other, force=True)
    assert len(_predate(logged)) == 1 and mtmc.markers_predate(metacooler.MetaCooler(str(metacool))) is None


def test_markers_of_another_tool(marker_run, run_cli):
    """Markers that another tool stored (metacooler markers add, from a table):
    the map holds markers, of that tool, but none that metaTOR found, nor
    the binning that they were found in."""
    metacool, assembly, out = marker_run
    run_cli("markers", metacool, "-a", assembly, "--inplace", "-o", out)
    held = _stored(metacool)
    for parameters, tool in [({"tool": "checkm2"}, "checkm2"), ({}, "another tool")]:
        metacooler.write_markers(str(metacool), held.sets, held.hits, genes=held.contigs, parameters=parameters)
        mc = metacooler.MetaCooler(str(metacool))
        assert mtmc.holds_markers(mc) and mtmc.markers_tool(mc) == tool
        assert mtmc.markers_entry(mc) is None and mtmc.markers_binning(mc) is None and mtmc.markers_predate(mc) is None


def test_write_map_stores_the_markers_alone(marker_run):
    """write_map stores the markers alone, or with the final clusters of a
    validation, as it stores the hosts alone."""
    metacool, _, _ = marker_run
    markers = mtmc.Markers(*[pd.DataFrame()] * 3, {})
    with pytest.raises(ValueError, match="stores the marker genes of the contigs alone"):
        mtmc.write_map(str(metacool), str(metacool), markers=markers, rounds=mtcl.Rounds().tables(), force=True)
    with pytest.raises(ValueError, match="stores the hosts of the MGE clusters of metator host alone"):
        mtmc.write_map(str(metacool), str(metacool), markers=markers, hosts=({}, {}), force=True)


def test_the_quality_counts_with_the_weights_of_the_map(marker_run, run_cli):
    """The quality of a genome comes from the marker sets that the /markers group
    of the map stores, those of the miComplete that found its markers, not from
    the files of the miComplete installed now: weighed one each, the weighted
    completeness of a genome is the number of markers of the set kept that its
    contigs have; a contig counts once."""
    metacool, assembly, out = marker_run
    run_cli("markers", metacool, "-a", assembly, "--inplace", "-o", out)
    held = _stored(metacool)
    metacooler.write_markers(
        str(metacool), held.sets.assign(weight=1.0), held.hits, genes=held.contigs, parameters=held.parameters
    )
    mc = metacooler.MetaCooler(str(metacool))
    stats = mc.genome_stats().set_index("genome").loc["binA"]
    hits = mc.markers.hits
    of_genome = hits[hits["contig"].isin(_genome_contigs(metacool, "binA")) & (hits["set"] == stats["marker_set"])]
    assert stats["weighted_completeness"] == of_genome["marker"].nunique() > 1
    contigs = _genome_contigs(metacool, "binA")
    members = mc.group_stats({"once": contigs, "twice": [*contigs, contigs[0]]}).set_index("group")
    assert members.loc["once", "weighted_completeness"] == members.loc["twice", "weighted_completeness"]


def test_holds_markers(marker_run, run_cli, tmp_path):
    """A map holds markers once metator markers stored them."""
    metacool, assembly, out = marker_run
    assert not mtmc.holds_markers(metacooler.MetaCooler(str(metacool)))
    assert mtmc.markers_tool(metacooler.MetaCooler(str(metacool))) is None
    run_cli("markers", metacool, "-a", assembly, "--inplace", "-o", out)
    assert mtmc.holds_markers(metacooler.MetaCooler(str(metacool)))


def test_markers_drop_those_of_a_development_build(marker_run, tmp_path, run_cli):
    """The marker genes that a development build of metaTOR 2.0 stored, two text
    columns of the contigs table and the entry markers of the metator
    metadata, go as metator markers stores the /markers group; the map shows
    no markers before."""
    metacool, assembly, out = marker_run
    mc = metacooler.MetaCooler(str(metacool))
    table = tmp_path / "legacy.txt"
    rows = "".join(f"{name}\tRibosomal_L22,SecY*2\t\n" for name in mc.contigs["name"].astype(str))
    table.write_text("\t".join(["Name", *mtmc.LEGACY_MARKER_COLUMNS]) + "\n" + rows)
    metator = {**mc.metadata.get("metator", {}), mtmc.LEGACY_MARKERS_ENTRY: {"version": "2.0.0.dev0"}}
    metacooler.annotate(
        str(metacool), contigs_table=str(table), contigs_table_format="Name", metadata={"metator": metator}, inplace=True
    )
    legacy = metacooler.MetaCooler(str(metacool))
    assert set(mtmc.LEGACY_MARKER_COLUMNS) <= set(legacy.contigs.columns) and not mtmc.holds_markers(legacy)
    run_cli("markers", metacool, "-a", assembly, "--inplace", "-o", out)
    mc = metacooler.MetaCooler(str(metacool))
    assert not set(mtmc.LEGACY_MARKER_COLUMNS) & set(mc.contigs.columns)
    assert mtmc.LEGACY_MARKERS_ENTRY not in mc.metadata["metator"] and mtmc.markers_entry(mc) is not None


def test_what_the_map_cannot_give_the_markers_from_is_logged(monkeypatch, logged):
    """What the map cannot give the marker genes of its contigs from (a
    MetacoolError as they are found) is logged as an error, then raised."""
    import metator.cli as mtcli

    def refuse(*args):
        raise mtmc.MetacoolError("map.metacool cannot give it.")

    monkeypatch.setattr(mtmk, "contig_markers", refuse)
    with pytest.raises(mtmc.MetacoolError, match="cannot give it"):
        mtcli.find_markers("map.metacool", None, {}, 1)
    assert ("ERROR", "map.metacool cannot give it.") in logged()


def test_the_parameters_stay_small(marker_run, run_cli):
    """The parameters of the /markers group, a JSON attribute, stay small: the
    marker sets are tables of the group, not texts of its parameters, and
    their weights are those of miComplete, none missing."""
    metacool, assembly, out = marker_run
    run_cli("markers", metacool, "-a", assembly, "--inplace", "-o", out)
    markers = _stored(metacool)
    assert len(json.dumps(markers.parameters)) < 4_000
    assert not any(math.isnan(weight) for weight in markers.sets["weight"])
