"""metator dump: the tables of a run, written from the map of its clusters."""

import os
import random
import shutil
import sys
from pathlib import Path

import metacooler
import numpy as np
import pandas as pd
import pytest

import metator.clusters as mtcl
import metator.dump as mtd
import metator.host as mth
import metator.io as mio
import metator.metacool as mtmc
import metator.network as mtn
from tests import synthetic
from tests.maps import contig_map

TABLES = list(mtd.TABLES)

#: The contigs of the run with no contact with another contig.
ISOLATED = ["contig_004", "contig_011", "contig_018"]

#: The columns of the summary of the genomes that the map computes as the run
#: did, and that the dump writes as the run wrote them: the size of each genome
#: and the statistics of the lengths of its contigs, the recursive history of
#: the final clusters, and the abundances.
AS_THE_RUN = ["Length", "Contigs", "N50", "L50", "N90", "L90", "recursive", "step", "parent", "HiC_abundance", "SG_abundance"]


def _without_contacts(pairs, isolated, path):
    """The pairs file at pairs without the pairs of the isolated contigs with
    another contig, written to path."""
    with open(pairs) as source, open(path, "w") as kept:
        for line in source:
            fields = line.split("\t")
            if not line.startswith("#") and fields[1] != fields[3] and (fields[1] in isolated or fields[3] in isolated):
                continue
            kept.write(line)
    return path


@pytest.fixture(scope="module")
def run(metagenome, metagenome_files, tmp_path_factory):
    """A seeded pipeline run of the mock community, its map of the clusters (map),
    the tables it kept in its temporary directory (kept), and its assembly."""
    from click.testing import CliRunner

    from metator.cli import cli

    directory = tmp_path_factory.mktemp("dump_run")
    for key in ("assembly", "depth"):
        shutil.copyfile(metagenome_files[key], directory / metagenome_files[key].name)
    assembly, depth = (directory / metagenome_files[key].name for key in ("assembly", "depth"))
    pairs = _without_contacts(metagenome_files["pairs"], ISOLATED, directory / "isolated.pairs")
    contig_data = mtn.create_contig_data(str(assembly), str(depth), "DpnII")
    metacool = contig_map(pairs, contig_data, directory / "contigs.metacool", assembly_name="synthetic")
    args = ["pipeline", "contigs.metacool", "-a", assembly.name, "-d", depth.name, "-e", "DpnII", "-s", "20000",
            "-i", "10", "-j", "5", "-o", "out", "-T", "tmp", "-N"]  # fmt: skip
    with pytest.MonkeyPatch.context() as monkeypatch:
        monkeypatch.chdir(directory)
        monkeypatch.setattr(sys, "argv", ["metator", *args])
        monkeypatch.setattr("metator.validation.micomplete_quality", synthetic.contaminated_twice(metagenome))
        random.seed(0)
        result = CliRunner().invoke(cli, args, catch_exceptions=False)
    assert result.exit_code == 0, result.output
    (kept,) = [path.parent for path in (directory / "tmp").glob("*/contig_data_final.txt")]
    # The map of the clusters, in the output directory of the run.
    return {"map": directory / "out" / metacool.name, "kept": kept, "assembly": assembly}


@pytest.fixture
def copied(run, tmp_path):
    """A private copy of the map of the run."""
    path = tmp_path / "clusters.metacool"
    shutil.copyfile(run["map"], path)
    return path


def _lines(path):
    return Path(path).read_text().splitlines()


def _table(path):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def test_the_run_takes_every_path_of_the_tables(run):
    """What the other tests rely on: contigs in no core cluster and in no final
    cluster, final clusters of a recursive step, two recursive steps, and the
    marker genes of the contigs in the map, which the validation looked for
    (and found none of, on the random sequences of the mock community)."""
    written = _table(run["kept"] / "contig_data_final.txt").set_index("Name")
    assert (written.loc[ISOLATED, ["Core_cluster_ID", "Final_cluster"]] == ["-", "ND"]).all().all()
    assert (written["Recursive_cluster_ID"] != "00000").any()
    mc = metacooler.MetaCooler(str(run["map"]))
    assert "__unbinned__" in set(mc.genomes["name"]) and mc.markers is not None and not len(mc.markers.hits)
    assert [entry["name"] for entry in mc.cluster_rounds] == ["core", "overlapping", "recursive_1", "recursive_2", "final"]
    final = mc.clusters[(mc.clusters["round"] == "final").to_numpy()]
    assert (final[mtcl.RECURSION_STEP] > 0).any() and (final[mtcl.RECURSION_STEP] == 0).any()
    # A contig of a cluster that step 2 split again: in both recursive rounds.
    members = mc.cluster_members()
    first, second = (set(members.contig[(members["round"] == name).to_numpy()]) for name in ["recursive_1", "recursive_2"])
    assert first & second


def test_dump_writes_the_tables_that_the_run_kept(run, tmp_path, run_cli):
    """The tables of the dump are those that the run wrote, but for the ID of the
    contigs and the order of the rows of the contigs: each in the order of the
    map, which the run regrouped by cluster; and but for what the map computes
    of its genomes and its clusters from the marker genes of their contigs,
    which the run measured with miComplete (here a stub of it)."""
    out = tmp_path / "dump"
    run_cli("dump", run["map"], "-o", out)
    assert sorted(path.name for path in out.iterdir() if not path.name.endswith(".log")) == sorted(TABLES)
    kept = run["kept"]
    mc = metacooler.MetaCooler(str(run["map"]))
    # The summary of the genomes: the rows and the columns of the run's, the
    # columns that the map computes as the run did as the run wrote them, the
    # GC content within 0.01 of miComplete's, which counts the bases of a text
    # that holds more than them, and the quality of the marker genes and the
    # number of genes (CDs) those that metacooler computes from the marker
    # genes of the map.
    summary, written = _summary(out / "cluster_summary.txt"), _summary(kept / "cluster_summary.txt")
    assert (list(summary.index), list(summary.columns)) == (list(written.index), list(written.columns))
    pd.testing.assert_frame_equal(summary[AS_THE_RUN], written[AS_THE_RUN])
    assert ((summary["GC-content"].astype(float) - written["GC-content"].astype(float)).abs() <= 0.0101).all()
    stats = mc.genome_stats().set_index("genome").loc[summary.index]
    for column, stat in mtd.STATS_COLUMNS.items():
        if column not in AS_THE_RUN:
            assert summary[column].tolist() == [f"{value:.2f}" for value in stats[stat]], column
    # The clustering rounds, both recursive rounds included, as the run wrote
    # them, then what the map computes of each cluster from its contigs: its
    # GC content, its hits and the statistics of metacooler.
    rounds, written = _table(out / "clusters.txt"), _table(kept / "clusters.txt")
    pd.testing.assert_frame_equal(rounds[list(written.columns)], written)
    computed = _dumped_stats(mc)
    assert list(rounds.columns) == [*written.columns, "gc", "hits", *computed]
    assert set(rounds["round"]) == {"core", "overlapping", "recursive_1", "recursive_2", "final"}
    _check_cluster_values(mc, out / "clusters.txt")
    # The same contigs, in each of their clusters and in their final one: no
    # contig in no final cluster in binning.txt.
    for name in ["binning.txt", "cluster_members.txt"]:
        assert sorted(_lines(out / name)) == sorted(_lines(kept / name)), name
    assert not {line.split("\t")[0] for line in _lines(out / "binning.txt")} & set(ISOLATED)
    # The contig data: every column of the run's table but its index and ID,
    # each value as the run wrote it (the - of the contigs in no core cluster,
    # the IDs of the others with five digits, the recursive cluster of the last
    # step, ND).
    written = _table(kept / "contig_data_final.txt")
    dumped = _table(out / "contig_data_final.txt")
    assert list(dumped.columns) == [column for column in written.columns if column not in ("", "Unnamed: 0", "ID")]
    pd.testing.assert_frame_equal(dumped.set_index("Name"), written.set_index("Name")[list(dumped.columns[1:])].loc[dumped.Name])
    assert set(dumped.loc[dumped.Name.isin(ISOLATED), "Core_cluster_ID"]) == {"-"}
    assert dumped.loc[~dumped.Name.isin(ISOLATED), "Core_cluster_ID"].str.fullmatch(r"\d{5}").all()
    mc = metacooler.MetaCooler(str(run["map"]))
    assert list(dumped.Name) == list(mc.contigs.name)
    # The network: the stored one, by contig name, without the contacts
    # within a contig, in the order of the map.
    network = pd.read_csv(out / "network.txt", sep="\t", header=None, names=["contig1", "contig2", "weight"])
    stored = mtn.map_network(str(run["map"]))
    names = mc.contigs.name.to_numpy()
    assert list(network.contig1) == list(names[stored.contig1 - 1]) and list(network.contig2) == list(names[stored.contig2 - 1])
    assert network.weight.to_numpy() == pytest.approx(stored.weight.to_numpy(), rel=1e-15)
    assert not (network.contig1 == network.contig2).any()
    assert not (set(network.contig1) | set(network.contig2)) & set(ISOLATED)


def _check_cluster_values(mc, path):
    """The values that metator dump computes of each cluster of the rounds of the
    map mc (path: its clusters.txt) are those of its contigs: the mean of
    their GC content, by their lengths (gc), the sum of their hits (hits), and
    metacooler's statistics of them (see metacooler.MetaCooler.cluster_stats),
    each read back exactly."""
    text = {"round": str, "name": str, "parent_round": str, "parent": str}
    rounds = pd.read_csv(path, sep="\t", dtype=text, keep_default_na=False, na_values=["NA"], **mtcl.EXACT_FLOATS)
    table = mtn.stored_network(mc.uri, mc).table.set_index("Name")
    members = mc.cluster_members()
    contigs = members.assign(
        size=members["contig"].map(table["Size"]).astype(float),
        gc=members["contig"].map(table["GC_content"]).astype(float),
        hits=members["contig"].map(table["Hit"]).astype(int),
    )
    contigs["weighted"] = contigs["gc"] * contigs["size"]
    sums = contigs.groupby(["round", "cluster"], sort=False)[["weighted", "size", "hits"]].sum()
    keys = pd.MultiIndex.from_frame(rounds[["round", "name"]])
    expected = (sums["weighted"] / sums["size"]).reindex(keys).to_numpy(float)
    np.testing.assert_allclose(rounds["gc"].to_numpy(float), expected, rtol=1e-12)
    assert rounds["hits"].tolist() == sums["hits"].reindex(keys).astype(int).tolist()
    stats = mc.cluster_stats()
    for column in _dumped_stats(mc):
        pd.testing.assert_series_equal(rounds[column], stats[column], check_names=False, check_dtype=False)


def _dumped_stats(mc):
    """The statistics of metacooler that metator dump writes of each cluster of
    the map mc: those of mc.cluster_stats, but the aggregates of the contig
    columns that the run declared (gc, depth, ...: see
    metator.metacool.CONTIG_AGGREGATES), which the map gives to any reader and
    clusters.txt does not repeat."""
    assert mc.aggregates and set(mc.aggregates) <= set(mtmc.CONTIG_AGGREGATES)
    aggregated = {name for column, kinds in mc.aggregates.items() for name in [column, *[f"{column}_share"] * ("share" in kinds)]}
    stats = list(mc.cluster_stats().columns.drop(["round", "cluster"]))
    assert aggregated <= set(stats)
    return [column for column in stats if column not in aggregated]


def test_dump_gives_each_cluster_its_size(copied, metagenome, run, tmp_path, run_cli):
    """clusters.txt gives every cluster of every round its number of contigs and
    their length, after its parent (n_contigs, length): those that the map
    computes from its contigs, for the MGE clusters that metator mge stores
    there too, which 1.x's mges_bin_summary.tsv gave as ContigsNumber and
    BinLength."""
    truth = metagenome.truth
    mges = tmp_path / "mges.txt"
    mges.write_text("".join(f"{name}\n" for name in truth.Name[truth.Kind == "mge"]))
    run_cli("mge", copied, "-a", run["assembly"], "-m", mges, "-o", tmp_path / "mge", "-T", tmp_path / "tmp", "--inplace")
    run_cli("dump", copied, "-o", tmp_path / "dump")
    dumped = pd.read_csv(
        tmp_path / "dump" / "clusters.txt", sep="\t", dtype={"name": str}, keep_default_na=False, na_values=["NA"]
    )
    assert list(dumped.columns[:6]) == ["round", "name", "parent_round", "parent", "n_contigs", "length"]
    computed = metacooler.MetaCooler(str(copied)).clusters
    assert list(dumped["round"]) == list(computed["round"]) and list(dumped["name"]) == list(computed["name"])
    for column in ["n_contigs", "length"]:
        assert dumped[column].tolist() == computed[column].astype("int64").tolist(), column
    mge = dumped[dumped["round"] == "mge"]
    assert len(mge) and (mge["n_contigs"] > 0).all() and (mge["length"] > 0).all()


def test_dump_writes_the_hosts(copied, metagenome, run, tmp_path, run_cli):
    """After metator host, cluster_summary.txt gives each final cluster the number
    of MGE clusters that it hosts and their names (n_mges, mges), after the
    other columns, which are those of the map without the hosts: from the
    hosts that the map holds, the pairs that host wrote in its mge_hosts.txt.
    clusters.txt holds the rounds as the runs wrote them, no hosts."""
    truth = metagenome.truth
    mges = tmp_path / "mges.txt"
    mges.write_text("".join(f"{name}\n" for name in truth.Name[truth.Kind == "mge"]))
    run_cli("mge", copied, "-a", run["assembly"], "-m", mges, "-o", tmp_path / "mge", "-T", tmp_path / "tmp", "--inplace")
    run_cli("host", copied, "-o", tmp_path / "host", "--inplace")
    run_cli("dump", copied, "-o", tmp_path / "dump")
    mtd.dump(str(run["map"]), str(tmp_path / "plain"))
    kept = _lines(tmp_path / "plain" / "cluster_summary.txt")
    dumped = _lines(tmp_path / "dump" / "cluster_summary.txt")
    assert [line.rsplit("\t", 2)[0] for line in dumped] == kept
    assert dumped[0].split("\t")[-2:] == ["n_mges", "mges"]
    hosts = mth.stored_hosts(str(copied), metacooler.MetaCooler(str(copied)))
    pairs = pd.read_csv(tmp_path / "host" / "tables" / mth.HOSTS_FILE, sep="\t", **mtcl.EXACT_FLOATS)
    pd.testing.assert_frame_equal(hosts.pairs, pairs)
    hosted = hosts.mges_of()
    summary = pd.read_csv(tmp_path / "dump" / "cluster_summary.txt", sep="\t", dtype=str, keep_default_na=False, index_col=0)
    assert summary["n_mges"].tolist() == [str(len(hosted[name])) for name in summary.index]
    assert summary["mges"].tolist() == [",".join(hosted[name]) for name in summary.index]
    assert summary["n_mges"].astype(int).sum() == len(metagenome.mges)
    clusters = pd.read_csv(tmp_path / "dump" / "clusters.txt", sep="\t", dtype=str, keep_default_na=False)
    assert len(clusters[clusters["round"] == "mge"]) == len(metagenome.mges)
    assert not {"n_hosts", "hosts", "host_shares"} & set(clusters.columns)


def test_dump_of_an_entry_is_that_of_its_map(run, tmp_path, run_cli):
    """An entry of a .mmetacool collection dumps as the map it holds."""
    collection = tmp_path / "maps.mmetacool"
    metacooler.create_mmetacool(collection, {"run": Path(run["map"])})
    run_cli("dump", run["map"], "-o", tmp_path / "map")
    run_cli("dump", f"{collection}::entries/run", "-o", tmp_path / "entry")
    for name in TABLES:
        assert (tmp_path / "entry" / name).read_bytes() == (tmp_path / "map" / name).read_bytes(), name


def test_dump_refuses_a_map_without_a_validation(metagenome_network, tmp_path, run_cli, logged):
    """A map of the contigs, with its network but no clusters, is refused, naming
    both what it lacks."""
    metacool = tmp_path / "contigs.metacool"
    shutil.copyfile(metagenome_network["map"], metacool)
    with pytest.raises(
        mtmc.MetacoolError, match="lacks the validation entry of its metator metadata and the clustering round final"
    ):
        run_cli("dump", metacool, "-o", tmp_path / "out")
    assert [level for level, _ in logged() if level == "ERROR"] == ["ERROR"]
    assert not [path for path in (tmp_path / "out").iterdir() if not path.name.endswith(".log")]


def test_dump_refuses_a_map_without_the_round_final(copied, tmp_path):
    """The validation entry alone is not a run to dump: the round final, which the
    validation stores with it, is named."""
    mc = metacooler.MetaCooler(str(copied))
    rounds = [entry for entry in mc.cluster_rounds if entry["name"] != "final"]
    clusters = mc.clusters
    clusters = clusters[(clusters["round"] != "final").to_numpy()].drop(columns=mtmc._computed_cluster_columns())
    members = mc.cluster_members()
    members = members[(members["round"] != "final").to_numpy()]
    metacooler.write_clusters(str(copied), rounds, clusters, members)
    with pytest.raises(mtmc.MetacoolError, match=r"it lacks the clustering round final\. Run metator validation"):
        mtd.dump(str(copied), str(tmp_path / "out"))


def _genomes(mc):
    """The genome of each contig of a map, by name."""
    names = mc.genomes["name"].astype(str).to_numpy()
    return dict(zip(mc.contigs["name"].astype(str), names[mc.contigs["genome_id"].to_numpy()], strict=True))


def _summary(path):
    """A summary of the clusters (cluster_summary.txt), as text, indexed by the
    names of its rows."""
    return pd.read_csv(path, sep="\t", index_col=0, dtype=str, keep_default_na=False)


def _binning(path):
    """The cluster of each contig of binning.txt, by name."""
    return dict(line.split("\t") for line in _lines(path))


def test_dump_follows_clusters_edited_after_the_run(copied, run, tmp_path):
    """A map whose contigs were moved between clusters by hand (metacooler
    reassign) is dumped as its genomes are: the moved contig in its new
    cluster in contig_data_final.txt and binning.txt, every other column as
    the run wrote it; the summary computes the values of the two clusters
    whose contigs changed from their contigs as they are now (their length,
    their number of contigs and their abundances move with the contig), and
    keeps their recursive history; the other genomes are as the dump of the
    map of the run writes them."""
    genomes = _genomes(metacooler.MetaCooler(str(copied)))
    binned = sorted(name for name, genome in genomes.items() if genome != "__unbinned__")
    moved = next(name for name in binned if list(genomes.values()).count(genomes[name]) > 1)
    other = next(genome for genome in genomes.values() if genome not in ("__unbinned__", genomes[moved]))
    assignment = {name: genome for name, genome in genomes.items() if genome != "__unbinned__"}
    assignment[moved] = other
    metacooler.reassign(str(copied), assignment, inplace=True)
    mtd.dump(str(copied), str(tmp_path / "out"))
    mtd.dump(str(run["map"]), str(tmp_path / "plain"))
    kept = run["kept"]
    summary, plain = _summary(tmp_path / "out" / "cluster_summary.txt"), _summary(tmp_path / "plain" / "cluster_summary.txt")
    changed = [genomes[moved], other]
    assert (list(summary.index), list(summary.columns)) == (list(plain.index), list(plain.columns))
    pd.testing.assert_frame_equal(summary.drop(index=changed), plain.drop(index=changed))
    history = ["recursive", "step", "parent"]
    pd.testing.assert_frame_equal(summary.loc[changed, history], plain.loc[changed, history])
    size = int(_table(kept / "contig_data_final.txt").set_index("Name").loc[moved, "Size"])
    difference = summary.loc[changed, ["Contigs", "Length"]].astype(float) - plain.loc[changed, ["Contigs", "Length"]].astype(
        float
    )
    assert difference.values.tolist() == [[-1, -size], [1, size]]
    for column in ["HiC_abundance", "SG_abundance"]:
        shares = summary.loc[changed, column].astype(float), plain.loc[changed, column].astype(float)
        assert (shares[0] != shares[1]).all() and abs(shares[0].sum() - shares[1].sum()) <= 2e-4, column
    assert _binning(tmp_path / "out" / "binning.txt") == assignment
    dumped = _table(tmp_path / "out" / "contig_data_final.txt").set_index("Name")
    expected = _table(kept / "contig_data_final.txt").set_index("Name")[list(dumped.columns)].loc[dumped.index]
    expected.loc[moved, "Final_cluster"] = other
    pd.testing.assert_frame_equal(dumped, expected)


def test_dump_follows_genomes_that_are_no_final_cluster(copied, run, tmp_path):
    """A cluster made by hand from contigs in no final cluster (the isolated
    contigs, in __unbinned__) is a genome that is no final cluster: the tables
    put its contigs in it, and the summary writes it after the final clusters,
    with the values that the map computes of it but those of the recursive
    partition, which did not make it (recursive, step and parent), the other
    genomes as the dump of the map of the run writes them. A final cluster
    whose contigs all leave it is no genome, nor a row of the summary; a map
    without genomes writes the header of the summary alone, and an empty
    binning.txt."""
    genomes = _genomes(metacooler.MetaCooler(str(copied)))
    assignment = {name: genome for name, genome in genomes.items() if genome != "__unbinned__"}
    made = {**assignment, **dict.fromkeys(ISOLATED, "my_bin")}
    metacooler.reassign(str(copied), made, inplace=True)
    mtd.dump(str(copied), str(tmp_path / "out"))
    mtd.dump(str(run["map"]), str(tmp_path / "plain"))
    plain = _lines(tmp_path / "plain" / "cluster_summary.txt")
    assert _lines(tmp_path / "out" / "cluster_summary.txt")[:-1] == plain
    mine = _summary(tmp_path / "out" / "cluster_summary.txt").loc["my_bin"]
    sizes = _table(run["kept"] / "contig_data_final.txt").set_index("Name").loc[ISOLATED, "Size"].astype(int)
    assert (mine["Contigs"], mine["Length"]) == ("3.00", f"{sizes.sum():.2f}")
    assert (mine[["recursive", "step", "parent"]] == "").all() and (mine[["GC-content", "N50", "HiC_abundance"]] != "").all()
    assert _binning(tmp_path / "out" / "binning.txt") == made
    gone = assignment[sorted(assignment)[0]]
    metacooler.reassign(str(copied), {name: "my_bin" for name, genome in assignment.items() if genome == gone}, inplace=True)
    mtd.dump(str(copied), str(tmp_path / "out"), force=True)
    lines = _lines(tmp_path / "out" / "cluster_summary.txt")
    assert lines[:-1] == [line for line in plain if not line.startswith(f"{gone}\t")]
    assert lines[-1].startswith("my_bin\t") and lines[-1] != "\t".join(["my_bin", *mine])
    metacooler.reassign(str(copied), {name: "ND" for name in genomes}, inplace=True)
    mtd.dump(str(copied), str(tmp_path / "out"), force=True)
    assert _lines(tmp_path / "out" / "cluster_summary.txt") == plain[:1]
    assert _lines(tmp_path / "out" / "binning.txt") == []


def test_dump_follows_the_mge_genomes(copied, run, metagenome, tmp_path, run_cli):
    """After metator mge --reassign, the tables follow the genomes of the map:
    each MGE contig in its MGE genome, in contig_data_final.txt (every other
    column as the run wrote it) and in binning.txt, which lists the final
    clusters and the MGE genomes; the summary writes the final clusters, then
    the MGE genomes, each with the values that the map computes of it, as it
    does of the clusters of the round mge, and no recursive history; the
    final clusters that keep their contigs are as the dump of the map of the
    run writes them; the clustering rounds keep the history: the final
    clusters of the run, and the MGE clusters."""
    truth = metagenome.truth
    mges = tmp_path / "mges.txt"
    mge_contigs = list(truth.Name[truth.Kind == "mge"])
    mges.write_text("".join(f"{name}\n" for name in mge_contigs))
    held = _genomes(metacooler.MetaCooler(str(copied)))
    assert {held[name] for name in mge_contigs} - {"__unbinned__"}, "no MGE contig is in a final cluster"
    run_cli("mge", copied, "-a", run["assembly"], "-m", mges, "-o", tmp_path / "mge", "-T", tmp_path / "tmp", "--inplace",
            "--reassign")  # fmt: skip
    run_cli("dump", copied, "-o", tmp_path / "dump")
    mtd.dump(str(run["map"]), str(tmp_path / "plain"))
    mc = metacooler.MetaCooler(str(copied))
    members = mc.cluster_members("mge")
    in_mge = dict(zip(members.contig.astype(str), members.cluster.astype(str), strict=True))
    expected = {name: in_mge.get(name, genome) for name, genome in held.items()}
    binned = {name: genome for name, genome in expected.items() if genome != "__unbinned__"}
    assert _binning(tmp_path / "dump" / "binning.txt") == binned
    kept = run["kept"]
    dumped = _table(tmp_path / "dump" / "contig_data_final.txt").set_index("Name")
    data = _table(kept / "contig_data_final.txt").set_index("Name")[list(dumped.columns)].loc[dumped.index]
    data["Final_cluster"] = ["ND" if expected[name] == "__unbinned__" else expected[name] for name in dumped.index]
    pd.testing.assert_frame_equal(dumped, data)
    summary, plain = _summary(tmp_path / "dump" / "cluster_summary.txt"), _summary(tmp_path / "plain" / "cluster_summary.txt")
    rounds = _table(tmp_path / "dump" / "clusters.txt")
    round_mge = rounds[rounds["round"] == "mge"].set_index("name")
    mags = [name for name in plain.index if name in set(expected.values())]
    assert list(summary.index) == [*mags, *sorted(round_mge.index)]
    assert list(summary.columns) == list(plain.columns)
    unchanged = [name for name in mags if name not in {held[contig] for contig in mge_contigs}]
    assert unchanged != mags
    pd.testing.assert_frame_equal(summary.loc[unchanged], plain.loc[unchanged])
    genomes = summary.loc[sorted(round_mge.index)]
    assert (genomes[["recursive", "step", "parent"]] == "").all().all()
    computed = round_mge.loc[genomes.index]
    assert list(genomes["Contigs"]) == [f"{int(n):.2f}" for n in computed["n_contigs"]]
    assert list(genomes["Length"]) == [f"{int(n):.2f}" for n in computed["length"]]
    assert list(genomes["GC-content"]) == [f"{float(gc):.2f}" for gc in computed["gc"]]
    assert list(genomes["N50"]) == [f"{int(n):.2f}" for n in computed["n50"]]
    dumped_members = _lines(tmp_path / "dump" / "cluster_members.txt")
    assert sorted(line for line in dumped_members if not line.startswith("mge\t")) == sorted(_lines(kept / "cluster_members.txt"))
    assert set(rounds["round"]) == {"core", "overlapping", "recursive_1", "recursive_2", "final", "mge"}


def test_dump_refuses_the_tables_of_an_earlier_dump(run, tmp_path, run_cli):
    """An output directory that holds a table of an earlier dump is refused,
    before the map is read; -F replaces the tables, and a symbolic link to a
    table is replaced, not its target."""
    out = tmp_path / "out"
    out.mkdir()
    (out / "binning.txt").write_text("earlier\n")
    with pytest.raises(mtmc.MetacoolError, match=r"holds the table\(s\) of an earlier dump: binning.txt\. Give -F"):
        run_cli("dump", run["map"], "-o", out)
    assert (out / "binning.txt").read_text() == "earlier\n"
    target = tmp_path / "elsewhere.txt"
    target.write_text("kept\n")
    (out / "network.txt").symlink_to(target)
    run_cli("dump", run["map"], "-o", out, "-F")
    assert target.read_text() == "kept\n"
    assert not (out / "network.txt").is_symlink()
    assert (out / "binning.txt").read_text() != "earlier\n"
    assert not [path for path in out.iterdir() if path.name.startswith(".")]


def test_dump_refuses_a_directory_in_the_place_of_a_table(run, tmp_path):
    """A directory where a table goes is refused before anything is read or
    written, with or without -F: the earlier tables stay as they are."""
    out = tmp_path / "out"
    out.mkdir()
    (out / "contig_data_final.txt").write_text("earlier\n")
    (out / "binning.txt").mkdir()
    with pytest.raises(mtmc.MetacoolError, match=r"holds a directory where metator dump writes binning\.txt"):
        mtd.dump(str(run["map"]), str(out), force=True)
    assert (out / "contig_data_final.txt").read_text() == "earlier\n"


def test_a_table_that_cannot_be_written_replaces_none(run, tmp_path, monkeypatch, logged):
    """A table that cannot be written (here clusters.txt) leaves the tables of an
    earlier dump as they were, none of them replaced, and no temporary file: a
    MetacoolError with the reason, which the command logs."""
    out = tmp_path / "out"
    out.mkdir()
    for name in TABLES:
        (out / name).write_text(f"earlier {name}\n")
    write_round_tables = mtd.mtcl.write_round_tables

    def full_disk(*args):
        write_round_tables(*args)
        raise OSError(28, "No space left on device")

    monkeypatch.setattr(mtd.mtcl, "write_round_tables", full_disk)
    with pytest.raises(mtmc.MetacoolError, match=r"cannot be written in .*No space left on device; no table was replaced"):
        mtd.dump(str(run["map"]), str(out), force=True)
    assert sorted(path.name for path in out.iterdir()) == sorted(TABLES)
    assert all((out / name).read_text() == f"earlier {name}\n" for name in TABLES)


def test_dump_refuses_a_map_replaced_as_it_reads_its_contacts(copied, run, tmp_path, monkeypatch):
    """A map replaced while the dump reads it (here between its contigs table and
    its contacts, as a run that regroups it in place renames another map over
    it) is refused as replaced, with re-running the dump as the remedy, not as
    a map whose hits are stale; no table is written."""
    other = tmp_path / "other.metacool"
    shutil.copyfile(run["map"], other)
    names = list(metacooler.MetaCooler(str(other)).contigs["name"].astype(str))
    metacooler.reassign(str(other), {name: f"bin_{i % 3}" for i, name in enumerate(names)}, inplace=True)
    map_contig_table = mtn.map_contig_table

    def then_replaced(metacool, mc=None, contacts=None):
        table = map_contig_table(metacool, mc, contacts)
        os.replace(other, copied)
        return table

    monkeypatch.setattr(mtn, "map_contig_table", then_replaced)
    with pytest.raises(mtmc.MapReplacedError, match="replaced or written while metator dump read it") as refused:
        mtd.dump(str(copied), str(tmp_path / "out"))
    assert "run metator dump again once the run that writes the map has ended" in str(refused.value)
    assert "Hit" not in str(refused.value)
    assert not (tmp_path / "out").exists()


def test_dump_refuses_a_map_that_changes_while_it_is_read(copied, tmp_path, monkeypatch):
    """A map written while the dump reads its clusters (by a program that takes no
    lock) is refused, and no table is written: the tables are of one map."""
    contig_data_final = mtd.contig_data_final

    def written_meanwhile(metacool, mc, table):
        mtmc._store_metator_entries(str(copied), {"meanwhile": True})
        return contig_data_final(metacool, mc, table)

    monkeypatch.setattr(mtd, "contig_data_final", written_meanwhile)
    with pytest.raises(mtmc.MapReplacedError, match="run metator dump again"):
        mtd.dump(str(copied), str(tmp_path / "out"))
    assert not (tmp_path / "out").exists()


def test_genome_summary_is_in_the_order_of_the_run(run):
    """The rows of the summary of the genomes are the final clusters in the order
    of the round final, that of the summary of the run, which is not that of
    their names; its columns those of SUMMARY_COLUMNS, each with its format,
    for a map with the depth of its contigs."""
    mc = metacooler.MetaCooler(str(run["map"]))
    values, layout = mtd.genome_summary(mc, mtn.stored_network(mc.uri, mc).table)
    written = _summary(run["kept"] / "cluster_summary.txt")
    assert layout.rows == list(written.index) == list(values.index) != sorted(layout.rows)
    assert layout.columns == list(mtd.SUMMARY_COLUMNS) == list(values.columns)
    assert layout.formats == mtd.SUMMARY_COLUMNS


def test_the_history_of_a_round_final_without_its_steps(run):
    """A round final without the column recursion_step (that of a development
    build of metaTOR 2.0): the step of each final cluster is that of the round
    that it comes from (its parent_round: recursive_<k>, or overlapping for
    step 0), the step that the column gives."""
    mc = metacooler.MetaCooler(str(run["map"]))

    class Map:
        clusters = mc.clusters.drop(columns=[mtcl.RECURSION_STEP])

    history = mtd.final_history(mc)
    assert {step for step, _ in history.values()} >= {0, 1}
    assert mtd.final_history(Map()) == history


def test_cluster_summary_writes_each_value_in_its_format(monkeypatch):
    """Each value in the format of its column, in the order of the rows of the
    summary: a missing value (NaN, None) is an empty field, a whole number
    given as decimals is written whole, a number written with decimals keeps
    them."""

    class Map:
        # No link set: no hosts.
        link_sets = ()

    values = pd.DataFrame(
        {
            "x": [np.nan, 1.005],
            "n": [2.0, 3.0],
            "t": [None, "yes"],
            "ab": [1.0, 0.12345],
        },
        index=pd.Index(["a", "b"], dtype=object),
    )
    layout = mio.SummaryLayout(["a", "b"], ["x", "n", "t", "ab"], {"x": "%.2f", "n": "%d", "t": "%s", "ab": "%.4f"})
    monkeypatch.setattr(mtd, "genome_summary", lambda mc, table: (values, layout))
    summary = mtd.cluster_summary("map", Map(), None)
    assert summary.to_csv(sep="\t") == "\tx\tn\tt\tab\na\t\t2\t\t1.0000\nb\t1.00\t3\tyes\t0.1235\n"
    # The hosts of the MGE clusters that metator host stored, after the
    # columns of the summary: the MGE clusters that each MAG hosts (none for
    # b, which is in contact with one).
    pairs = pd.DataFrame(
        [
            ("MGE_1", "a", 9.0, 5, 90.0, 90.0, True),
            ("MGE_1", "b", 1.0, 1, 10.0, 10.0, False),
            ("MGE_2", "a", 5.0, 5, 100.0, 50.0, True),
        ],
        columns=mth.PAIRS_COLUMNS,
    )
    monkeypatch.setattr(mth, "stored_hosts", lambda metacool, mc: mth.Hosts(pairs, ["MGE_1", "MGE_2"], ["b", "a"]))
    summary = mtd.cluster_summary("map", Map(), None)
    assert (
        summary.to_csv(sep="\t")
        == "\tx\tn\tt\tab\tn_mges\tmges\na\t\t2\t\t1.0000\t2\tMGE_1,MGE_2\nb\t1.00\t3\tyes\t0.1235\t0\t\n"
    )


def test_dump_refuses_a_map_whose_network_changed(copied, run, tmp_path, run_cli):
    """metator network run on the map after the run that wrote it, with another
    normalization, stores another network there and keeps the clusters: the
    dump refuses the map, naming metator network with the normalization of the
    run, which stores the network of the run again, and gives the tables of the
    run back."""
    common = ["-a", run["assembly"], "-o", tmp_path / "logs", "-T", tmp_path / "tmp", "--inplace"]
    run_cli("network", copied, "-n", "length", *common)
    with pytest.raises(mtmc.MetacoolError) as refused:
        mtd.dump(str(copied), str(tmp_path / "out"))
    assert str(refused.value) == (
        f"The network stored in {copied} is not the one that its clusters were made from: metator network stored "
        "another network in the map (normalization length) after the run that wrote them partitioned its own "
        "(normalization empirical_hit), and kept them. Its tables would give the network of the one and the clusters "
        "of the other. Run metator network -n empirical_hit on the map, which stores the network of the run again if "
        "its contacts are those that the run read, or metator partition, then metator validation, on the map again "
        "(or metator pipeline), which cluster the network stored now."
    )
    assert not (tmp_path / "out").exists()
    run_cli("network", copied, "-n", "empirical_hit", *common)
    mtd.dump(str(copied), str(tmp_path / "out"))
    mtd.dump(str(run["map"]), str(tmp_path / "dump"))
    for name in TABLES:
        assert (tmp_path / "out" / name).read_bytes() == (tmp_path / "dump" / name).read_bytes(), name


def test_dump_refuses_a_map_that_records_no_network_of_its_clusters(copied, tmp_path):
    """A partition entry without the digest of the network that it partitioned
    leaves the network of the clusters unknown: refused."""
    partition = metacooler.MetaCooler(str(copied)).metadata["metator"]["partition"]
    del partition[mtmc.NETWORK_DIGEST]
    mtmc._store_metator_entries(str(copied), {"partition": partition})
    with pytest.raises(mtmc.MetacoolError, match="does not record the network that its clusters were made from"):
        mtd.dump(str(copied), str(tmp_path / "out"))


def test_network_table_of_the_counts(metagenome_network):
    """Without weights (the normalization None), the network is the counts: whole
    numbers, by contig name, no contact within a contig."""
    table = metagenome_network["contig_table"]
    network = mtd.network_table(table, mtn.map_network(str(metagenome_network["map"]), None))
    assert network["weight"].dtype == np.int64 and (network["weight"] > 0).all()
    assert list(network.columns) == ["contig1", "contig2", "weight"]
    assert not (network.contig1 == network.contig2).any()
    positions = {name: i for i, name in enumerate(table["Name"])}
    assert (network.contig1.map(positions) < network.contig2.map(positions)).all()


def test_final_clusters_are_those_the_run_wrote(run):
    """The final cluster of each contig, ND for those in none (the isolated
    contigs, in metacooler's __unbinned__): as the run wrote them in its contig
    data."""
    mc = metacooler.MetaCooler(str(run["map"]))
    written = _table(run["kept"] / "contig_data_final.txt").set_index("Name")["Final_cluster"]
    final = dict(zip(mc.contigs["name"].astype(str), mtd.final_clusters(mc), strict=True))
    assert final == written.to_dict()
    assert {final[name] for name in ISOLATED} == {"ND"}


def test_an_output_directory_that_cannot_be_made(run, tmp_path):
    """An output directory that cannot be made (here under a file) is a
    MetacoolError naming it, once the map is read."""
    (tmp_path / "file").write_text("")
    with pytest.raises(mtmc.MetacoolError, match=r"The output directory .*file/out cannot be made"):
        mtd.dump(str(run["map"]), str(tmp_path / "file" / "out"))
