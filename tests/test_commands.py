# Test for CLI toos of metator
# Commands are simply run to test crashes.


import os
import re
import shutil
from pathlib import Path

import cooler
import metacooler
import pandas as pd
import pytest

import metator.cli as mtc
import metator.dump as mtd
import metator.metacool as mtmc
import metator.network as mtn
import metator.report as mtr
from tests.logs import logs
from tests.maps import contig_map


# Use global variables for temporary tmp/out folders
@pytest.fixture(scope="session")
def tmp_dir(tmp_path_factory):
    p = tmp_path_factory.mktemp("tmp")
    os.makedirs(p, exist_ok=True)
    return str(p)


global_args = {
    "DEPTH": "tests_data/depth.txt",
    "FASTA": "tests_data/assembly.fa",
    "PAIRS": "tests_data/alignment.pairs",
    "SUBSET_FASTA": "tests_data/subset.assembly.fa",
    "SUBSET_PAIRS": "tests_data/subset.pairs.gz",
}


@pytest.fixture(autouse=True)
def private_assemblies(private_link, monkeypatch):
    """Each test reads the assemblies of tests_data through links of its own (see
    private_link): two test sessions sharing tests_data removed each other's
    pyfastx index (FileNotFoundError), when metaTOR read them with pyfastx."""
    for key in ["FASTA", "SUBSET_FASTA"]:
        monkeypatch.setitem(global_args, key, private_link(global_args[key]))


@pytest.fixture(scope="session")
def tests_data_maps(tmp_path_factory):
    """The maps of the contigs of tests_data, in no cluster yet, as hicstuff or
    metacooler make them from the pairs (see tests.maps.contig_map): "full", of
    alignment.pairs on assembly.fa, and "subset", of subset.pairs.gz on
    subset.assembly.fa."""
    directory = tmp_path_factory.mktemp("tests_data_maps")
    maps = {}
    for name, assembly, pairs in [("full", "FASTA", "PAIRS"), ("subset", "SUBSET_FASTA", "SUBSET_PAIRS")]:
        contig_data = mtn.create_contig_data(global_args[assembly])
        maps[name] = contig_map(global_args[pairs], contig_data, directory / f"{name}.metacool", columns=False)
    return maps


@pytest.fixture(scope="session")
def tests_data_network_maps(tests_data_maps, tmp_path_factory):
    """The maps of tests_data (see tests_data_maps) with their network stored in
    them, as metator network -e HindIII,DpnII stores it (empirical_hit): what
    partition and validation read."""
    directory = tmp_path_factory.mktemp("tests_data_network_maps")
    maps = {}
    for name, assembly in [("full", "FASTA"), ("subset", "SUBSET_FASTA")]:
        path = Path(shutil.copyfile(tests_data_maps[name], directory / f"{name}.metacool"))
        contig_data = mtn.create_contig_data(global_args[assembly], None, "HindIII,DpnII")
        contacts = mtn.contig_contacts(str(path))
        names = metacooler.MetaCooler(str(path)).contigs["name"]
        table = mtn.contig_data_table(contig_data, names, mtn.contig_hits(contacts, len(names)))
        mtmc.write_map(str(path), str(path), network=mtmc.Network(table, "empirical_hit"), force=True)
        maps[name] = path
    return maps


@pytest.fixture
def a_network_map(tests_data_network_maps, tmp_path):
    """A copy of a map of tests_data with its network (see
    tests_data_network_maps), its own: runs write their map to their output
    directory (or update this one in place, with --inplace)."""

    def copy(name="subset"):
        path = tmp_path / "network_maps" / f"{name}.metacool"
        path.parent.mkdir(exist_ok=True)
        return shutil.copyfile(tests_data_network_maps[name], path)

    return copy


@pytest.fixture
def a_map(tests_data_maps, tmp_path):
    """A copy of a map of tests_data (see tests_data_maps), its own: runs write
    their map to their output directory (or update this one in place, with
    --inplace)."""

    def copy(name="subset"):
        path = tmp_path / "maps" / f"{name}.metacool"
        path.parent.mkdir(exist_ok=True)
        return shutil.copyfile(tests_data_maps[name], path)

    return copy


NORMALIZE = (
    "norm",
    ["None", "length", "abundance", "RS", "empirical_hit", "theoritical_hit"],
)
ALGORITHM = ("alg", ["louvain", "leiden"])


@pytest.mark.parametrize(*NORMALIZE)
def test_network_normalizations(norm, a_map, tmp_path, run_cli):
    args = "{MAP} -a {FASTA} -d {DEPTH} -o {OUT_TEST} -T {TMP} -n {0} -e HindIII,DpnII".format(
        norm,
        MAP=a_map("full"),
        TMP=Path(tmp_path, "tmp"),
        OUT_TEST=Path(tmp_path, "out_test"),
        **global_args,
    )
    run_cli("network", *args.split(" "))


@pytest.mark.parametrize(*ALGORITHM)
def test_partition(alg, a_network_map, tmp_path, run_cli):
    args = ("{MAP} -i 5 -o {OUT_TEST} -t 8 -T {TMP} -A {0} -F --no-clean-up").format(
        alg,
        MAP=a_network_map(),
        TMP=Path(tmp_path, "tmp"),
        OUT_TEST=Path(tmp_path, "out_test"),
        **global_args,
    )
    print("CLI command:\nmetator partition", *args.split(" "))
    run_cli("partition", *args.split(" "))
    # The partition is in the map of the output directory, and in no table or
    # FASTA file.
    assert sorted(path.name for path in Path(tmp_path, "out_test").iterdir() if path.suffix != ".log") == ["subset.metacool"]


def _partitioned(metacool, tmp_path, run_cli):
    """The map in which metator partition stored its partition (two iterations)
    of the map metacool, which validation reads: the map of its output
    directory."""
    run_cli("partition", metacool, "-i", "2", "-o", Path(tmp_path, "partition"), "-T", Path(tmp_path, "tmp"))
    return Path(tmp_path, "partition", Path(metacool).name)


def test_validation(a_network_map, tmp_path, run_cli):
    """From the partition that partition MAP stores in the map of the subset: its
    overlapping clusters of 30 kb or more, written in the temporary directory
    of the run (kept with --no-clean-up), for miComplete."""
    args = ("{MAP} -a {SUBSET_FASTA} -i 5 -s 30000 -o {OUT_TEST} -t 8 -T {TMP} -F --no-clean-up").format(
        MAP=_partitioned(a_network_map(), tmp_path, run_cli),
        TMP=Path(tmp_path, "tmp"),
        OUT_TEST=Path(tmp_path, "out_test"),
        **global_args,
    )
    print("CLI command:\nmetator validation", *args.split(" "))
    run_cli("validation", *args.split(" "))
    assert list(Path(tmp_path, "tmp").glob("*/overlapping_clusters/*.fa"))
    assert list(Path(tmp_path, "tmp").glob("*/contig_data_partition.txt"))
    assert not Path(tmp_path, "out_test", "overlapping_clusters").exists()


def test_network_partition_validation(tmp_dir, a_map, run_cli):
    """The steps of a run one by one, in one output directory: network writes the
    map there, which partition and validation then update in place, and the
    map of the run is left as it was."""
    tmp = Path(tmp_dir, "tmp")
    out = Path(tmp_dir, "out_test")
    given = a_map()
    before = Path(given).read_bytes()
    args = "{MAP} -a {SUBSET_FASTA} -o {OUT_TEST} -T {TMP} -e HindIII,DpnII --no-clean-up".format(
        MAP=given,
        TMP=tmp,
        OUT_TEST=out,
        **global_args,
    )
    print("CLI command:\nmetator network", *args.split(" "))
    run_cli("network", *args.split(" "))
    metacool = out / Path(given).name

    args = ("{MAP} -i 5 -o {OUT_TEST} -t 8 -T {TMP} -F --no-clean-up").format(
        MAP=metacool,
        TMP=tmp,
        OUT_TEST=out,
        **global_args,
    )
    print("CLI command:\nmetator partition", *args.split(" "))
    run_cli("partition", *args.split(" "))

    args = ("{MAP} -a {SUBSET_FASTA} -s 30000 -i 5 -o {OUT_TEST} -t 8 -T {TMP} -F --no-clean-up").format(
        MAP=metacool,
        TMP=tmp,
        OUT_TEST=out,
        **global_args,
    )
    print("CLI command:\nmetator validation", *args.split(" "))
    run_cli("validation", *args.split(" "))
    # The network stored in the map by network, which the map of the
    # clusters keeps: no table of it.
    assert mtn.network_normalization(str(metacool)) == "empirical_hit"
    assert not list(out.glob("*network*.txt"))
    # The map of the clusters, of the three steps.
    mc = metacooler.MetaCooler(str(metacool))
    assert list(mc.metadata["metator"]) == ["network", "partition", "validation"]
    assert [entry["name"] for entry in mc.cluster_rounds][:2] == ["core", "overlapping"]
    assert Path(given).read_bytes() == before


def test_pipeline(a_map, tmp_path, run_cli):
    """Test the metator pipeline command with subset data."""
    metacool = a_map()
    args = ("{MAP} -a {SUBSET_FASTA} -F -o {OUT_TEST} -s 30000 -e HindIII,DpnII --no-clean-up -T {TMP}").format(
        MAP=metacool,
        TMP=Path(tmp_path, "tmp"),
        OUT_TEST=Path(tmp_path, "out_test"),
        **global_args,
    )
    print("CLI command:\n", "metator pipeline", *args.split(" "))
    before = Path(metacool).read_bytes()
    run_cli("pipeline", *args.split(" "))
    # The contact map of the contigs, grouped by cluster, in the output
    # directory: the map of the run is left as it was.
    assert Path(metacool).read_bytes() == before
    metacool = Path(tmp_path, "out_test", Path(metacool).name)
    metacooler.validate(str(metacool))
    genomes = metacooler.MetaCooler(str(metacool)).genomes
    # The tables of the validation, in the temporary directory of the run,
    # which --no-clean-up keeps; none in the output directory, whose one text
    # file is the report of the run.
    (summary,) = Path(tmp_path, "tmp").glob("*/cluster_summary.txt")
    assert set(genomes.name) - {"__unbinned__"} == {line.split("\t")[0] for line in summary.read_text().splitlines()[1:]}
    assert [path.name for path in Path(tmp_path, "out_test").glob("*.txt")] == [f"{metacool.stem}.{mtr.REPORT_TXT}"]
    # The outputs of the run: the FASTA files of its final clusters and of its
    # MAGs (each as its contigs and stitched), a cool file per MAG, balanced
    # (weights in its bins), its tables (metator dump), its plots (PDF) and
    # its report (see test_report).
    out = Path(tmp_path, "out_test")
    mags = sorted(set(genomes.name) - {"__unbinned__"})
    assert sorted(path.stem for path in (out / "fasta" / "mags_with-mges").iterdir()) == mags
    assert sorted(path.name for path in (out / "fasta" / "mags").iterdir()) == sorted(
        f"{mag}{suffix}" for mag in mags for suffix in (".fa", ".stitched.fa")
    )
    assert sorted(path.stem for path in (out / "cool").iterdir()) == mags
    assert all("weight" in cooler.Cooler(str(path)).bins().columns for path in (out / "cool").iterdir())
    assert sorted(path.name for path in (out / "tables").iterdir()) == sorted(mtd.TABLES)
    assert sorted(path.name for path in (out / "plots").iterdir()) == ["bins_distribution.pdf", "bins_size_distribution.pdf"]
    txt, html, mqc = mtr.report_files(metacool.stem)
    sections, tables = mtr.read_txt(out / txt)
    assert sections["clusters"]["final_clusters"] == str(len(mags)) and sorted(tables["mags"]["name"]) == mags
    assert (out / html).is_file() and (out / mqc).is_file()
    # The contig columns but depth, which a run without a depth file does not
    # measure; the marker genes of the contigs are in the group /markers of
    # the map, both sets of them, which make the quality of its genomes.
    mc = metacooler.MetaCooler(str(metacool))
    assert [column for column in mc.contigs.columns if not column.startswith("qc_")] == [
        "name", "length", "genome_id", "gc", "n_restriction_sites"]  # fmt: skip
    assert mc.markers is not None and list(dict.fromkeys(mc.markers.sets["set"])) == ["Bact105", "Arch131"]
    assert {"marker_set", "completeness", "redundancy"} <= set(mc.genome_stats().columns)


def test_network_from_a_metacool(a_map, tmp_path, run_cli):
    """metator network MAP, on a map of the pairs of tests_data at 1 kb: the
    network and contig data of the map with one bin per contig, without a
    network per library."""
    # metacooler indexes the assembly (.fai): a private copy.
    assembly = shutil.copyfile(global_args["SUBSET_FASTA"], tmp_path / "assembly.fa")
    metacool = tmp_path / "subset.metacool"
    metacooler.from_pairs(str(metacool), pairs=global_args["SUBSET_PAIRS"], fasta=str(assembly), binsize=1000,
                          contig_genome_map=None, contig_ordering="fasta", ps=False)  # fmt: skip
    networks, tables = {}, {}
    for binned, given in [("contig", a_map()), ("1kb", metacool)]:
        out = tmp_path / binned
        run_cli("network", given, "-a", assembly, "-e", "HindIII,DpnII", "-o", out, "-T", tmp_path / "tmp")
        written = out / Path(given).name
        names = [str(name) for name in metacooler.MetaCooler(str(written)).contigs["name"]]
        network = mtn.map_network(str(written))
        networks[binned] = {
            tuple(sorted((names[a - 1], names[b - 1]))): weight for a, b, weight in network.itertuples(index=False)
        }
        tables[binned] = mtn.map_contig_table(str(written)).drop(columns="ID").set_index("Name").sort_index()
        assert not list(out.glob("*network*.txt"))
    # The same network and contig data, by contig name: the maps hold their
    # contigs in other orders.
    assert networks["1kb"].keys() == networks["contig"].keys()
    for pair, weight in networks["1kb"].items():
        assert weight == pytest.approx(networks["contig"][pair], rel=1e-12)
    pd.testing.assert_frame_equal(tables["1kb"], tables["contig"])
    (log,) = logs(tmp_path / "1kb", "network")
    assert re.search(rf"INFO :: [0-9]+ contacts in {re.escape(str(metacool))}, [0-9]+ of them between contigs", log.read_text())


def test_network_from_the_columns_of_a_metacool(tmp_path, run_cli):
    """metator network MAP, from a map of the contigs with the columns that
    metaTOR measures with a depth file and an enzyme: without --depth and
    --enzyme, its n_restriction_sites and depth columns give the
    network and the contig data that they give (theoritical_hit needs both),
    byte for byte."""
    contig_data = mtn.create_contig_data(global_args["FASTA"], global_args["DEPTH"], "HindIII,DpnII")
    metacool = contig_map(global_args["PAIRS"], contig_data, tmp_path / "contigs.metacool")
    inputs = {how: shutil.copyfile(metacool, tmp_path / f"{how}.metacool") for how in ["options", "map"]}
    common = ["-a", global_args["FASTA"], "-n", "theoritical_hit", "-T", tmp_path / "tmp"]
    run_cli("network", inputs["options"], *common, "-d", global_args["DEPTH"], "-e", "HindIII,DpnII", "-o", tmp_path / "options")
    run_cli("network", inputs["map"], *common, "-o", tmp_path / "map")
    # The maps of the output directories.
    maps = {how: tmp_path / how / f"{how}.metacool" for how in inputs}
    pd.testing.assert_frame_equal(mtn.map_network(str(maps["map"])), mtn.map_network(str(maps["options"])))
    pd.testing.assert_frame_equal(mtn.map_contig_table(str(maps["map"])), mtn.map_contig_table(str(maps["options"])))
    for path in maps.values():
        stored = metacooler.MetaCooler(str(path)).metadata["metator"]["network"]
        assert stored["read"] == {"contigs": ["n_restriction_sites", "depth"] if path == maps["map"] else []}
    (log,) = logs(tmp_path / "map", "network")
    logged = log.read_text()
    for what, column in [("restriction sites", "n_restriction_sites"), ("shotgun coverage", "depth")]:
        assert f"INFO :: The {what} of the contigs: the {column} column of {inputs['map']}." in logged


def test_network_from_the_enzymes_of_a_metacool(tmp_path, run_cli):
    """metator network MAP, from a map whose metadata holds the enzymes of the
    library, as hicstuff stores them (see tests.maps.contig_map), and no
    n_restriction_sites column: without --enzyme, the run takes them as if they
    were given with it, and says so. The restriction sites of the contigs, and
    the RS normalization, which needs them, are those of --enzyme DpnII, byte
    for byte; and --enzyme wins over the enzymes of a map."""
    contig_data = mtn.create_contig_data(global_args["FASTA"])
    inputs = {
        # The enzymes of the map, and those of --enzyme over another enzyme.
        how: contig_map(global_args["PAIRS"], contig_data, tmp_path / f"{how}.metacool", columns=False,
                        metadata={"enzymes": [enzyme]})
        for how, enzyme in [("metadata", "DpnII"), ("options", "HinfI")]
    }  # fmt: skip
    common = ["-a", global_args["FASTA"], "-n", "RS", "-T", tmp_path / "tmp"]
    run_cli("network", inputs["metadata"], *common, "-o", tmp_path / "metadata")
    run_cli("network", inputs["options"], *common, "-e", "DpnII", "-o", tmp_path / "options")
    maps = {how: tmp_path / how / f"{how}.metacool" for how in inputs}
    tables = {how: mtn.map_contig_table(str(path)) for how, path in maps.items()}
    pd.testing.assert_frame_equal(tables["metadata"], tables["options"], check_exact=True)
    networks = [mtn.map_network(str(maps[how])) for how in ["metadata", "options"]]
    pd.testing.assert_frame_equal(*networks, check_exact=True)
    # The sites of DpnII, which HinfI would not give.
    sites = {enzyme: mtn.create_contig_data(global_args["FASTA"], None, enzyme) for enzyme in ["DpnII", "HinfI"]}
    assert tables["metadata"].Restriction_site.tolist() == [sites["DpnII"][name]["RS"] for name in tables["metadata"].Name]
    assert tables["metadata"].Restriction_site.tolist() != [sites["HinfI"][name]["RS"] for name in tables["metadata"].Name]
    for how, path in maps.items():
        mc = metacooler.MetaCooler(str(path))
        # Recorded as given with --enzyme; the map keeps the enzymes of the
        # map it was written from, hicstuff's key.
        entry = mc.metadata["metator"]["network"]
        assert (entry["parameters"]["enzyme"], entry["read"]) == ("DpnII", {"contigs": []})
        assert mc.metadata["enzymes"] == (["DpnII"] if how == "metadata" else ["HinfI"])
    logged = {how: logs(tmp_path / how, "network")[0].read_text() for how in inputs}
    assert f"INFO :: The enzymes of the library: DpnII, from the metadata of {inputs['metadata']}." in logged["metadata"]
    assert "from the metadata of" not in logged["options"]


@pytest.mark.parametrize("data", ["full", "subset"])
def test_pipeline_network_is_that_of_network(data, a_map, network_from_a_map, tmp_path, run_cli):
    """A pipeline run reads its network from its map, as metator network does: the
    network and the contig data that its partition gets are those that network
    MAP stores and the partition of a run step by step reads (see
    metator.network.map_network and map_contig_table), on the map of the pairs
    of tests_data (alignment.pairs holds reads at position 0) and on the map of
    the subset."""
    assembly = global_args["FASTA" if data == "full" else "SUBSET_FASTA"]
    depth = ["-d", global_args["DEPTH"]] if data == "full" else []
    common = ["-a", assembly, *depth, "-e", "HindIII,DpnII", "-T", tmp_path / "tmp"]
    metacool = a_map(data)
    stored = tmp_path / "network" / Path(metacool).name
    run_cli("network", metacool, *common, "-o", tmp_path / "network")
    with pytest.raises(RuntimeError, match=r"^network built$"):
        run_cli("pipeline", metacool, *common, "-o", tmp_path / "pipeline")
    # Read by metator network, then by pipeline.
    assert network_from_a_map == [str(metacool), str(metacool)]
    contig_data, network = network_from_a_map.partitioned
    pd.testing.assert_frame_equal(network, mtn.map_network(str(stored)))
    pd.testing.assert_frame_equal(contig_data, mtn.map_contig_table(str(stored)))
    assert not list((tmp_path / "pipeline").glob("*network*.txt"))


@pytest.mark.parametrize("command", ["network", "pipeline"])
def test_metacool_of_other_contigs(command, tmp_path, run_cli):
    """A map that cannot give the network of the assembly stops the run with
    its MetacoolError, the reason logged as an error in the log file."""
    other = tmp_path / "other.fa"
    other.write_text(">a\n" + "ACGT" * 100 + "\n")
    pairs = tmp_path / "other.pairs"
    pairs.write_text("## pairs format v1.0\n#columns: readID chr1 pos1 chr2 pos2 strand1 strand2\nr1\ta\t10\ta\t300\t+\t-\n")
    metacool = tmp_path / "other.metacool"
    metacooler.from_pairs(str(metacool), pairs=str(pairs), fasta=str(other), binsize=100, contig_genome_map=None,
                          contig_ordering="fasta", ps=False)  # fmt: skip
    assembly = shutil.copyfile(global_args["SUBSET_FASTA"], tmp_path / "assembly.fa")
    out = tmp_path / "out"
    message = f"{metacool} is not a contact map of the contigs of the assembly: "
    with pytest.raises(mtmc.MetacoolError, match=f"^{re.escape(message)}") as error:
        run_cli(command, metacool, "-a", assembly, "-o", out, "-T", tmp_path / "tmp")
    (log,) = logs(out, command)
    assert f"ERROR :: {error.value}\n" in log.read_text()
    assert not (out / "network.txt").exists()


def test_tmpdir_contents_survive(a_map, tmp_path, run_cli):
    """--tmpdir may already hold the user's files: a run removes only its own."""
    user_tmp = tmp_path / "scratch"
    user_tmp.mkdir()
    keep = user_tmp / "precious.txt"
    keep.write_text("keep me")
    args = [
        str(a_map()),
        "-a", str(Path(global_args["SUBSET_FASTA"]).resolve()),
        "-o", str(tmp_path / "out"),
        "-T", str(user_tmp),
    ]  # fmt: skip
    run_cli("network", *args)
    assert keep.read_text() == "keep me"
    assert list(user_tmp.iterdir()) == [keep]


def test_default_tmpdir_is_tidied(a_map, tmp_path, monkeypatch, run_cli):
    """Without -T, ./tmp is removed if the run created it, kept if it existed."""
    args = [
        str(a_map()),
        "-a", str(Path(global_args["SUBSET_FASTA"]).resolve()),
        "-o", "out",
        # The second run replaces the map of the first in out.
        "-F",
    ]  # fmt: skip
    monkeypatch.chdir(tmp_path)
    run_cli("network", *args)
    assert not (tmp_path / "tmp").exists()

    (tmp_path / "tmp").mkdir()
    (tmp_path / "tmp" / "mine.txt").write_text("x")
    run_cli("network", *args)
    assert [p.name for p in (tmp_path / "tmp").iterdir()] == ["mine.txt"]


def test_network_default_outdir(a_map, tmp_path, monkeypatch, run_cli):
    """Without -o, the map of the run and its log are written to the current
    directory: the network goes to the map, and no table of it anywhere; the
    map that the run started from is left as it was."""
    args = [
        str(a_map()),
        "-a", str(Path(global_args["SUBSET_FASTA"]).resolve()),
    ]  # fmt: skip
    monkeypatch.chdir(tmp_path)
    before = Path(args[0]).read_bytes()
    run_cli("network", *args)
    assert mtn.network_normalization(str(tmp_path / "subset.metacool")) == "empirical_hit"
    assert Path(args[0]).read_bytes() == before
    assert not list(tmp_path.rglob("*network*.txt"))
    (log,) = logs(tmp_path, "network")
    assert f"## cmd: metator network {args[0]} -a {args[2]}\n" in log.read_text()


def test_invalid_prefix_is_rejected(a_network_map, tmp_path, run_cli):
    """miComplete drops dots from bin names, so a dotted --prefix is refused."""
    args = ("{MAP} -o {OUT} -T {TMP} -p my.sample").format(
        MAP=a_network_map(), OUT=tmp_path / "out", TMP=tmp_path / "tmp", **global_args
    )
    with pytest.raises(ValueError, match="Invalid --prefix"):
        run_cli("partition", *args.split(" "))


def test_spinglass_is_rejected_before_any_work(tmp_path, monkeypatch, run_cli):
    """spinglass is gone: refuse it up front, not after miComplete has run."""

    def not_reached(*args, **kwargs):
        raise AssertionError("recursive decontamination should not start")

    monkeypatch.setattr(mtc.mtv, "recursive_decontamination", not_reached)
    args = ("map.metacool -a {SUBSET_FASTA} -o {OUT} -T {TMP} -A spinglass").format(
        OUT=tmp_path / "out", TMP=tmp_path / "tmp", **global_args
    )
    result = run_cli("validation", *args.split(" "), exit_code=2)
    assert "'spinglass' is not one of 'louvain', 'leiden'" in result.output
    assert not (tmp_path / "out").exists()
    assert not (tmp_path / "tmp").exists()


# Argument checks: each command refuses inconsistent options before working.
# The map of the subset has no n_restriction_sites or depth column.

NETWORK_ERRORS = {
    "RS without enzyme": ["-n", "RS"],
    "theoritical_hit without enzyme": ["-n", "theoritical_hit", "-d", "depth.txt"],
    "abundance without depth": ["-n", "abundance"],
    "theoritical_hit without depth": ["-n", "theoritical_hit", "-e", "DpnII"],
    "assembly not a fasta": ["-a", "missing.fa"],
}


@pytest.mark.parametrize("case", list(NETWORK_ERRORS))
def test_network_argument_errors(case, a_map, tmp_path, run_cli):
    args = [a_map(), "-o", str(tmp_path / "out"), "-T", str(tmp_path / "tmp"), *NETWORK_ERRORS[case]]
    if "-a" not in args:
        args += ["-a", global_args["SUBSET_FASTA"]]
    with pytest.raises(ValueError):
        run_cli("network", *args)


# Unknown values are refused while the command line is read: nothing runs.
NETWORK_BAD_CHOICES = {
    "unknown normalization": ["-n", "cosine"],
}


@pytest.mark.parametrize("case", list(NETWORK_BAD_CHOICES))
def test_network_bad_choices(case, tmp_path, run_cli):
    args = ["map.metacool", "-a", global_args["FASTA"], "-o", str(tmp_path / "out"), "-T", str(tmp_path / "tmp"),
            *NETWORK_BAD_CHOICES[case]]  # fmt: skip
    result = run_cli("network", *args, exit_code=2)
    assert f"'{NETWORK_BAD_CHOICES[case][-1]}' is not one of" in result.output
    assert not (tmp_path / "out").exists()
    assert not (tmp_path / "tmp").exists()


PIPELINE_ERRORS = {
    "RS without enzyme": ["-m", "RS"],
    "abundance without depth": ["-m", "abundance"],
    "assembly not a fasta": ["-a", "missing.fa"],
}


@pytest.mark.parametrize("case", list(PIPELINE_ERRORS))
def test_pipeline_argument_errors(case, a_map, tmp_path, run_cli):
    args = [a_map(), "-o", str(tmp_path / "out"), "-T", str(tmp_path / "tmp"), *PIPELINE_ERRORS[case]]
    if "-a" not in args:
        args += ["-a", global_args["SUBSET_FASTA"]]
    with pytest.raises(ValueError):
        run_cli("pipeline", *args)


PIPELINE_BAD_CHOICES = {
    "unknown algorithm": ["-A", "spinglass"],
    "unknown normalization": ["-m", "cosine"],
}


@pytest.mark.parametrize("case", list(PIPELINE_BAD_CHOICES))
def test_pipeline_bad_choices(case, tmp_path, run_cli):
    args = ["map.metacool", "-a", global_args["FASTA"], "-o", str(tmp_path / "out"), "-T", str(tmp_path / "tmp"),
            *PIPELINE_BAD_CHOICES[case]]  # fmt: skip
    result = run_cli("pipeline", *args, exit_code=2)
    assert f"'{PIPELINE_BAD_CHOICES[case][-1]}' is not one of" in result.output
    assert not (tmp_path / "out").exists()


@pytest.mark.parametrize("existing", [os.path.join("fasta", "mags_with-mges"), os.path.join("fasta", "mags"), "cool"])
def test_pipeline_refuses_existing_outputs(existing, a_map, tmp_path, run_cli, logged):
    """A directory of the outputs of an earlier run (its final clusters, its MAGs,
    their cool files) is refused without -F, named in the log."""
    (tmp_path / "out" / existing).mkdir(parents=True)
    args = [a_map(), "-a", global_args["SUBSET_FASTA"], "-o", str(tmp_path / "out"), "-T", str(tmp_path / "tmp")]
    with pytest.raises(ValueError):
        run_cli("pipeline", *args)
    message = f"{tmp_path / 'out' / existing} already existed. Remove directory or use -F argument to overwrite it."
    assert ("ERROR", message) in logged()


def test_pipeline_force_replaces_outputs(a_map, network_from_a_map, tmp_path, run_cli, logged):
    """-F replaces the directories of the outputs of an earlier run, once the
    network is built, and leaves a directory that no version writes any more."""
    stale = [tmp_path / "out" / name / "stale" for name in [os.path.join("fasta", "mags_with-mges"), "cool"]]
    for path in stale:
        path.parent.mkdir(parents=True)
        path.write_text("an earlier run's\n")
    (tmp_path / "out" / "overlapping_clusters").mkdir(parents=True)
    (tmp_path / "out" / "overlapping_clusters" / "earlier.fa").write_text(">old\nA\n")
    args = [a_map(), "-a", global_args["SUBSET_FASTA"], "-F", "-o", str(tmp_path / "out"), "-T", str(tmp_path / "tmp")]
    with pytest.raises(RuntimeError, match=r"^network built$"):
        run_cli("pipeline", *args)
    assert not any(path.exists() for path in stale) and all(path.parent.is_dir() for path in stale)
    assert (tmp_path / "out" / "overlapping_clusters" / "earlier.fa").exists()
    assert not [message for _, message in logged() if message.startswith("Removed ")]


@pytest.mark.parametrize("existing", [os.path.join("fasta", "mags_with-mges")])
def test_validation_refuses_existing_outputs(existing, a_network_map, tmp_path, run_cli, logged):
    (tmp_path / "out" / existing).mkdir(parents=True)
    args = ("{MAP} -a {SUBSET_FASTA} -o {OUT} -T {TMP}").format(
        MAP=_partitioned(a_network_map(), tmp_path, run_cli), OUT=tmp_path / "out", TMP=tmp_path / "tmp", **global_args
    )
    with pytest.raises(ValueError):
        run_cli("validation", *args.split(" "))
    message = f"{tmp_path / 'out' / existing} already existed. Remove directory or use -F argument to overwrite it."
    assert ("ERROR", message) in logged()


def test_partition_prefix_names_the_clusters(metagenome_network, tmp_path, run_cli):
    """The --prefix names the overlapping clusters that partition MAP stores in
    the map; an unknown algorithm is refused before anything is written."""
    import metacooler

    metacool = shutil.copyfile(metagenome_network["map"], tmp_path / "network.metacool")
    before = Path(metacool).read_bytes()
    args = [str(metacool), "-o", str(tmp_path / "out"), "-T", str(tmp_path / "tmp"), "-i", "5", "-p", "sample-1"]
    run_cli("partition", *args, "-A", "spinglass", exit_code=2)
    assert Path(metacool).read_bytes() == before and not (tmp_path / "out").exists()
    run_cli("partition", *args)
    clusters = metacooler.MetaCooler(str(tmp_path / "out" / "network.metacool")).clusters
    overlapping = list(clusters.name[clusters["round"] == "overlapping"])
    assert overlapping and all(name.startswith("sample-1_metator_") and name.endswith("_00000") for name in overlapping)
    assert all(name.startswith("core_") for name in clusters.name[clusters["round"] == "core"])


# ---------------------------------------------------------------------------
# The sequences of the contigs that a map stores
# ---------------------------------------------------------------------------
def _with_sequences(metacool, assembly, bases=True):
    """The map metacool, the sequences of its contigs stored in it from the
    assembly, as hicstuff pipeline -M metacool stores them: their bases, or
    without bases the md5 of each alone."""
    metacooler.write_sequences(str(metacool), str(assembly), bases=bases)
    return metacool


def _records(path):
    """The bases of each record of a FASTA file, by name."""
    records = {}
    for block in Path(path).read_text().split(">")[1:]:
        head, _, body = block.partition("\n")
        records[head.split()[0]] = "".join(body.split())
    return records


def _stores(metacool):
    """What a map stores of the sequences of its contigs: "bases", "md5" or
    None."""
    sequences = metacooler.MetaCooler(str(metacool)).sequences
    return None if sequences is None else "bases" if sequences.has_bases else "md5"


def test_network_reads_the_sequences_that_its_map_stores(a_map, tmp_path, run_cli):
    """From a map that stores the sequences of its contigs, network needs no
    assembly: it measures the same contig data on them as on the assembly,
    which it checks against them when given, and the map that it writes keeps
    them, with or without --no-sequences."""
    given = _with_sequences(a_map(), global_args["SUBSET_FASTA"])
    tables = {}
    for name, options in [("with", ["-a", global_args["SUBSET_FASTA"]]), ("without", []), ("md5", ["--no-sequences"])]:
        out = tmp_path / name
        run_cli("network", given, *options, "-e", "HindIII,DpnII", "-o", out, "-T", tmp_path / "tmp")
        written = out / Path(given).name
        tables[name] = mtn.map_contig_table(str(written))
        assert _stores(written) == "bases"
    pd.testing.assert_frame_equal(tables["with"], tables["without"])
    pd.testing.assert_frame_equal(tables["with"], tables["md5"])


def test_network_stores_the_sequences_of_the_assembly(a_map, tmp_path, run_cli, logged):
    """From a map that stores none, the map that network writes stores the
    sequences of its contigs, from the assembly; with --no-sequences, the md5
    of each alone; a map that stores their md5s alone takes their bases."""
    given = a_map()
    assert _stores(given) is None
    for name, options, stored in [("bases", [], "bases"), ("md5", ["--no-sequences"], "md5")]:
        out = tmp_path / name
        run_cli("network", given, "-a", global_args["SUBSET_FASTA"], *options, "-o", out, "-T", tmp_path / "tmp")
        written = out / Path(given).name
        assert _stores(written) == stored
    sequences = metacooler.MetaCooler(str(tmp_path / "bases" / Path(given).name)).sequences
    assert sequences.fetch() == _records(global_args["SUBSET_FASTA"])
    what = "md5s of the sequences"
    assert any(
        level == "INFO" and f"and the {what} of its contigs, from {global_args['SUBSET_FASTA']}." in message
        for level, message in logged()
    )
    # From the map of md5s: their bases.
    md5 = tmp_path / "md5" / Path(given).name
    run_cli("network", md5, "-a", global_args["SUBSET_FASTA"], "-o", tmp_path / "again", "-T", tmp_path / "tmp")
    assert _stores(tmp_path / "again" / Path(given).name) == "bases"


def test_network_from_pairs_stores_the_sequences_of_the_assembly(tmp_path, run_cli):
    """The map that network makes from pairs files stores the sequences of its
    contigs, from the assembly, which it needs: without it, the run is a
    usage error, before anything is made."""
    out = tmp_path / "out"
    result = run_cli("network", global_args["SUBSET_PAIRS"], "-o", out, "-T", tmp_path / "tmp", exit_code=2)
    assert "Missing option '-a' / '--assembly': the run makes its map from" in result.output
    assert not out.exists()
    for name, options, stored in [("bases", [], "bases"), ("md5", ["--no-sequences"], "md5")]:
        out = tmp_path / name
        run_cli("network", global_args["SUBSET_PAIRS"], "-a", global_args["SUBSET_FASTA"], *options, "-o", out,
                "-T", tmp_path / "tmp")  # fmt: skip
        assert _stores(out / "subset.assembly.metacool") == stored


def _run_map(command, a_network_map, tmp_path, run_cli):
    """A map of the subset that a run of command reads: with its network, and,
    for validation, the partition that partition stored in it (see
    _partitioned); its options too (the MGE list of mge: its first contig)."""
    metacool = a_network_map()
    if command == "validation":
        metacool = _partitioned(metacool, tmp_path, run_cli)
    mges = tmp_path / "mges.txt"
    mges.write_text(f"{next(iter(_records(global_args['SUBSET_FASTA'])))}\n")
    return metacool, ["-m", mges] if command == "mge" else []


@pytest.mark.parametrize("command", ["network", "pipeline", "validation", "markers", "mge"])
def test_a_run_without_the_assembly_from_a_map_that_stores_no_bases(command, a_network_map, tmp_path, run_cli, logged):
    """Without the assembly, a run from a map that stores no bases of its
    contigs, none or their md5s alone, is refused before any work, with the
    reason logged as an error, and how to store them."""
    source, options = _run_map(command, a_network_map, tmp_path, run_cli)
    for stores, held in [(None, "no sequences of its contigs"), ("md5", "the md5s of its contigs alone")]:
        metacool = Path(shutil.copyfile(source, tmp_path / f"{stores}.metacool"))
        if stores == "md5":
            _with_sequences(metacool, global_args["SUBSET_FASTA"], bases=False)
        before = Path(metacool).read_bytes()
        out = tmp_path / f"{command}-{stores}"
        with pytest.raises(mtmc.MetacoolError) as error:
            run_cli(command, metacool, *options, "-o", out, "-T", tmp_path / "tmp")
        assert str(error.value) == (
            f"{metacool} holds {held}: give the assembly that the map was made from (-a), or store the sequences of "
            f"its contigs in it first ({mtmc.ADD_SEQUENCES})."
        )
        assert ("ERROR", str(error.value)) in logged()
        assert Path(metacool).read_bytes() == before


@pytest.mark.parametrize("command", ["network", "pipeline", "validation", "markers", "mge", "export"])
@pytest.mark.parametrize("bases", [True, False], ids=["bases", "md5"])
def test_a_run_refuses_an_assembly_of_other_bases_than_its_map(command, bases, a_network_map, tmp_path, run_cli, logged):
    """An assembly whose bases are not those whose md5s the map records, with
    their bases or alone, is refused before any work, naming the contigs."""
    metacool, options = _run_map(command, a_network_map, tmp_path, run_cli)
    _with_sequences(metacool, global_args["SUBSET_FASTA"], bases=bases)
    records = _records(global_args["SUBSET_FASTA"])
    name = next(iter(records))
    changed = records[name][:-1] + ("A" if records[name][-1].upper() != "A" else "C")
    other = tmp_path / "other.fa"
    other.write_text("".join(f">{n}\n{changed if n == name else sequence}\n" for n, sequence in records.items()))
    before = Path(metacool).read_bytes()
    with pytest.raises(mtmc.MetacoolError) as error:
        run_cli(command, metacool, "-a", other, *options, "-o", tmp_path / "out", "-T", tmp_path / "tmp")
    assert str(error.value) == (
        f"{metacool} is not a contact map of the contigs of the assembly {other}: 1 of its contig(s) have other bases "
        f"in it than those whose md5s the map records: {name!r}. Give the assembly that the map was made from."
    )
    assert ("ERROR", str(error.value)) in logged()
    assert Path(metacool).read_bytes() == before


def test_pipeline_and_export_from_the_sequences_that_the_map_stores(a_map, tmp_path, run_cli):
    """From a map that stores the sequences of its contigs, pipeline and export
    need no assembly: the FASTA files of the clusters and of the MAGs hold the
    bases of the assembly, each record its contig's."""
    metacool = _with_sequences(a_map(), global_args["SUBSET_FASTA"])
    out = tmp_path / "out"
    run_cli("pipeline", metacool, "-F", "-o", out, "-s", "30000", "-e", "HindIII,DpnII", "-T", tmp_path / "tmp")
    assembly = _records(global_args["SUBSET_FASTA"])
    written = out / Path(metacool).name
    assert _stores(written) == "bases"
    mc = metacooler.MetaCooler(str(written))
    mags = sorted(set(mc.genomes.name) - {"__unbinned__"})
    assert mags
    for mag in mags:
        records = _records(out / "fasta" / "mags_with-mges" / f"{mag}.fa")
        assert records and records == {name: assembly[name] for name in records}
        assert _records(out / "fasta" / "mags" / f"{mag}.fa") == records
    # export, without the assembly too: the same FASTA files.
    again = tmp_path / "again"
    run_cli("export", written, "-o", again, "-T", tmp_path / "tmp-export")
    for mag in mags:
        assert _records(again / "fasta" / "mags_with-mges" / f"{mag}.fa") == _records(
            out / "fasta" / "mags_with-mges" / f"{mag}.fa"
        )
