"""The report of a run (metator.report, metator report): what the map of its
clusters holds, digested, as <name>.report.txt, .report_mqc.yaml and .report.html, on a
pipeline --mges run of the mock community (stub miComplete, and stub marker
genes)."""

import dataclasses
import json
import os
import random
import re
import shutil
import sys

import metacooler
import numpy as np
import pandas as pd
import pytest
import yaml
from click.testing import CliRunner

import metator.cli as mtcli
import metator.dump as mtd
import metator.markers as mtmk
import metator.metacool as mtmc
import metator.network as mtn
import metator.outputs as mto
import metator.report as mtr
import metator.validation as mtv
from metator._report import format_value, json_ready
from metator.cli import cli
from tests import synthetic
from tests.logs import logs
from tests.maps import contig_map


def _with_markers(metagenome):
    """metator.cli.find_markers, but the marker genes of the random sequences of
    the mock community (none) with those of two final clusters, on contigs of
    no MGE, which the step mge leaves where they are: every marker of Bact105
    once on the first (an HQ MAG), and on the second those of the first
    markers of Bact105 that weigh 0.8 together (an MQ MAG)."""
    find_markers = mtcli.find_markers
    mges = set(metagenome.truth.Name[metagenome.truth.Kind == "mge"])

    def found(metacool, mc, sequences, threads, *args):
        markers = find_markers(metacool, mc, sequences, threads, *args)
        names, genomes = mtmc.map_assignment(mc)
        clusters = [genome for genome in dict.fromkeys(genomes) if genome != mtmc.UNBINNED_GENOME]
        bacteria = mtmk.marker_set("Bact105")
        weights = np.cumsum(bacteria.weights)
        sets = {clusters[0]: bacteria.markers, clusters[1]: bacteria.markers[: int(np.searchsorted(weights, 0.8)) + 1]}
        rows = []
        for cluster, markers_of in sets.items():
            contigs = [name for name, genome in zip(names, genomes, strict=True) if genome == cluster and name not in mges]
            rows += [(contigs[k % len(contigs)], "Bact105", marker, 1) for k, marker in enumerate(markers_of)]
        position = {name: k for k, name in enumerate(names.tolist())}
        rows.sort(key=lambda row: (position[row[0]], row[2]))
        hits = pd.DataFrame(rows, columns=["contig", "set", "marker", "count"])
        return dataclasses.replace(markers, hits=pd.concat([markers.hits, hits], ignore_index=True))

    return found


@pytest.fixture(scope="module")
def run(metagenome, metagenome_files, tmp_path_factory):
    """A pipeline --mges run on the mock community, with a stub miComplete, and
    the marker genes of an HQ and an MQ MAG (see _with_markers): its output
    directory, its map and its log. Read only."""
    directory = tmp_path_factory.mktemp("report")

    def micomplete(fasta_dir, outfile, threads):
        synthetic.write_micomplete_summary(fasta_dir, outfile, metagenome)
        with open(outfile) as summary:
            lines = [line.split("\t") for line in summary.read().splitlines()]
        lines[4][lines[3].index("Weighted completeness")] = "0.8951"
        with open(outfile, "w") as summary:
            summary.write("".join("\t".join(line) + "\n" for line in lines))

    contig_data = mtn.create_contig_data(str(metagenome_files["assembly"]), str(metagenome_files["depth"]), "DpnII")
    metacool = contig_map(metagenome_files["pairs"], contig_data, directory / "sample.metacool", assembly_name="synthetic")
    truth = metagenome.truth
    mges = directory / "mges.txt"
    mges.write_text("".join(f"{name}\n" for name in truth.Name[truth.Kind == "mge"]))
    out = directory / "out"
    args = ["pipeline", str(metacool), "-a", str(metagenome_files["assembly"]), "-o", str(out), "-T", str(directory / "tmp"),
            "-s", "20000", "-i", "10", "-j", "5", "--mges", str(mges), "--seed", "3"]  # fmt: skip
    with pytest.MonkeyPatch.context() as monkeypatch:
        monkeypatch.setattr("metator.validation.micomplete_quality", micomplete)
        monkeypatch.setattr(mtcli, "find_markers", _with_markers(metagenome))
        monkeypatch.setattr(sys, "argv", ["metator", *args])
        random.seed(0)
        result = CliRunner().invoke(cli, args, catch_exceptions=False)
    assert result.exit_code == 0, result.output
    (log,) = logs(out, "pipeline")
    return {"out": out, "map": out / metacool.name, "log": log.read_text(), "assembly": metagenome_files["assembly"]}


#: The report of the run, named after its map, sample.metacool.
TXT, HTML, MQC = mtr.report_files("sample")


def _read(run):
    """The map of the run, as metator report reads it."""
    return mtd.read_run(str(run["map"]))


def test_the_report_is_the_run(run):
    """The numbers of the report are those of the run: its contigs, its rounds,
    its final clusters by quality class, from the quality that metacooler
    computes of each from the marker genes of its contigs, which the
    validation found in them (an HQ and an MQ MAG), its MAGs, its MGE clusters
    and their hosts, as host counted them."""
    mc, stored = _read(run)
    report = mtr.collect(str(run["map"]), mc, stored)
    sections, tables = report.sections, report.tables
    assert sections["report"]["sample"] == "sample" and sections["report"]["format_version"] == mtr.FORMAT_VERSION
    assert sections["run"]["steps"] == "network,partition,validation,markers,mge,host,dendrogram"
    # The dendrograms of the step dendrogram, which records no entry: the
    # trees that the map holds, and how metacooler computed them.
    trees = mc.dendrograms
    assert sections["dendrograms"] == {
        "genome_tree_leaves": next(tree.n_leaves for tree in trees if tree.level == "genome"),
        "contig_trees": sum(tree.level == "contig" for tree in trees),
    }
    assert sections["dendrograms"]["contig_trees"] > 0 and "dendrogram" not in sections["commands"]
    assert (sections["run"]["dendrogram_method"], sections["run"]["dendrogram_distance"]) == (
        mc.dendrogram_parameters["method"], mc.dendrogram_parameters["distance"])  # fmt: skip
    assert sections["run"]["size_bp"] == 20000 and sections["run"]["normalization"] == "empirical_hit"
    assert sections["run"]["seed"] == sections["run"]["rec_seed"] == 3
    # The marker genes of the contigs, found in the final clusters by the
    # validation, before the step mge made MGE genomes of some of their
    # contigs, as the run said once.
    assert sections["run"]["markers_predate_genomes"] is True
    log = run["log"]
    assert log.count("which predate its new genomes") == 1
    assert log.index("] validation: ") < log.index("] mge: ") < log.index("which predate its new genomes")
    lengths = mc.contigs["length"].to_numpy()
    assert sections["contigs"]["contigs"] == len(lengths) and sections["contigs"]["contigs_bp"] == lengths.sum()
    ordered = np.sort(lengths)[::-1]
    assert sections["contigs"]["contig_n50_bp"] == ordered[np.argmax(np.cumsum(ordered) >= ordered.sum() / 2)]
    # The quality classes, from the quality that metacooler computes of the
    # final clusters.
    stats = mc.cluster_stats("final")
    classes = [mtv.bin_quality(*row) for row in zip(stats["weighted_completeness"], stats["weighted_redundancy"], strict=True)]
    keys = {"HQ": "hq_mags", "MQ": "mq_mags", "LQ": "lq_mags", "Contaminated": "contaminated_mags", "Other": "other_clusters"}
    assert {key: classes.count(label) for label, key in keys.items()} == {key: sections["clusters"][key] for key in keys.values()}
    assert sections["clusters"]["hq_mags"] == sections["clusters"]["mq_mags"] == 1
    assert sections["clusters"]["final_clusters"] == len(stats)
    # The rounds, the MAGs, the MGE clusters and their hosts.
    assert tables["rounds"]["round"].tolist() == [entry["name"] for entry in mc.cluster_rounds]
    assert sorted(tables["mags"]["name"]) == sorted(mto.map_mags(mc))
    assert (tables["mags"]["quality"] == "MQ").sum() == (tables["mags"]["quality"] == "HQ").sum() == 1
    (hosts,) = re.findall(r"([0-9]+) MGE clusters and ([0-9]+) MAGs: ([0-9]+) MGE clusters with one host", run["log"])[-1:]
    assert sections["mges"]["mge_clusters"] == int(hosts[0]) == len(tables["mge_clusters"])
    assert sections["hosts"]["mge_clusters_with_one_host"] == int(hosts[2])
    assert len(tables["hosts"]) == sum(len(hosted) for hosted in mto.hosted_mges(str(run["map"]), mc).values())


def test_report_txt_reads_back(run):
    """report.txt, as the run wrote it, reads back (see metator.report.read_txt):
    its sections, key by key, and its tables, row by row, every field one
    token, as MultiQC or a script splits them."""
    sections, tables = mtr.read_txt(run["out"] / TXT)
    assert list(sections) == ["report", "run", "contigs", "contacts", "clusters", "mges", "hosts", "dendrograms", "commands"]
    assert sections["report"]["format_version"] == str(mtr.FORMAT_VERSION) and sections["report"]["sample"] == "sample"
    assert sections["clusters"]["mq_mags"] == "1"
    assert sections["commands"]["validation"].startswith("metator pipeline ")
    assert list(tables) == ["rounds", "mags", "mge_clusters", "hosts"]
    assert list(tables["mags"].columns) == list(mtr.MAG_COLUMNS)
    mc, stored = _read(run)
    report = mtr.collect(str(run["map"]), mc, stored)
    for name, table in report.tables.items():
        assert len(tables[name]) == len(table), name
    text = (run["out"] / TXT).read_text()
    assert text.startswith("# metaTOR report of sample\n")


def test_report_mqc_yaml(run):
    """report_mqc.yaml is MultiQC's custom content: a General Statistics row for
    the run, named after its map, which multiqc aggregates over runs (the same
    id for every run)."""
    content = yaml.safe_load((run["out"] / MQC).read_text())
    assert content["id"] == "metator" and content["plot_type"] == "generalstats"
    (row,) = content["data"].values()
    assert list(content["data"]) == ["sample"]
    assert [next(iter(column)) for column in content["pconfig"]] == list(row)
    assert row["mq_mags"] == 1 and row["mge_clusters"] == 2 and 0 < row["trans_contig_ratio"] < 1


def test_report_html(run):
    """report.html, from its template: the page of the run, its plots as Plotly
    figures in JSON (without NaN, which JSON.parse refuses), drawn by
    plotly.js from its CDN, a row per MAG in its table, and links to the
    outputs of the run that are beside it."""
    page = (run["out"] / HTML).read_text()
    assert f'<script src="{mtr.PLOTLY_JS}"' in page and "{{" not in page and "{%" not in page
    assert "The dendrograms of the map (metacooler dendrogram, the step dendrogram of pipeline): its " in page
    (figures,) = re.findall(r'<script id="cx-report-figures" type="application/json">(.*?)</script>', page, re.S)
    figures = json.loads(figures, parse_constant=lambda name: pytest.fail(f"{name} in the figures"))
    assert set(figures) == {"plot-quality", "plot-classes", "plot-rounds", "plot-lengths", "plot-contigs", "plot-contacts",
                            "plot-heatmap", "plot-hosts"}  # fmt: skip
    assert {trace["type"] for figure in figures.values() for trace in figure["data"]} == {
        "scatter", "bar", "scattergl", "heatmap", "sankey"}  # fmt: skip
    # The lengths of the contigs, binned: a count per bin, of every contig.
    lengths = figures["plot-lengths"]["data"]
    assert sum(count or 0 for trace in lengths for count in trace["y"]) == len(_read(run)[0].contigs)
    places = re.findall(r'<div class="cx-report__plot" id="([a-z-]+)" data-figure>', page)
    assert places and all(place in figures for place in places)
    mc = _read(run)[0]
    for mag in mto.map_mags(mc):
        assert f"<td>{mag}</td>" in page and f'href="{os.path.join(mto.MAGS_DIR, mag)}.fa"' in page
    for link in re.findall(r'href="([^"#][^"]*)"', page):
        assert link.startswith("https://") or (run["out"] / link).exists(), link


def test_each_writer_writes_what_write_report_writes(run, tmp_path):
    """write_txt, write_mqc and write_html, a file each, write the bytes that
    write_report writes (chromokit's report kit writes them all): the page
    links to the other two files once they are beside it."""
    report = mtr.collect(str(run["map"]), *_read(run))
    together = mtr.write_report(report, str(tmp_path / "together"))
    apart = tmp_path / "apart"
    apart.mkdir()
    txt, html, mqc = (str(apart / name) for name in mtr.report_files(report.sample))
    mtr.write_txt(report, txt)
    mtr.write_mqc(report, mqc)
    mtr.write_html(report, html, str(apart))
    for path, alone in zip(together, (txt, html, mqc), strict=True):
        with open(path, "rb") as written, open(alone, "rb") as separately:
            assert written.read() == separately.read(), os.path.basename(path)


def test_the_report_of_a_map_alone(run, tmp_path, run_cli):
    """metator report MAP -o DIR writes the report in DIR from the map alone,
    and the log; again, refused without -F, the report left as it was, and
    replaced with it. Without the outputs of the run beside it, its page
    links to none of them."""
    out = tmp_path / "report"
    run_cli("report", run["map"], "-o", out)
    assert sorted(path.name for path in out.iterdir() if not path.name.endswith(".log")) == sorted([TXT, HTML, MQC])
    (log,) = logs(out, "report")
    assert re.fullmatch(r"sample\.metator_[0-9]{14}\.log", log.name)
    assert "fasta" not in (out / HTML).read_text().split('<section id="files"')[1]
    before = (out / TXT).read_text()
    with pytest.raises(ValueError):
        run_cli("report", run["map"], "-o", out)
    assert (out / TXT).read_text() == before
    run_cli("report", run["map"], "-o", out, "-F")
    assert mtr.read_txt(out / TXT)[0]["clusters"] == mtr.read_txt(run["out"] / TXT)[0]["clusters"]


@pytest.mark.parametrize("case", ["no clusters", "a directory as report.html"])
def test_report_refusals(case, run, metagenome_files, tmp_path, run_cli):
    """What metator report refuses, before it writes anything: a map without the
    clusters of a validation, as metator dump refuses it; a directory where a
    file of the report goes, with or without -F."""
    out = tmp_path / "report"
    metacool = run["map"]
    if case == "no clusters":
        contig_data = mtn.create_contig_data(str(metagenome_files["assembly"]), str(metagenome_files["depth"]), "DpnII")
        metacool = contig_map(metagenome_files["pairs"], contig_data, tmp_path / "contigs.metacool")
        message = f"{metacool} holds no clusters of a validation: it lacks"
    else:
        (out / HTML).mkdir(parents=True)
        message = f"{out / HTML} is a directory, where the run writes its report"
    with pytest.raises(ValueError):
        run_cli("report", metacool, "-o", out, "-F")
    (log,) = logs(out, "report")
    assert f"ERROR :: {message}" in log.read_text()
    assert not (out / TXT).exists()


def test_export_writes_the_report(run, tmp_path, run_cli, logged):
    """metator export writes the report with the other outputs, last, and links
    them; the report of an earlier run there is refused without -F."""
    out = tmp_path / "exported"
    out.mkdir()
    (out / TXT).write_text("an earlier report\n")
    with pytest.raises(ValueError):
        run_cli("export", run["map"], "-a", run["assembly"], "-o", out, "-T", tmp_path / "tmp")
    assert (out / TXT).read_text() == "an earlier report\n"
    assert not (out / "cool").exists()
    run_cli("export", run["map"], "-a", run["assembly"], "-o", out, "-T", tmp_path / "tmp", "-F")
    assert all((out / name).exists() for name in (TXT, HTML, MQC))
    assert mtr.read_txt(out / TXT)[1]["mags"].equals(mtr.read_txt(run["out"] / TXT)[1]["mags"])
    assert 'href="cool/' in (out / HTML).read_text()


def test_sample_name():
    """The name of a run in its report: its map without .metacool, or the entry
    of a collection."""
    assert mtr.sample_name("binning/sample.metacool") == "sample"
    assert mtr.sample_name("runs.mmetacool::entries/sample_2") == "sample_2"
    assert mtr.sample_name("map") == "map"
    assert mtr.report_files("sample") == ("sample.report.txt", "sample.report.html", "sample.report_mqc.yaml")


def test_a_report_without_mges(run, tmp_path):
    """A map without MGE clusters (that of the validation of the run, before its
    steps mge and host): its report has no section mges nor hosts, and its
    page none of their plots."""
    metacool = tmp_path / "clusters.metacool"
    shutil.copyfile(run["map"], metacool)
    # The map as the validation left it: the round mge, the MGE genomes and
    # the hosts dropped, as validation drops them when it runs again.
    import metator.clusters as mtcl

    mc = metacooler.MetaCooler(str(metacool))
    keep = [entry for entry in mc.cluster_rounds if entry["name"] != mtcl.MGE]
    clusters, members = mtmc.map_rounds(mc)
    metacooler.write_clusters(str(metacool), keep, clusters[clusters["round"] != mtcl.MGE], members[members["round"] != mtcl.MGE])
    mc, stored = mtd.read_run(str(metacool))
    report = mtr.collect(str(metacool), mc, stored)
    assert "mges" not in report.sections and "hosts" not in report.sections
    assert "mge_clusters" not in report.tables and "plot-hosts" not in mtr.figures(report)
    mtr.write_report(report, str(tmp_path / "out"))
    page = (tmp_path / "out" / "clusters.report.html").read_text()
    assert 'id="mges"' not in page and "plot-hosts" not in page


def test_a_report_before_host(run, tmp_path, run_cli, logged):
    """A map whose MGE clusters have no hosts yet (metator mge ran on it again,
    which drops the hosts of the round mge that it replaces, and metator host
    did not): its report has the section mges but not hosts, no table of the
    hosts, its MGE clusters NA hosts, and the run no thresholds of host. The
    run keeps the marker genes of the contigs, which predate the MGE genomes
    that it makes again, as it says once, and the dendrograms, as the genomes
    of the contigs are those they were computed from; without them, the
    report has no step dendrogram."""
    metacool = tmp_path / "mges.metacool"
    shutil.copyfile(run["map"], metacool)
    mges = run["out"].parent / "mges.txt"
    run_cli("mge", metacool, "-a", run["assembly"], "-m", mges, "--reassign", "--inplace", "-o", tmp_path / "out",
            "-T", tmp_path / "tmp")  # fmt: skip
    assert len([message for _, message in logged() if f"{metacool} keeps the marker genes" in message]) == 1
    mc, stored = mtd.read_run(str(metacool))
    assert not mtmc.holds_hosts(mc)
    report = mtr.collect(str(metacool), mc, stored)
    assert "mges" in report.sections and "hosts" not in report.sections and "hosts" not in report.tables
    # mge --reassign made the same MGE genomes again: the genomes of the
    # contigs did not change, and metacooler kept the dendrograms, which still
    # describe the map, as the report says.
    assert "dendrogram" in report.sections["run"]["steps"].split(",") and "dendrograms" in report.sections
    # Without them (an edit that changes what they were computed from drops
    # them), the step dendrogram is no step of the map any more.
    assert metacooler.drop_dendrograms(str(metacool))
    report = mtr.collect(str(metacool), *mtd.read_run(str(metacool)))
    assert "dendrogram" not in report.sections["run"]["steps"].split(",")
    assert "dendrograms" not in report.sections and "dendrogram_method" not in report.sections["run"]
    assert report.sections["mges"]["mge_clusters"] == len(report.tables["mge_clusters"]) > 0
    assert report.tables["mge_clusters"]["n_hosts"].isna().all()
    assert "host_min_share_pct" not in report.sections["run"]
    assert "plot-hosts" not in mtr.figures(report)


def test_the_report_of_a_map_with_scaffolds(run, tmp_path):
    """The scaffolds of the MAGs that metator scaffolds stored in the map (its
    /scaffolds group, and its scaffolds entry): the step scaffolds last of the
    steps of the run, how the scaffolds were made, its command line; the
    section scaffolds, summed over the MAGs, by their status; their columns
    in the table of the MAGs, as metacooler reads them; and on the page, the
    section, the plot of the N50 of the scaffolds of each scaffolded MAG
    against that of its contigs, a column per MAG, and links to the
    scaffolds that are beside it. The report of the run, without them, has
    none of these (see test_report_txt_reads_back, test_report_html)."""
    import metator.scaffold as mtsc

    metacool = tmp_path / "sample.metacool"
    shutil.copyfile(run["map"], metacool)
    mc = mtmc.open_map(str(metacool))
    contigs = mc.contigs.assign(genome=mc.genomes["name"].astype(str).to_numpy()[mc.contigs["genome_id"].to_numpy()])
    mags = sorted(mto.map_mags(mc), key=lambda mag: -(contigs["genome"] == mag).sum())
    assert len(mags) >= 4 and (contigs["genome"] == mags[0]).sum() >= 2
    # mags[0]: its first two contigs joined, the junction between them, a
    # circular scaffold; mags[1]: a scaffold per contig; mags[2]: refine
    # stopped on it; the others, skipped.
    joined, apart, failed, *skipped = mags
    pieces, lengths = [], {}
    for mag in (joined, apart):
        part = contigs[contigs["genome"] == mag]
        numbers = [1, *range(1, len(part))] if mag == joined else range(1, len(part) + 1)
        gaps = [0, 6, *[0] * (len(part) - 2)] if mag == joined else [0] * len(part)
        for name, length, number, gap in zip(part["name"].astype(str), part["length"], numbers, gaps, strict=True):
            pieces.append((f"{mag}_scaffold_{number}", name, 0, int(length), 1, gap))
            lengths.setdefault(mag, {}).setdefault(number, 0)
            lengths[mag][number] += int(length) + gap
    genomes = [(joined, mtsc.SCAFFOLDED, ""), (apart, mtsc.SCAFFOLDED, ""), (failed, mtsc.FAILED, "refine stopped")]
    genomes += [(mag, mtsc.SKIPPED, "no contig long enough") for mag in skipped]
    entry = {"version": "test", "command": "metator scaffolds sample.metacool -a assembly.fa", "parameters": {},
             "instagraal": "0.3.0", "contacts": "pairs", "enzyme": "DpnII", "junction": "NNNNNN", "binsize": mtsc.BINSIZE}  # fmt: skip
    scaffolds = mtmc.Scaffolds(
        pd.DataFrame(pieces, columns=["scaffold", "contig", "start", "end", "orientation", "gap"]),
        [f"{joined}_scaffold_1"],
        pd.DataFrame(genomes, columns=["genome", "status", "reason"]),
        entry,
    )
    mtmc.write_map(str(metacool), str(metacool), scaffolds=scaffolds, force=True)
    n50 = {mag: mtr._n50(pd.Series(list(lengths[mag].values())))[0] for mag in (joined, apart)}
    largest = {mag: max(lengths[mag].values()) for mag in (joined, apart)}

    mc, stored = mtd.read_run(str(metacool))
    report = mtr.collect(str(metacool), mc, stored)
    sections, tables = report.sections, report.tables
    assert sections["run"]["steps"] == "network,partition,validation,markers,mge,host,dendrogram,scaffolds"
    assert [sections["run"][key] for key in ("scaffold_contacts", "scaffold_junction_bp", "instagraal_version")] == [
        "pairs", 6, "0.3.0"]  # fmt: skip
    assert sections["commands"]["scaffolds"] == entry["command"]
    size = {mag: int((contigs["genome"] == mag).sum()) for mag in mags}
    length = {mag: int(contigs["length"][contigs["genome"] == mag].sum()) for mag in mags}
    assert sections["scaffolds"] == {
        "mags_scaffolded": 2,
        "mags_skipped": len(skipped),
        "mags_failed": 1,
        "scaffolded_contigs": size[joined] + size[apart],
        "scaffolded_bp": length[joined] + length[apart],
        "scaffolds": size[joined] - 1 + size[apart],
        "mags_with_joins": 1,
        "circular_scaffolds": 1,
        "mags_with_circular_scaffolds": 1,
        "largest_scaffold_bp": max(largest.values()),
    }
    rows = tables["mags"].set_index("name")
    columns = ["scaffold_status", "scaffolds", "scaffold_n50_bp", "largest_scaffold_bp", "circular_scaffolds"]
    assert rows.loc[joined, columns].tolist() == [mtsc.SCAFFOLDED, size[joined] - 1, n50[joined], largest[joined], 1]
    assert rows.loc[apart, columns].tolist() == [mtsc.SCAFFOLDED, size[apart], n50[apart], largest[apart], 0]
    assert rows.loc[failed, "scaffold_status"] == mtsc.FAILED and rows.loc[failed, columns[1:]].isna().all()

    # report.txt reads back, the section scaffolds before the commands.
    out = tmp_path / "out"
    (out / mtsc.SCAFFOLDS_DIR).mkdir(parents=True)
    for name in (f"{joined}.fa", mtsc.SUMMARY_FILE):
        (out / mtsc.SCAFFOLDS_DIR / name).write_text("")
    mtr.write_report(report, str(out))
    read, read_tables = mtr.read_txt(out / TXT)
    assert list(read)[-2:] == ["scaffolds", "commands"]
    assert read["scaffolds"]["scaffolds"] == str(sections["scaffolds"]["scaffolds"])
    assert list(read_tables["mags"].columns) == list(mtr.MAG_COLUMNS)

    # The page: its section, its plot, and the scaffolds beside it.
    page = (out / HTML).read_text()
    assert 'id="scaffolds"' in page and "Scaffold N50 (bp)" in page
    figure = mtr.figures(report)["plot-scaffolds"]
    dots = {
        name: (x, y) for trace in figure["data"][1:] for name, x, y in zip(trace["text"], trace["x"], trace["y"], strict=True)
    }
    contig_n50 = {mag: mtr._n50(contigs["length"][contigs["genome"] == mag])[0] for mag in (joined, apart)}
    assert dots == {mag: (contig_n50[mag], n50[mag]) for mag in (joined, apart)}
    assert f'href="{mtsc.SCAFFOLDS_DIR}/{joined}.fa"' in page and f'href="{mtsc.SCAFFOLDS_DIR}/{apart}.fa"' not in page
    assert f'href="{mtsc.SCAFFOLDS_DIR}/{mtsc.SUMMARY_FILE}"' in page

    # An edit of metacooler that moves a contig into another genome drops the
    # scaffolds of the two MAGs whose contigs it changes, their status too,
    # and keeps the others'.
    moved = dict(zip(contigs["name"].astype(str), contigs["genome"], strict=True))
    moved[str(contigs["name"][contigs["genome"] == joined].iloc[0])] = apart
    metacooler.reassign(str(metacool), moved, inplace=True, layout="keep")
    mc, stored = mtd.read_run(str(metacool))
    report = mtr.collect(str(metacool), mc, stored)
    rows = report.tables["mags"].set_index("name")
    assert rows.loc[[joined, apart], columns].isna().all(axis=None) and rows.loc[failed, "scaffold_status"] == mtsc.FAILED
    assert report.sections["scaffolds"]["mags_scaffolded"] == 0 and report.sections["scaffolds"]["mags_failed"] == 1
    # Once it holds none, the map leaves their entry: no step of the map any
    # more.
    metacooler.drop_scaffolds(str(metacool))
    mc, stored = mtd.read_run(str(metacool))
    assert mtmc.SCAFFOLD_ENTRY in mc.metadata["metator"] and not mtmc.holds_scaffolds(mc)
    sections = mtr.collect(str(metacool), mc, stored).sections
    assert "scaffolds" not in sections["run"]["steps"].split(",") and "scaffold_contacts" not in sections["run"]
    assert "scaffolds" not in sections and "scaffolds" not in sections["commands"]
    # Nor once another tool stored its own, which are not the step's.
    first = str(contigs["name"][contigs["genome"] == apart].iloc[0])
    metacooler.write_scaffolds(str(metacool), pd.DataFrame({"scaffold": ["s1"], "contig": [first]}), parameters={"tool": "yahs"})
    mc, stored = mtd.read_run(str(metacool))
    report = mtr.collect(str(metacool), mc, stored)
    assert "scaffolds" not in report.sections["run"]["steps"].split(",") and "scaffolds" not in report.sections
    assert report.tables["mags"][columns].isna().all(axis=None)


@pytest.mark.parametrize("case", ["predating", "found in the genomes of the map", "recording no binning"])
def test_the_report_says_whether_the_markers_predate_the_genomes(case, run, tmp_path):
    """The marker genes of the run were found in its final clusters, before its
    step mge made MGE genomes of some of their contigs: they predate the
    genomes of the map, as the report says (true, and a note on its page); not
    once the binning that the /markers group records is that of the map
    (false), and the report cannot tell when it records none (NA)."""
    metacool = tmp_path / "sample.metacool"
    shutil.copyfile(run["map"], metacool)
    mc = metacooler.MetaCooler(str(metacool))
    held = mc.markers
    parameters = {key: value for key, value in held.parameters.items() if key != mtmc.ASSIGNMENT_DIGEST}
    if case == "found in the genomes of the map":
        parameters[mtmc.ASSIGNMENT_DIGEST] = mtmc.assignment_digest(*mtmc.map_assignment(mc))
    if case != "predating":
        metacooler.write_markers(str(metacool), held.sets, held.hits, genes=held.contigs, parameters=parameters)
    mc, stored = mtd.read_run(str(metacool))
    report = mtr.collect(str(metacool), mc, stored)
    predate = {"predating": True, "found in the genomes of the map": False, "recording no binning": None}[case]
    assert report.sections["run"]["markers_predate_genomes"] is predate
    mtr.write_report(report, str(tmp_path / "out"))
    sections, _ = mtr.read_txt(tmp_path / "out" / TXT)
    assert sections["run"]["markers_predate_genomes"] == {True: "true", False: "false", None: None}[predate]
    page = (tmp_path / "out" / HTML).read_text()
    assert ("The marker genes of the contigs (metator markers) predate the genomes of the map" in page) is (predate is True)


def test_write_report_replaces_a_link(run, tmp_path):
    """write_report replaces a symbolic link where a file of the report goes, not
    its target."""
    mc, stored = _read(run)
    report = mtr.collect(str(run["map"]), mc, stored)
    out = tmp_path / "out"
    out.mkdir()
    target = tmp_path / "kept.txt"
    target.write_text("the target of a link\n")
    (out / TXT).symlink_to(target)
    mtr.write_report(report, str(out))
    assert not (out / TXT).is_symlink() and (out / TXT).read_text().startswith("# metaTOR report")
    assert target.read_text() == "the target of a link\n"


def test_the_values_of_the_report():
    """How the report writes its values: the N50 and L50 of no contig, a value of
    the map that is no number, a boolean in report.txt, and numpy's types in
    the figures of report.html (JSON)."""
    assert mtr._n50([]) == (0, 0) and mtr._n50([5, 3, 2]) == (5, 1)
    assert mtr._number("abc") is None and mtr._number(None) is None and mtr._number(" ") is None
    assert mtr._number(float("nan")) is None and mtr._number("0.5") == 0.5
    # report.txt's values and the page's JSON are written by chromokit's report kit.
    assert format_value("key", True) == "true" and format_value("key", np.bool_(False)) == "false"
    assert format_value("share_pct", 12.345) == "12.35" and format_value("trans_contig_ratio", 1.0) == "1.0000"
    figures = {"a": np.array([1, 2]), "b": np.int64(3), "c": np.bool_(True), "d": float("inf"), "e": (np.float64(0.5),)}
    assert json_ready(figures) == {"a": [1, 2], "b": 3, "c": True, "d": None, "e": [0.5]}


def test_the_gc_content_of_a_group_of_contigs():
    """The GC content of a group of contigs (an MGE cluster of the report): the
    mean of the gc of its contigs, weighed by their lengths; None for a group
    without contigs, with a contig whose gc is unknown, or of no length."""
    gc_of, lengths_of = {"a": 40.0, "b": 60.0, "c": float("nan"), "d": 50.0}, {"a": 1, "b": 3, "c": 5, "d": 0}
    assert mtr._gc(["a", "b"], gc_of, lengths_of) == 55.0
    assert mtr._gc([], gc_of, lengths_of) is None
    assert mtr._gc(["a", "c"], gc_of, lengths_of) is None and mtr._gc(["a", "e"], gc_of, lengths_of) is None
    assert mtr._gc(["d"], gc_of, lengths_of) is None
