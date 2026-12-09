#!/usr/bin/env python3

"""The tables of a run, written from the map of its clusters: metator dump.

A run keeps everything it finds in its map and writes its tables in its
temporary directory only. ``metator dump MAP -o DIR`` writes them from the
map, read only: ``contig_data_final.txt`` (in the map's order, without the
``ID`` column, whose values were positions in the map the run read),
``cluster_summary.txt`` (the summary of each genome, as metaTOR 1.x wrote
that of its final clusters, computed from the map: see genome_summary),
``binning.txt``, ``clusters.txt`` (with what the map computes of each
cluster: its number of contigs, its length, its GC content, its hits and its
quality, from the marker genes of its contigs), ``cluster_members.txt`` and
``network.txt``.

The map must be the map of the clusters as its run wrote it (see
check_dumpable); every table is read through one opened map, and they are
renamed into place all at once.
"""

import os
import uuid
from os.path import join

import numpy as np
import pandas as pd

import metator.clusters as mtcl
import metator.host as mth
import metator.io as mio
import metator.metacool as mtmc
import metator.network as mtn
import metator.partition as mtp
from metator.log import logger

#: The tables that metator dump writes, in this order.
CONTIG_DATA_FILE = "contig_data_final.txt"
SUMMARY_FILE = "cluster_summary.txt"
BINNING_FILE = "binning.txt"
NETWORK_FILE = "network.txt"
TABLES = (CONTIG_DATA_FILE, SUMMARY_FILE, BINNING_FILE, mtcl.CLUSTERS_FILE, mtcl.CLUSTER_MEMBERS_FILE, NETWORK_FILE)

#: metacooler's genome of the contigs in no genome: those in no final cluster.
UNBINNED_GENOME = mtmc.UNBINNED_GENOME

#: The columns of the summary of the genomes of a run (cluster_summary.txt), in
#: order, each with its format, as metaTOR 1.x wrote the summary of its final
#: clusters (see metator.io.write_bin_summary): the 13 numbers of miComplete,
#: with two decimals, as metaTOR read them (as decimal numbers); whether the
#: cluster comes from the recursive partition of the validation (recursive),
#: the recursive step that made it (step, 0 for none) and the cluster that it
#: was split from (parent, none for step 0); and its share of the Hi-C reads
#: and of the shotgun reads (HiC_abundance, SG_abundance: a map without the
#: depth of its contigs has no SG_abundance), with four.
SUMMARY_COLUMNS = {
    "Length": "%.2f",
    "GC-content": "%.2f",
    "Present Markers": "%.2f",
    "Completeness": "%.2f",
    "Redundancy": "%.2f",
    "Weighted completeness": "%.2f",
    "Weighted redundancy": "%.2f",
    "Contigs": "%.2f",
    "N50": "%.2f",
    "L50": "%.2f",
    "N90": "%.2f",
    "L90": "%.2f",
    "CDs": "%.2f",
    "recursive": "%s",
    "step": "%d",
    "parent": "%s",
    "HiC_abundance": "%.4f",
    "SG_abundance": "%.4f",
}

#: The statistics that metacooler computes of each genome of a map (see
#: metacooler.MetaCooler.genome_stats) that give the numbers of miComplete of
#: the summary, by column: those of the lengths of its contigs, and those of
#: the marker genes of its contigs (none for a map without them), in the set
#: kept for it, the higher weighted completeness, Bact105 on a tie, as
#: metaTOR keeps miComplete's results (see metator.validation.merge_micomplete).
#: CDs, the number of proteins of the genome, is its number of genes.
STATS_COLUMNS = {
    "Present Markers": "present_markers",
    "Completeness": "completeness",
    "Redundancy": "redundancy",
    "Weighted completeness": "weighted_completeness",
    "Weighted redundancy": "weighted_redundancy",
    "N50": "n50",
    "L50": "l50",
    "N90": "n90",
    "L90": "l90",
    "CDs": "n_genes",
}

#: The columns of the summary that the hosts of the MGE clusters add, last,
#: when metator host stored them in the map (see metator.host.stored_hosts),
#: each with its format: the number of MGE clusters that each MAG hosts, and
#: their names, in the order of the round mge, separated by commas.
HOST_SUMMARY_FORMATS = {"n_mges": "%d", "mges": "%s"}

#: The columns that a recursive step of the validation sets.
RECURSIVE_COLUMNS = ("Recursive_cluster_ID", "Recursive_cluster_contigs", "Recursive_cluster_size")


def check_dumpable(metacool, mc):
    """Refuse a map that holds no run to dump: no validation entry in its metator
    metadata, or no clustering round final.

    The genomes of the map need not be the final clusters of its run: the
    tables follow the genomes (those that metator mge --reassign makes of its
    MGE clusters, or a curation by hand with metacooler reassign), each with
    the values that the map computes of it (see genome_values).

    Returns
    -------
    dict
        The validation entry of the metator metadata of the map.

    Raises
    ------
    metator.metacool.MetacoolError
        If the map lacks either."""
    missing = []
    metator = mc.metadata.get("metator")
    validation = metator.get("validation") if isinstance(metator, dict) else None
    if not isinstance(validation, dict):
        missing.append("the validation entry of its metator metadata")
    if mtcl.FINAL not in [entry.get("name") for entry in mc.cluster_rounds]:
        missing.append(f"the clustering round {mtcl.FINAL}")
    if missing:
        raise mtmc.MetacoolError(
            f"{metacool} holds no clusters of a validation: it lacks {' and '.join(missing)}. Run metator "
            "validation (or metator pipeline) on it first, which writes the map of the clusters."
        )
    return validation


def contig_data_final(metacool, mc, table):
    """The contig data of the final clusters of a run (contig_data_final.txt),
    from its map: one row per contig of the map, in its order.

    Parameters
    ----------
    metacool : str
        The map, for the messages.
    mc : metacooler.MetaCooler
        The map, opened.
    table : pandas.DataFrame
        The contig data of the contigs of the map (see
        metator.network.map_contig_table).

    Returns
    -------
    pandas.DataFrame
        The table, without its ID column."""
    data = mtp.partition_table(table, mtmc.read_partition(metacool, mc))
    # As the validation reads contig_data_partition.txt (see
    # metator.validation.recursive_decontamination): the IDs of the core
    # clusters are numbers there, but next to the - of a contig in none.
    if (data["Core_cluster_ID"] != "-").all():
        data["Core_cluster_ID"] = data["Core_cluster_ID"].astype(np.int64)
    data["Recursive_cluster_ID"] = f"{0:05d}"
    for column in RECURSIVE_COLUMNS[1:]:
        data[column] = pd.Series("-", index=data.index, dtype=object)
    rows = pd.Index(data["Name"])
    sizes = data["Size"].to_numpy()
    # The rounds recursive_<k> in the order they were made: a contig ends in
    # the cluster of the last step that split its cluster.
    for name in [entry["name"] for entry in mc.cluster_rounds]:
        if not _is_recursive_round(name):
            continue
        members = mc.cluster_members(name)
        for cluster, contigs in members.groupby("cluster", sort=False)["contig"]:
            positions = rows.get_indexer(contigs.astype(str))
            positions = positions[positions >= 0]
            data.loc[positions, "Recursive_cluster_ID"] = str(cluster).rsplit("_", 1)[-1]
            data.loc[positions, "Recursive_cluster_contigs"] = len(positions)
            data.loc[positions, "Recursive_cluster_size"] = int(sizes[positions].sum())
    data["Final_cluster"] = final_clusters(mc)
    return data.drop(columns=["ID"])


def _is_recursive_round(name):
    """Whether a clustering round is a step of the recursive partition of the
    validation (``recursive_<k>``)."""
    prefix = mtcl.recursive_round("")
    return name.startswith(prefix) and name[len(prefix) :].isdigit()


def final_clusters(mc):
    """The final cluster of each contig of the map, in its order: the name of its
    genome, ND for metacooler's __unbinned__ (a contig in no final cluster)."""
    names = mc.genomes["name"].astype(str).to_numpy()
    final = names[mc.contigs["genome_id"].to_numpy()]
    return np.where(final == UNBINNED_GENOME, "ND", final)


def binning(data):
    """Each contig of a final cluster, and its cluster (binning.txt, the table
    that anvi'o imports), from the contig data of the final clusters (see
    contig_data_final), in its order."""
    binned = data[data["Final_cluster"] != "ND"]
    return binned[["Name", "Final_cluster"]]


def genome_values(mc, table):
    """What the map of a run gives each of its genomes, computed from its contigs
    as they are, never stored, so never out of date: the columns of the summary
    (SUMMARY_COLUMNS) but recursive, step and parent. Its length and its
    number of contigs (Length, Contigs), as metacooler keeps them; its GC
    content (GC-content: the mean of the gc of its contigs, weighed by their
    lengths; miComplete's differs by up to 0.01 from it, as it counts the
    bases of a text that holds more than them); the statistics of metacooler
    (STATS_COLUMNS: none without the marker genes of its contigs, and CDs
    none when the genes of one of its contigs are unknown); its share of the
    hits of the contigs of the map, in percent (HiC_abundance: the read ends of
    the contacts, see metator.network.contig_hits), and of their shotgun
    reads (SG_abundance: the length of each contig times its depth), for a map
    with the depth of its contigs.

    Parameters
    ----------
    mc : metacooler.MetaCooler
        The map, opened.
    table : pandas.DataFrame
        The contig data of the contigs of the map, in its order (see
        metator.network.map_contig_table): Size, GC_content, Hit and
        Shotgun_coverage (- for none).

    Returns
    -------
    pandas.DataFrame
        One row per genome of the map, in the order of its genomes table,
        indexed by name; NaN for a value that the map does not give."""
    genomes = mc.genomes
    names = genomes["name"].astype(str).to_numpy()
    n = len(names)
    genome_id = mc.contigs["genome_id"].to_numpy(dtype=np.int64)
    sizes = table["Size"].to_numpy(dtype=np.float64)
    gc = pd.to_numeric(table["GC_content"], errors="coerce").to_numpy(dtype=np.float64)
    hits = pd.to_numeric(table["Hit"], errors="coerce").to_numpy(dtype=np.float64)
    depth = pd.to_numeric(table["Shotgun_coverage"], errors="coerce").to_numpy(dtype=np.float64)
    stats = mc.genome_stats()
    columns = {
        "Length": genomes["length"].to_numpy(dtype=np.float64),
        "GC-content": _weighted_mean(genome_id, gc, sizes, n),
        "Contigs": genomes["n_contigs"].to_numpy(dtype=np.float64),
    }
    for column, stat in STATS_COLUMNS.items():
        columns[column] = stats[stat].to_numpy(dtype=np.float64) if stat in stats.columns else np.full(n, np.nan)
    # A genome whose contigs' genes are unknown has no number of proteins.
    columns["CDs"] = np.where(columns["CDs"] < 0, np.nan, columns["CDs"])
    columns["HiC_abundance"] = _shares(genome_id, np.nan_to_num(hits), n)
    if (~np.isnan(depth)).any():
        columns["SG_abundance"] = _shares(genome_id, np.nan_to_num(sizes * depth), n)
    order = [column for column in SUMMARY_COLUMNS if column in columns]
    return pd.DataFrame({column: columns[column] for column in order}, index=pd.Index(names, dtype=object))


def _weighted_mean(groups, values, weights, n):
    """The mean of values in each of n groups (groups: the group of each value),
    weighed by weights: NaN for a group without values, or with a missing
    one."""
    known = ~np.isnan(values)
    total = np.bincount(groups[known], weights=(values * weights)[known], minlength=n)
    weight = np.bincount(groups[known], weights=weights[known], minlength=n)
    unknown = np.bincount(groups[~known], minlength=n) > 0
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = total / weight
    return np.where(unknown | (weight == 0), np.nan, mean)


def _shares(groups, values, n):
    """The share of each of n groups (groups: the group of each value) in the sum
    of values, in percent: NaN for a sum of 0."""
    total = values.sum()
    summed = np.bincount(groups, weights=values, minlength=n)
    return np.full(n, np.nan) if total == 0 else 100 * summed / total


def final_history(mc):
    """The recursive step of each final cluster of the map of a run (its round
    final), and the cluster that it was split from: by name, in the order of
    the round (that of the validation's summary), a tuple (step, parent): the
    step that made it, 0 for an overlapping cluster that the validation kept
    as it was (the round's recursion_step, or else the step of the round that
    it comes from, its parent_round), and the cluster of the recursive round of
    that step that it comes from (its parent there), None for step 0."""
    clusters = mc.clusters
    rounds = clusters["round"].astype(str).to_numpy()
    names = clusters["name"].astype(str).to_numpy()
    parents = dict(zip(zip(rounds, names, strict=True), clusters["parent"], strict=True))
    final = clusters[rounds == mtcl.FINAL]
    steps = final[mtcl.RECURSION_STEP] if mtcl.RECURSION_STEP in final.columns else pd.Series(np.nan, index=final.index)
    history = {}
    for name, step, came_from in zip(final["name"].astype(str), steps, final["parent_round"], strict=True):
        step = _round_step(came_from) if _missing(step) else int(step)
        parent = parents.get((mtcl.recursive_round(step), name)) if step > 0 else None
        history[name] = (step, None if parent is None or _missing(parent) else str(parent))
    return history


def _round_step(name):
    """The recursive step of the round name (recursive_<k>: k), 0 for any other
    round (overlapping, or none)."""
    name = "" if name is None or _missing(name) else str(name)
    return int(name[len(mtcl.recursive_round("")) :]) if _is_recursive_round(name) else 0


def genome_summary(mc, table):
    """The summary of the genomes of the map of a run (cluster_summary.txt), as
    metaTOR 1.x wrote that of its final clusters, computed from the map as it
    is (see genome_values): a row per genome, the final clusters that are
    genomes of the map first, in the order of the round final (that of the
    validation's summary), then its other genomes, in the order of its genomes
    table (the MGE genomes that metator mge --reassign makes, or genomes of a
    curation by hand), but __unbinned__. A final cluster says whether it comes
    from the recursive partition (recursive), its step and the cluster that it
    was split from (see final_history); another genome, nothing.

    Parameters
    ----------
    mc : metacooler.MetaCooler
        The map, opened.
    table : pandas.DataFrame
        The contig data of the contigs of the map, in its order (see
        genome_values).

    Returns
    -------
    pandas.DataFrame
        The values, by genome name (an index without a name), with the columns
        of SUMMARY_COLUMNS that the map gives (SG_abundance only with the depth
        of its contigs); None or NaN for none.
    metator.io.SummaryLayout
        Its rows, its columns and the format of each."""
    values = genome_values(mc, table)
    history = final_history(mc)
    present = set(values.index)
    rows = [name for name in history if name in present]
    rows += [name for name in values.index if name != UNBINNED_GENOME and name not in history]
    summary = values.loc[rows].copy()
    of = [history.get(name) for name in rows]
    position = list(summary.columns).index("HiC_abundance")
    summary.insert(
        position, "recursive", pd.Series([None if h is None else h[0] > 0 for h in of], index=summary.index, dtype=object)
    )
    summary.insert(position + 1, "step", pd.Series([None if h is None else h[0] for h in of], index=summary.index, dtype=object))
    summary.insert(
        position + 2, "parent", pd.Series([None if h is None else h[1] for h in of], index=summary.index, dtype=object)
    )
    summary.index = pd.Index(rows, dtype=object)
    columns = list(summary.columns)
    return summary, mio.SummaryLayout(rows, columns, {column: SUMMARY_COLUMNS[column] for column in columns})


def cluster_summary(metacool, mc, table):
    """The summary of the genomes of the map of a run (cluster_summary.txt), as
    text: the values of genome_summary, each written with the format of its
    column (an empty field for a missing value), after a header, an empty
    field then the columns, then, when the map holds the hosts of its MGE
    clusters that metator host found (see metator.host.stored_hosts), the
    columns of HOST_SUMMARY_FORMATS, from them: for each MAG, the MGE clusters
    that it hosts (an empty field for the genomes that are no MAG).

    Returns
    -------
    pandas.DataFrame
        The fields of the summary, as text, indexed by the names of the
        genomes (an index without a name, which gives the header its empty
        field).

    Raises
    ------
    metator.metacool.MetacoolError
        If the hosts that the map holds cannot be read (see
        metator.host.stored_hosts)."""
    values, layout = genome_summary(mc, table)
    formats = dict(layout.formats)
    hosts = mth.stored_hosts(metacool, mc)
    if hosts is not None:
        # The MGE clusters that each MAG hosts, from the hosts: none for the
        # genomes that are no MAG.
        mges_of = hosts.mges_of()
        hosted = [mges_of.get(name) for name in layout.rows]
        values = values.assign(
            n_mges=pd.Series([None if mges is None else len(mges) for mges in hosted], index=values.index, dtype=object),
            mges=pd.Series([None if mges is None else ",".join(mges) for mges in hosted], index=values.index, dtype=object),
        )
        formats.update(HOST_SUMMARY_FORMATS)
    fields = {
        column: ["" if _missing(value) else written % value for value in values[column]] for column, written in formats.items()
    }
    return pd.DataFrame(fields, index=pd.Index(layout.rows, dtype=object), columns=list(formats), dtype=object)


def cluster_values(mc, table, clusters, members):
    """The clusters table of the rounds of a map, as metator dump writes it
    (clusters.txt): that of the map (clusters and members, see
    metator.metacool.map_rounds), with what the map computes of each cluster
    from its contigs, after its parent: its number of contigs and their length
    (see metator.clusters.with_sizes), as the run wrote them, then, last, its
    GC content (gc, as genome_values computes that of a genome), its hits
    (hits: the read ends of its contigs' contacts) and the statistics of
    metacooler (see metacooler.MetaCooler.cluster_stats): those of the
    lengths of its contigs, and those of their marker genes, for a map with
    them (an estimate of miComplete's numbers, but for the clusters whose
    contigs were found together as one genome: markers_exact).

    Parameters
    ----------
    mc : metacooler.MetaCooler
        The map, opened.
    table : pandas.DataFrame
        The contig data of the contigs of the map, in its order (see
        genome_values).
    clusters, members : pandas.DataFrame
        The tables of the rounds of the map, in the order of mc.clusters.

    Returns
    -------
    pandas.DataFrame
        A copy of clusters with those columns."""
    names = table["Name"].astype(str).to_numpy()
    lengths = pd.Series(table["Size"].to_numpy(), index=names)
    sized = mtcl.with_sizes(clusters, members, lengths)
    # Each member, by the position of the cluster in the table and of the
    # contig in the map.
    keys = pd.MultiIndex.from_frame(clusters[["round", "name"]].astype(str))
    group = keys.get_indexer(pd.MultiIndex.from_frame(members[["round", "cluster"]].astype(str)))
    contig = pd.Index(names).get_indexer(members["contig"].astype(str))
    n = len(clusters)
    sizes = table["Size"].to_numpy(dtype=np.float64)[contig]
    gc = pd.to_numeric(table["GC_content"], errors="coerce").to_numpy(dtype=np.float64)[contig]
    hits = pd.to_numeric(table["Hit"], errors="coerce").to_numpy(dtype=np.float64)[contig]
    sized["gc"] = _weighted_mean(group, gc, sizes, n)
    sized["hits"] = np.bincount(group, weights=np.nan_to_num(hits), minlength=n).astype(np.int64)
    stats = mc.cluster_stats().reset_index(drop=True)
    # The aggregates of the contig columns (gc, depth, ...: see
    # metator.metacool.CONTIG_AGGREGATES) are the map's for any reader;
    # clusters.txt keeps its own columns.
    aggregated = {f"{column}_share" for column in mc.aggregates} | set(mc.aggregates)
    for column in stats.columns:
        if column not in ("round", "cluster") and column not in aggregated:
            sized[column] = stats[column].to_numpy()
    return sized


def _missing(value):
    """Whether a value of the genomes table of a map is missing: NaN, None, or an
    empty text, which metacooler stores for a missing text."""
    if isinstance(value, str):
        return value == ""
    return bool(pd.isna(value))


def check_network(metacool, mc, stored):
    """Refuse a map whose network is not the one that its clusters were made from:
    metator partition records the digest of the network that it partitioned
    (see metator.metacool.partition_network), which that of the network stored
    in the map (stored, see metator.network.stored_network) must be. metator
    network, run on the map after the run that wrote its clusters (with another
    normalization, or on the contacts of another library), stores another
    network there and keeps the clusters: the network and the clusters of the
    tables would not go together.

    Raises
    ------
    metator.metacool.MetacoolError
        With the remedies: metator network with the normalization of the run,
        which stores its network again on the contacts that it read, or metator
        partition and validation, which cluster the network stored now."""
    made_on = mtmc.partition_network(mc)
    if made_on == stored.digest:
        return
    if made_on is None:
        raise mtmc.MetacoolError(
            f"{metacool} does not record the network that its clusters were made from (the "
            f"{mtmc.NETWORK_DIGEST} of the partition entry of its metator metadata, which metator partition "
            "records): run metator partition, then metator validation, on the map again (or metator pipeline)."
        )
    partition = mtmc._metator_metadata(mc).get("partition")
    normalization = partition.get("normalization") if isinstance(partition, dict) else None
    run = f" (normalization {normalization})" if isinstance(normalization, str) else ""
    option = f" -n {normalization}" if isinstance(normalization, str) else ""
    raise mtmc.MetacoolError(
        f"The network stored in {metacool} is not the one that its clusters were made from: metator network stored "
        f"another network in the map (normalization {stored.normalization}) after the run that wrote them "
        f"partitioned its own{run}, and kept them. Its tables would give the network of the one and the clusters of "
        f"the other. Run metator network{option} on the map, which stores the network of the run again if its "
        "contacts are those that the run read, or metator partition, then metator validation, on the map again "
        "(or metator pipeline), which cluster the network stored now."
    )


def network_table(table, network):
    """The network of the contigs of a map (network.txt): one row per edge, the
    names of its two contigs and its weight, without the contacts within a
    contig, in the order of the map: from the first contig of the map to the
    last, each with the contigs after it (see metator.network.map_network). The
    weight is the count of the contacts of the two contigs times the weight of
    each, for the normalization that metator network stored, or the count for
    None.

    Parameters
    ----------
    table : pandas.DataFrame
        The contig data of the contigs of the map, in its order.
    network : pandas.DataFrame
        The network of the map, by the positions of its contigs (see
        metator.network.map_network)."""
    names = table["Name"].astype(str).to_numpy()
    return pd.DataFrame(
        {
            "contig1": names[network["contig1"].to_numpy() - 1],
            "contig2": names[network["contig2"].to_numpy() - 1],
            "weight": network["weight"].to_numpy(),
        }
    )


def existing_tables(outdir):
    """The tables of metator dump that outdir holds already (see TABLES), by name."""
    return [name for name in TABLES if os.path.lexists(join(outdir, name))]


#: What to do about a map replaced while metator dump reads it.
DUMP_AGAIN = "No table was written: run metator dump again once the run that writes the map has ended."


def read_run(metacool, remedy=DUMP_AGAIN):
    """The map of the clusters of a run, opened once, as metator dump and metator
    export read it, once refused what they refuse: a map without the clusters
    of a validation (see check_dumpable), or whose network is not the one that
    its clusters were made from (see check_network). A read that spans a
    replacement of the map raises a MapReplacedError, whose message ends with
    remedy.

    Returns
    -------
    tuple
        The map, opened (a metacooler.MetaCooler), and its network, read
        through it (see metator.network.stored_network): the contig data of
        its contigs (their hits counted on its contacts), and the network
        weighed with the stored normalization, which must be the one that the
        clusters were made from."""
    with mtmc._metacooler_logging(), mtmc.read_errors(metacool, remedy):
        mc = mtmc.open_map(metacool)
        check_dumpable(metacool, mc)
    try:
        stored = mtn.stored_network(metacool, mc)
    except mtmc.MapReplacedError as error:
        # A replacement found by a read of stored_network, which names another
        # remedy.
        raise mtmc.MapReplacedError(
            f"{metacool} was replaced or written while it was read, by a run that updated it: what was read of it "
            f"would mix two maps. {remedy}"
        ) from error
    with mtmc._metacooler_logging(), mtmc.read_errors(metacool, remedy):
        check_network(metacool, mc, stored)
    return mc, stored


def dump(metacool, outdir, force=False):
    """Write the tables of the run that wrote the map metacool (see the module's
    docstring) in outdir, made if it is not there. The map is read only: every
    table comes from one state of the map, read through one opened map, which
    is refused if it was replaced or written while it was read.

    The tables are written under temporary names, then renamed: an earlier
    dump's tables are replaced all at once, or not at all.

    Parameters
    ----------
    metacool : str
        Path to the .metacool file of the clusters of a run, or URI of an entry
        of a .mmetacool collection: ``file.mmetacool::entries/<name>``.
    outdir : str
        The directory of the tables.
    force : bool
        Whether to replace the tables that outdir holds already.

    Returns
    -------
    list of str
        The paths of the tables, in the order of TABLES.

    Raises
    ------
    metator.metacool.MetacoolError
        If outdir holds one of the tables already (without force), or a
        directory in the place of one, the map cannot be read, holds no
        clusters of a validation (see check_dumpable), no network or partition
        that metaTOR stored, or a network other than the one its clusters were
        made from (see check_network), or was replaced while it was read, or a
        table cannot be written."""
    blocked = [name for name in TABLES if os.path.isdir(join(outdir, name)) and not os.path.islink(join(outdir, name))]
    if blocked:
        raise mtmc.MetacoolError(
            f"{outdir} holds a directory where metator dump writes {', '.join(blocked)}: remove it, or give another "
            "output directory."
        )
    existing = existing_tables(outdir)
    if existing and not force:
        raise mtmc.MetacoolError(
            f"{outdir} holds the table(s) of an earlier dump: {', '.join(existing)}. Give -F to replace them, or "
            "another output directory."
        )
    try:
        mc, stored = read_run(metacool)
        with mtmc._metacooler_logging(), mtmc.read_errors(metacool, DUMP_AGAIN):
            data = contig_data_final(metacool, mc, stored.table)
            summary = cluster_summary(metacool, mc, stored.table)
            clusters, members = mtmc.map_rounds(mc)
            # Each cluster with what the map computes of it: its number of
            # contigs and their length, as the run wrote them in its
            # clusters.txt, its GC content and its hits (the MGE clusters too,
            # which mges_bin_summary.tsv gave as ContigsNumber, BinLength, GC
            # and Hit), and its quality.
            clusters = cluster_values(mc, stored.table, clusters, members)
    except mtmc.MapReplacedError as error:
        raise mtmc.MapReplacedError(
            f"{metacool} was replaced or written while metator dump read it, by a run that updated it: what was "
            f"read of it would mix two maps. {DUMP_AGAIN}"
        ) from error
    try:
        os.makedirs(outdir, exist_ok=True)
    except OSError as error:
        raise mtmc.MetacoolError(f"The output directory {outdir} cannot be made: {error}.") from error
    writers = {
        CONTIG_DATA_FILE: lambda path: data.to_csv(path, sep="\t", index=False),
        SUMMARY_FILE: lambda path: summary.to_csv(path, sep="\t"),
        BINNING_FILE: lambda path: binning(data).to_csv(path, sep="\t", header=False, index=False),
        NETWORK_FILE: lambda path: network_table(stored.table, stored.network).to_csv(path, sep="\t", header=False, index=False),
    }
    _write_all(metacool, outdir, writers, (clusters, members))
    logger.info(
        f"The tables of {metacool} are written in {outdir}: {len(data)} contigs, {len(summary)} genomes, "
        f"{clusters['round'].nunique()} clustering rounds and {len(stored.network)} edges of the network."
    )
    return [join(outdir, name) for name in TABLES]


def _write_all(metacool, outdir, writers, rounds):
    """Write the tables of a dump in outdir (see dump): each under a temporary
    name (``.<table>.<random>.tmp``), then each renamed onto its own, once all are
    written, which replaces a table of an earlier dump, or a symbolic link
    there, not its target."""
    token = uuid.uuid4().hex[:12]
    temporary = {name: join(outdir, f".{name}.{token}.tmp") for name in TABLES}
    clusters_file, members_file = temporary[mtcl.CLUSTERS_FILE], temporary[mtcl.CLUSTER_MEMBERS_FILE]
    replaced = []
    try:
        for name, write in writers.items():
            write(temporary[name])
        mtcl.write_round_tables(*rounds, clusters_file, members_file)
        for name in TABLES:
            os.replace(temporary[name], join(outdir, name))
            replaced.append(name)
    except OSError as error:
        for path in temporary.values():
            if os.path.lexists(path):
                os.remove(path)
        written = f"; already replaced: {', '.join(replaced)}" if replaced else "; no table was replaced"
        raise mtmc.MetacoolError(f"The tables of {metacool} cannot be written in {outdir}: {error}{written}.") from error
