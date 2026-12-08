#!/usr/bin/env python3

"""The clustering rounds of a run: the map's /clusters group, and their tables.

A run reaches its final clusters in rounds:

- ``core``: the contigs that every iteration of Louvain or Leiden put
  together, named ``core_<number>`` (:func:`core_name`), with no parent;
- ``overlapping``: the core clusters merged, named
  ``<prefix>_<number>_00000`` (:func:`overlapping_name`), every one; the
  validation checks those that reach ``--size``;
- ``recursive_<k>``: the clusters that step k of the validation makes from a
  contaminated cluster, their parent;
- ``final``: the final clusters, each the cluster of its name in the round it
  comes from;
- ``mge``, or ``mge_random`` with ``--random``: the MGE clusters of
  ``metator mge``, after the others.

``metator partition`` stores the first two (:func:`partition_rounds`), the
validation reads them back (:func:`metator.metacool.read_partition`) and
records every round (:class:`Rounds`), which the map of the clusters stores
(:func:`metator.metacool.write_map`) and ``clusters.txt`` and
``cluster_members.txt`` hold.
"""

import csv
from dataclasses import dataclass
from os.path import exists, join
from typing import Any

import pandas as pd

from metator.log import logger

#: The two tables of the rounds, in the output directory of a run.
CLUSTERS_FILE = "clusters.txt"
CLUSTER_MEMBERS_FILE = "cluster_members.txt"

#: The columns of clusters.txt that give each cluster its number of contigs
#: and their total length: those that metacooler computes from the contigs of
#: a cluster of the map, under these names, and refuses as given. A run writes
#: them from the lengths of its contigs, and metator dump from those of the
#: map (see with_sizes); the map stores neither, and read_rounds drops them.
SIZE_COLUMNS = ("n_contigs", "length")

#: The keywords of pandas.read_csv with which metaTOR reads back the decimal
#: numbers of the tables it wrote: exactly, each the number that was written.
#: Under pandas 2, its round_trip parser: the default one may read the last
#: digit of a number off (24.621666666666666 as 24.621666666666663), and the
#: map would then store, and metator dump write, another number than the
#: run's tables. Under pandas 3, none: its default parser reads them
#: exactly, and it deprecates the keyword.
EXACT_FLOATS: dict[str, Any] = {"float_precision": "round_trip"} if int(pd.__version__.split(".")[0]) < 3 else {}

#: The names of the rounds.
CORE = "core"
OVERLAPPING = "overlapping"
FINAL = "final"
MGE = "mge"
MGE_RANDOM = "mge_random"

#: The column of the round final: the recursive step of the validation that
#: made each final cluster (0: an overlapping cluster that the validation
#: kept as it was), the step of cluster_summary.txt.
RECURSION_STEP = "recursion_step"

#: The column of the round mge (or mge_random): the score of each MGE cluster,
#: as metator mge clustered it (the BinningScore of its summary, see
#: metator.mge.generate_bin_summary). The rest of that summary is the map's
#: own: the length of each cluster and its number of contigs, which
#: metacooler computes from its members, its GC content, from the gc of its
#: contigs, and its hits, from the contacts.
BINNING_SCORE = "binning_score"


def recursive_round(step):
    """The name of the round of recursive step *step* (1, 2...)."""
    return f"recursive_{step}"


def core_name(number):
    """The name of the core cluster *number* (1, 2...) of a partition:
    ``core_00001``..., as the ``Core_cluster_ID`` of the contig data tables
    numbers it (``00001``...)."""
    return f"{CORE}_{number:05d}"


def overlapping_name(prefix, number):
    """The name of the overlapping cluster *number* (1, 2...) of a partition:
    ``<prefix>_<number>_00000``, its FASTA file's name and its name in
    miComplete's results, as the validation names its recursive clusters
    ``<prefix>_<number>_<recursive number>`` (*prefix*: ``metator``, or
    ``<--prefix>_metator``)."""
    return f"{prefix}_{number:05d}_{0:05d}"


def cluster_number(round_name, name):
    """The number of a cluster of the round ``core`` or ``overlapping`` from its
    name (see :func:`core_name` and :func:`overlapping_name`): the number that
    the ``Core_cluster_ID`` or the ``Overlapping_cluster_ID`` of the contig
    data tables gives it, as an int. None for a name of another form: a cluster
    that metaTOR's partition did not name."""
    if round_name == CORE:
        number = name[len(CORE) + 1 :] if name.startswith(f"{CORE}_") else ""
    else:
        parts = name.rsplit("_", 2)
        number = parts[1] if len(parts) == 3 and parts[0] and parts[2] == f"{0:05d}" else ""
    return int(number) if len(number) >= 5 and number.isascii() and number.isdigit() else None


@dataclass
class Partition:
    """The clusters of a partition of the network of a map (see
    :func:`metator.partition.partition`): its core and its overlapping
    clusters, by number (from 1), each the IDs of its contigs (their positions
    in the map, from 1, as in the network: see
    :func:`metator.network.map_network`), in the order that the partition lists
    them, and the name of each overlapping cluster (see
    :func:`overlapping_name`).

    An overlapping cluster's contigs come in the order of its core clusters, by
    number, then of their IDs: the record order of the FASTA file miComplete
    checks."""

    core: dict
    overlapping: dict
    names: dict

    def sizes(self, lengths):
        """The size in bp of each overlapping cluster, by number: the sum of the
        lengths of its contigs (*lengths*, by contig ID - 1)."""
        return {number: int(sum(lengths[contig - 1] for contig in ids)) for number, ids in self.overlapping.items()}


def record_partition(rounds, partition, names):
    """Record the rounds ``core`` and ``overlapping`` of a partition in *rounds*
    (a :class:`Rounds`): every core cluster, named :func:`core_name`, then
    every overlapping cluster, named as the partition names it, each with its
    contigs and no parent, in the order of their numbers. *names*: the name of
    each contig, by ID - 1. No column: metacooler computes the quality of each
    cluster from the marker genes of its contigs (``metacooler dump -t
    clusters``)."""
    for number, ids in sorted(partition.core.items()):
        rounds.add(CORE, core_name(number), [names[contig - 1] for contig in ids])
    rounds.close_round(CORE)
    for number, ids in sorted(partition.overlapping.items()):
        rounds.add(OVERLAPPING, partition.names[number], [names[contig - 1] for contig in ids])
    rounds.close_round(OVERLAPPING)
    return rounds


def partition_rounds(partition, names):
    """The rounds ``core`` and ``overlapping`` of a partition, as ``metator
    partition MAP`` stores them in the map: every cluster, with its contigs (by
    name: *names*, the name of each contig by ID - 1), and no column (see
    :func:`record_partition`).

    Returns
    -------
    tuple of pandas.DataFrame
        The clusters and their contigs (see :meth:`Rounds.tables`)."""
    return record_partition(Rounds(), partition, names).tables()


class Rounds:
    """The clustering rounds of a run, in the order they are made.

    A cluster's parent is looked up in the latest round that holds a cluster of
    that name, as a recursive cluster replaces the one it was split from."""

    def __init__(self):
        self.clusters = []
        self.members = []
        self._latest = {}

    def add(self, round_name, name, contigs, parent=None, columns=None):
        """Record the cluster *name* of *round_name*.

        Parameters
        ----------
        round_name : str
            The round.
        name : str
            The name of the cluster.
        contigs : iterable of str
            The names of its contigs.
        parent : str, optional
            The name of the cluster it was split from, in an earlier round.
        columns : dict, optional
            Its other columns: the recursive step of a final cluster
            (:data:`RECURSION_STEP`)."""
        parent_round = self._latest.get(parent) if parent is not None else None
        if parent is not None and parent_round is None:
            raise ValueError(f"The parent of {name}, {parent}, is not a cluster of an earlier round.")
        self.clusters.append(
            {
                "round": round_name,
                "name": name,
                "parent_round": parent_round,
                "parent": parent if parent_round is not None else None,
                **(columns or {}),
            }
        )
        self.members.extend((round_name, name, contig) for contig in contigs)

    def close_round(self, round_name):
        """Make the clusters of *round_name* the latest ones of their names, once
        the round is recorded: its clusters' parents are of earlier rounds."""
        for cluster in self.clusters:
            if cluster["round"] == round_name:
                self._latest[cluster["name"]] = round_name

    def tables(self):
        """The two tables of the rounds: one row per cluster of every round, with
        its parent (missing for none) and its columns, and one row per contig
        of a cluster.

        Returns
        -------
        tuple of pandas.DataFrame
            The clusters and their contigs, with the columns of the tables that
            :meth:`write` writes."""
        clusters = pd.DataFrame(self.clusters, columns=_columns(self.clusters))
        members = pd.DataFrame(self.members, columns=["round", "cluster", "contig"])
        return clusters, members

    def write(self, outdir, lengths=None):
        """Write the two tables of the rounds in *outdir*: one row per cluster of
        every round, and one row per contig of a cluster.

        Parameters
        ----------
        outdir : str
            The directory of the tables.
        lengths : pandas.Series, optional
            The length of each contig, by name: each cluster then gets its
            number of contigs and their length (see with_sizes), as a run
            writes them, and as metator dump writes them from the map.

        Returns
        -------
        tuple of str
            The paths of the two tables."""
        clusters_file = join(outdir, CLUSTERS_FILE)
        members_file = join(outdir, CLUSTER_MEMBERS_FILE)
        clusters, members = self.tables()
        if lengths is not None:
            clusters = with_sizes(clusters, members, lengths)
        write_round_tables(clusters, members, clusters_file, members_file)
        return clusters_file, members_file


def with_sizes(clusters, members, lengths):
    """The clusters table of the rounds with the number of contigs and the length
    of each cluster (SIZE_COLUMNS), after its parent: what metacooler computes
    from the contigs of a cluster of the map, a cluster without contigs having
    none (0 and 0).

    Parameters
    ----------
    clusters, members : pandas.DataFrame
        The tables of the rounds (see Rounds.tables).
    lengths : pandas.Series
        The length of each contig, by name.

    Returns
    -------
    pandas.DataFrame
        A copy of clusters with the columns n_contigs and length."""
    keys = pd.MultiIndex.from_frame(clusters[["round", "name"]].astype(str))
    contigs = members.assign(length=members["contig"].astype(str).map(lengths))
    if contigs["length"].isna().any():
        unknown = sorted(set(contigs.loc[contigs["length"].isna(), "contig"]))
        raise ValueError(f"No length is given for {len(unknown)} contig(s) of the clusters: {', '.join(unknown[:5])}.")
    grouped = contigs.groupby([contigs["round"].astype(str), contigs["cluster"].astype(str)])
    sized = clusters.copy()
    position = list(sized.columns).index("parent") + 1
    sized.insert(position, "n_contigs", grouped.size().reindex(keys, fill_value=0).to_numpy(dtype="int64"))
    sized.insert(position + 1, "length", grouped["length"].sum().reindex(keys, fill_value=0).to_numpy(dtype="int64"))
    return sized


def write_round_tables(clusters, members, clusters_file, members_file):
    """Write the two tables of clustering rounds (see :meth:`Rounds.tables`): the
    clusters to clusters_file, a missing value written NA, and their contigs to
    members_file. :meth:`Rounds.write` writes those of a run so, and ``metator
    dump`` those of a map (see :func:`metator.dump.dump`)."""
    clusters.to_csv(clusters_file, sep="\t", index=False, na_rep="NA", quoting=csv.QUOTE_NONE)
    members.to_csv(members_file, sep="\t", index=False, quoting=csv.QUOTE_NONE)
    logger.debug(
        f"{len(clusters)} clusters in {clusters['round'].nunique()} rounds are written to {clusters_file} and {members_file}."
    )


def _columns(clusters):
    """The columns of the clusters table: the round, the name and the parent
    first, then the others, in the order they come."""
    columns = ["round", "name", "parent_round", "parent"]
    for cluster in clusters:
        columns.extend(column for column in cluster if column not in columns)
    return columns


def read_rounds(outdir):
    """The two tables of the rounds that a run wrote in *outdir*, as
    :meth:`Rounds.write` writes them, without the number of contigs and the
    length of each cluster (SIZE_COLUMNS), which the map computes: the tables
    that :meth:`Rounds.tables` gives, which the map stores.

    Returns
    -------
    tuple of pandas.DataFrame, or None
        The clusters and their contigs, or None when the run wrote neither.

    Raises
    ------
    ValueError
        If only one of the two tables is there."""
    paths = [join(outdir, CLUSTERS_FILE), join(outdir, CLUSTER_MEMBERS_FILE)]
    found = [exists(path) for path in paths]
    if not any(found):
        return None
    if not all(found):
        missing = paths[found.index(False)]
        raise ValueError(f"{missing} is missing: the clustering rounds of the run need both of {', '.join(paths)}.")
    # Names as written: a contig called NA, None or nan is a contig. Only
    # the missing values of the clusters table are NA (Rounds.write). Its
    # numbers are read back exactly (EXACT_FLOATS), as the map stores them.
    clusters = pd.read_csv(
        paths[0],
        sep="\t",
        dtype={"name": str, "parent": str, "round": str, "parent_round": str},
        keep_default_na=False,
        na_values=["NA"],
        **EXACT_FLOATS,
    ).drop(columns=list(SIZE_COLUMNS), errors="ignore")
    members = pd.read_csv(paths[1], sep="\t", dtype=str, keep_default_na=False)
    return clusters, members


def mge_round(summary, name=MGE):
    """The round ``mge`` (or ``mge_random``: name): the MGE clusters of a run of
    ``metator mge``, from their summary (see metator.mge.generate_bin_summary),
    in its order: each named as its FASTA files in ``fasta/mges``
    (``MetaTOR_MGE_<ID>``), with its contigs (the ``Contigs`` column), no
    parent, and its score (:data:`BINNING_SCORE`, the summary's
    ``BinningScore``): the map gives the rest of the summary (see
    :data:`BINNING_SCORE`).

    Parameters
    ----------
    summary : pandas.DataFrame
        The summary of the MGE clusters.
    name : str
        The name of the round: ``mge``, or ``mge_random`` for a random
        clustering.

    Returns
    -------
    tuple of pandas.DataFrame
        The clusters and their contigs (see :meth:`Rounds.tables`)."""
    summary = summary.reset_index(drop=True)
    clusters = pd.DataFrame(
        {
            "round": name,
            "name": summary["BinName"].astype(str),
            "parent_round": None,
            "parent": None,
            BINNING_SCORE: summary["BinningScore"].astype(float),
        }
    )
    members = pd.DataFrame(
        [
            (name, cluster, contig)
            for cluster, contigs in zip(summary["BinName"], summary["Contigs"], strict=True)
            for contig in str(contigs).split(",")
        ],
        columns=["round", "cluster", "contig"],
    )
    return clusters, members
