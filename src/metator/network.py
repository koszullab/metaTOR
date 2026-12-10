#!/usr/bin/env python3

"""The metaHiC network of the contigs of a .metacool contact map.

The network sums the map's contacts by pair of contigs (contig_contacts) and
weighs each edge with the normalization (map_network): the count times one
weight per contig, which metator network stores in the map as weights of its
bins, next to what it measures on each contig in the contigs table
(create_contig_data, map_contig_table): its GC content, and its shotgun
coverage and restriction sites when the run measures them. The Hi-C hits of
each contig are counted on the contacts of the map (contig_hits), each time
they are read. Its nodes are the contigs of the map, by their position in it.
"""

import logging
import re
from contextlib import contextmanager
from typing import NamedTuple, cast

import numpy as np
import pandas as pd
from Bio import SeqIO, SeqUtils

import metator.io as mio
import metator.metacool as mtmc
from metator.log import logger

# Pixels of a .metacool file read at a time (about 20 bytes each): the
# contacts are summed chunk by chunk, never from the whole pixel table at once.
METACOOL_CHUNKSIZE = 1_000_000

# The columns of the contig data of a run (see contig_table): the contigs of
# its map, in its order, with what metaTOR measured on them, as metaTOR 1.x
# named them. partition writes them in contig_data_partition.txt, with those
# of its clusters. ID is the position of the contig in the map, from 1: the id
# of its node in the network (see map_network). The map stores GC_content,
# Shotgun_coverage and Restriction_site in its own columns (see
# metator.metacool.TABLE_COLUMNS), and the hits not at all: Hit is counted on
# its contacts.
CONTIG_TABLE_COLUMNS = ["ID", "Name", "Size", "GC_content", "Hit", "Shotgun_coverage", "Restriction_site"]


def contig_contacts(metacool, chunksize=METACOOL_CHUNKSIZE):
    """Contacts of a .metacool contact map summed by pair of contigs.

    metacooler sums the pixels between the bins of each two contigs, by contig
    id, whatever the bin size, chunksize pixels at a time: memory grows with
    the contig pairs in contact, not with the pixels.

    Parameters
    ----------
    metacool : str
        Path to the .metacool file, or URI of an entry of a .mmetacool
        collection: ``file.mmetacool::entries/<name>``.
    chunksize : int
        Number of pixels read at a time.

    Returns
    -------
    pandas.DataFrame
        One row per pair of contigs in contact, in the order of the map:
        columns id1 and id2, the positions of the two contigs in the contigs
        table of the map, from 0 (id1 <= id2: a contact within a contig has id1
        == id2), and count.

    Raises
    ------
    metator.metacool.MetacoolError
        If the map cannot be read (a missing file, a file that is not a
        .metacool one, a .mmetacool without the entry), stores both triangles
        of the matrix (storage-mode square), or holds counts that are not
        integers."""
    import metacooler

    # metacooler's warnings go to the log of the run; its count of the edges
    # does not.
    with mtmc._metacooler_logging(level=logging.WARNING), mtmc.read_errors(metacool):
        mc = mtmc.open_map(metacool)
        # Each pixel of the table is read: a map that also stores the lower
        # triangle would count the contacts between two bins twice.
        storage_mode = mc.info.get("storage-mode", "symmetric-upper")
        if storage_mode != "symmetric-upper":
            raise mtmc.MetacoolError(
                f"{metacool} stores its contacts with storage-mode {storage_mode!r}: a network is built from a map "
                "that stores each contact once, in the upper triangle (storage-mode 'symmetric-upper'), as "
                "metacooler writes them."
            )
        with mc.open() as group:
            count_dtype = group["pixels"]["count"].dtype
        if not np.issubdtype(count_dtype, np.integer):
            raise mtmc.MetacoolError(
                f"{metacool} holds contact counts of type {count_dtype}: a network is built from counts of pairs, "
                "which are integers."
            )
        # Without out, metacooler returns the edges rather than write them,
        # and with ids, each contig as its row in /contigs: its position in
        # the map, from 0, which no name is read for.
        edges = cast(pd.DataFrame, metacooler.network(metacool, level="contig", out=None, chunksize=chunksize, ids=True))
    return pd.DataFrame(
        {
            "id1": edges["node1"].to_numpy(dtype=np.int64),
            "id2": edges["node2"].to_numpy(dtype=np.int64),
            "count": edges["value"].to_numpy(dtype=np.int64),
        }
    )


def contig_hits(contacts, n_contigs):
    """Hits of each contig of a map, by its position in the map: the sum of its
    contacts (see contig_contacts), a contact within the contig counted twice,
    as a pair with both reads on the contig counts twice in the pairs file that
    the map was made of. A contig in no contact has 0."""
    count = contacts["count"].to_numpy(dtype=np.float64)
    hits = np.bincount(contacts["id1"], weights=count, minlength=n_contigs)
    hits += np.bincount(contacts["id2"], weights=count, minlength=n_contigs)
    # Exact in float64: far fewer than 2**53 contacts.
    return hits.astype(np.int64)


def log_contacts(source, contacts):
    """Count the contacts of a map (see contig_contacts), within and between
    contigs: a map without any is refused (MetacoolError)."""
    all_contacts = int(contacts["count"].sum())
    inter_contacts = int(contacts["count"][contacts["id1"] != contacts["id2"]].sum())
    if not all_contacts:
        raise mtmc.MetacoolError(f"{source} holds no contact: there is no network to build.")
    logger.info(
        f"{all_contacts} contacts in {source}, {inter_contacts} of them between contigs (3D ratio: "
        f"{inter_contacts / all_contacts:.4f})."
    )


def map_network(metacool, weights="stored", contacts=None):
    """The network of the contigs of a .metacool contact map: one edge between
    each two contigs of the map in contact, weighed with the normalization of
    the network.

    An edge weighs count * w[i] * w[j], as cooler applies balancing weights,
    with the map's stored weights by default, the weights given, or none (the
    counts) for None. Edges of weight 0 or NaN are dropped.

    Parameters
    ----------
    metacool : str
        Path to the .metacool file, or URI of an entry of a .mmetacool
        collection: ``file.mmetacool::entries/<name>``.
    weights : "stored", numpy.ndarray or None
        "stored" (the default): the weights that metator network stored in the
        map.
    contacts : pandas.DataFrame, optional
        The contacts of the map (see contig_contacts), when they are read
        already: the map is not read again.

    Returns
    -------
    pandas.DataFrame
        One row per edge, in the order of the map: columns contig1 and contig2,
        the IDs of the two contigs (their positions in the map as it is read,
        from 1: the ID column of the contig data that a run writes from it, see
        contig_table; contig1 < contig2), and weight.

    Raises
    ------
    ValueError
        If weights is a string other than "stored".
    metator.metacool.MetacoolError
        If the map cannot be read or give its contacts (see contig_contacts),
        or, for its stored weights, holds no network, or not the weights of its
        normalization (see stored_weights)."""
    if isinstance(weights, str):
        if weights != "stored":
            raise ValueError(
                f"map_network weighs the contacts with weights='stored' (the weights stored in the map), one weight "
                f"per contig of the map, or None (the counts): not {weights!r}."
            )
        weights = stored_weights(metacool)
    if contacts is None:
        contacts = contig_contacts(metacool)
    between = contacts[contacts["id1"] != contacts["id2"]]
    id1, id2 = between["id1"].to_numpy(), between["id2"].to_numpy()
    weight = between["count"].to_numpy()
    if weights is not None:
        contig_weights = np.asarray(weights, dtype=np.float64)
        weight = weight * contig_weights[id1] * contig_weights[id2]
    keep = np.isfinite(weight) & (weight != 0)
    return pd.DataFrame({"contig1": id1[keep] + 1, "contig2": id2[keep] + 1, "weight": weight[keep]})


def relabel_network(network, names, ids):
    """The network of a map (see map_network) with other IDs for its contigs,
    those of a contig data table of the map: the IDs of the network are the
    positions of the contigs in the map now, and those of the table the
    positions they had when it was written (by partition), which differ once a
    run has written the map of its clusters (grouped by cluster). The edges
    stay those of the network, listed as map_network lists them: each from the
    contig of the lower ID, in the order of their IDs.

    Parameters
    ----------
    network : pandas.DataFrame
        The network (columns contig1, contig2 and weight).
    names : sequence of str
        The names of the contigs of the map, in its order.
    ids : dict
        The ID of each contig of the map in the table, by name.

    Returns
    -------
    pandas.DataFrame
        The network, with the IDs of the table."""
    new_ids = np.array([ids[str(name)] for name in names], dtype=np.int64)
    first, second = new_ids[network["contig1"].to_numpy() - 1], new_ids[network["contig2"].to_numpy() - 1]
    relabeled = pd.DataFrame(
        {"contig1": np.minimum(first, second), "contig2": np.maximum(first, second), "weight": network["weight"].to_numpy()}
    )
    return relabeled.sort_values(["contig1", "contig2"], kind="stable").reset_index(drop=True)


def network_normalization(metacool, mc=None):
    """The normalization of the network that metator network stored in a map (see
    metator.metacool.write_map): that of the entry network of the metator
    key of its metadata, which a pipeline run writes too. "None" for the raw
    counts.

    Parameters
    ----------
    metacool : str
        Path to the .metacool file, or URI of an entry of a .mmetacool
        collection, for the message.
    mc : metacooler.MetaCooler, optional
        The map, opened: by default, metacool is opened.

    Raises
    ------
    metator.metacool.MetacoolError
        If the map holds no network: metator network has not run on it."""
    if mc is None:
        mc = mtmc.open_map(metacool)
    metator = mc.metadata.get("metator")
    entry = metator.get("network") if isinstance(metator, dict) else None
    normalization = entry.get("normalization") if isinstance(entry, dict) else None
    if not isinstance(normalization, str):
        raise mtmc.MetacoolError(
            f"{metacool} holds no network of its contigs: run metator network on it first, which stores the network in the map."
        )
    return normalization


class StoredNetwork(NamedTuple):
    """The network that metator network stored in a map, as the steps after it
    read it (see stored_network): the contig data of the contigs of the map
    (table, see map_contig_table), the network (see map_network), its
    normalization, and its identity (digest, see network_digest)."""

    table: pd.DataFrame
    network: pd.DataFrame
    normalization: str
    digest: str


def stored_network(metacool, mc=None):
    """The network that metator network stored in a map, read in full, as
    partition and validation read it: the contig data of its contigs (see
    map_contig_table), the network of its contacts weighed with the stored
    weights (see map_network and stored_weights), its normalization (see
    network_normalization), and its identity (see network_digest), which
    partition records with the partition that it stores, and validation checks.

    Given mc, every table is read through it, so a map replaced since is
    refused as replaced. The hits of the contigs are those of the contacts
    read (see contig_hits).

    Parameters
    ----------
    metacool : str
        Path to the .metacool file, or URI of an entry of a .mmetacool
        collection: ``file.mmetacool::entries/<name>``.
    mc : metacooler.MetaCooler, optional
        The map, opened: by default, metacool is opened.

    Returns
    -------
    StoredNetwork
        The contig data, the network, its normalization and its digest.

    Raises
    ------
    metator.metacool.MetacoolError
        If the map cannot be read, holds no network, lacks a column or the
        weights that metator network stores (an edit of the map dropped them
        since), holds a value that is not a number in one of these columns, or
        weights that differ between the bins of a contig: each time, with the
        step to run again."""
    with mtmc._metacooler_logging(), mtmc.read_errors(metacool):
        if mc is None:
            mc = mtmc.open_map(metacool)
        normalization = network_normalization(metacool, mc)
    contacts = contig_contacts(metacool)
    table = map_contig_table(metacool, mc, contacts)
    # The contacts of the map that mc opened: a read through mc checks its
    # file.
    with mtmc._metacooler_logging(), mtmc.read_errors(metacool), mc.open():
        pass
    weights = stored_weights(metacool, mc)
    return StoredNetwork(
        table,
        map_network(metacool, weights, contacts),
        normalization,
        network_digest(contacts, weights, table["Name"], normalization),
    )


def _check_network_columns(metacool, columns):
    """Refuse a map whose contigs table (its columns) lacks the gc column, which
    metator network stores: one that an edit dropped, or that a development
    build of metaTOR 2.0 wrote (GC_content)."""
    if "gc" not in columns:
        raise mtmc.MetacoolError(
            f"{metacool} has no gc column in its contigs table, which metator network stores (an edit of the map "
            "dropped it since, or an earlier metaTOR stored the network): run metator network on the map again."
        )


def stored_weights(metacool, mc=None):
    """The weights of the contigs of a map for the normalization of its network,
    which metator network stored in it as the weights ``metator_<normalization>``
    of its bins (see network_normalization and metator.metacool.write_map):
    one per contig, in the order of the map, the weight of each of its bins.
    None for the normalization None, whose network is the counts.

    Raises
    ------
    metator.metacool.MetacoolError
        If the map cannot be read, holds no network, lacks the weights of its
        normalization (an edit of the map dropped them since metator network
        stored them, as metacooler drops weights whose columns it changes), or
        holds weights that differ between the bins of a contig."""
    import metacooler

    with mtmc._metacooler_logging(), mtmc.read_errors(metacool):
        if mc is None:
            mc = mtmc.open_map(metacool)
        normalization = network_normalization(metacool, mc)
        if normalization == "None":
            return None
        name = mtmc.normalization_weight_name(normalization)
        with mc.open() as group:
            stored = name in group["bins"]
            offsets = group["indexes/chrom_offset"][()]
        if not stored:
            raise mtmc.MetacoolError(
                f"{metacool} lacks the weights {name} of the {normalization} normalization of its network, which an "
                "edit of the map dropped since metator network stored them: run metator network on the map again."
            )
        weights = metacooler.read_weights(mc, name)
    contig_weights = weights[offsets[:-1]]
    if not np.array_equal(np.repeat(contig_weights, np.diff(offsets)), weights, equal_nan=True):
        raise mtmc.MetacoolError(
            f"The weights {name} of {metacool} differ between the bins of a contig: they are not the weights of the "
            "contigs that metator network stores. Run metator network on the map again."
        )
    return contig_weights


def contig_table(names, lengths, gc, hits, coverage=None, sites=None):
    """The contig data of the contigs of a map, in its order: one row per contig,
    with the columns of CONTIG_TABLE_COLUMNS. ID is the position of the contig
    in the map, from 1.

    Parameters
    ----------
    names, lengths, gc, hits : sequences
        The name, length, GC content (in percent) and Hi-C hits of each
        contig.
    coverage, sites : sequences, optional
        The shotgun coverage and the restriction sites (plus one, as
        create_contig_data counts them, and as metaTOR 1.x wrote them) of each
        contig.

    Returns
    -------
    pandas.DataFrame
        The contig data."""
    n_contigs = len(names)
    # The text columns of the type that pandas reads text as (that of
    # contig_data_partition.txt, which the validation reads).
    return pd.DataFrame(
        {
            "ID": np.arange(1, n_contigs + 1, dtype=np.int64),
            "Name": [str(name) for name in names],
            "Size": np.asarray(lengths, dtype=np.int64),
            "GC_content": np.asarray(gc, dtype=np.float64),
            "Hit": np.asarray(hits, dtype=np.int64),
            "Shotgun_coverage": "-" if coverage is None else np.asarray(coverage, dtype=np.float64),
            "Restriction_site": "-" if sites is None else np.asarray(sites, dtype=np.int64),
        },
        columns=CONTIG_TABLE_COLUMNS,
    )


def contig_data_table(contig_data, names, hits, metacool=None):
    """The contig data of the contigs of a map, in its order (see contig_table),
    from what a run measured on the assembly and read from the map
    (contig_data, by contig name: see create_contig_data and
    contig_data_from_map) and the hits of the contigs of the map (see
    contig_hits). The contigs of the assembly that the map lacks (a map made
    with a contig filter, for example) are left out: they have no contact, and
    no node in the network.

    Parameters
    ----------
    contig_data : dict
        The data of each contig of the assembly, by name.
    names : sequence of str
        The names of the contigs of the map, in its order.
    hits : numpy.ndarray
        The hits of the contigs of the map, in its order.
    metacool : str, optional
        The map, for the message.

    Returns
    -------
    pandas.DataFrame
        The contig data."""
    names = [str(name) for name in names]
    if metacool is not None:
        in_map = set(names)
        missing = [name for name in contig_data if name not in in_map]
        if missing:
            logger.info(
                f"{len(missing)} contig(s) of the assembly are not in {metacool}: they get no contacts, as contigs that "
                f"no read maps to, and are in no table of the run: {mtmc._shown(missing)}."
            )
    data = [contig_data[name] for name in names]

    def measured(key):
        values = [contig[key] for contig in data]
        return None if all(value == "-" for value in values) else values

    return contig_table(
        names,
        [contig["length"] for contig in data],
        [contig["GC"] for contig in data],
        hits,
        measured("coverage"),
        measured("RS"),
    )


def map_contig_table(metacool, mc=None, contacts=None):
    """The contig data of the contigs of a map, in its order (see contig_table),
    as metator network stored them in its contigs table (see
    metator.metacool.write_map): its gc, and its depth and
    n_restriction_sites when the run measured them (see
    metator.metacool.TABLE_COLUMNS); and the hits of each contig, counted on
    the contacts of the map (contacts, when they are read already: see
    contig_contacts and contig_hits). Given mc, the map opened, it is read
    through it.

    Raises
    ------
    metator.metacool.MetacoolError
        If the map cannot be read, holds no network (see
        network_normalization), or lacks the gc column (an edit of the map
        dropped it since metator network stored it)."""
    with mtmc._metacooler_logging(), mtmc.read_errors(metacool):
        if mc is None:
            mc = mtmc.open_map(metacool)
        network_normalization(metacool, mc)
        contigs = mc.contigs
    _check_network_columns(metacool, contigs.columns)
    if contacts is None:
        contacts = contig_contacts(metacool)

    def stored(column):
        return contigs[column].to_numpy() if column in contigs.columns else None

    try:
        sites = stored("n_restriction_sites")
        return contig_table(
            contigs["name"].to_numpy(),
            contigs["length"].to_numpy(),
            contigs["gc"].to_numpy(),
            contig_hits(contacts, len(contigs)),
            stored("depth"),
            None if sites is None else np.asarray(sites, dtype=np.int64) + 1,
        )
    except (TypeError, ValueError) as error:
        raise mtmc.MetacoolError(
            f"The contigs table of {metacool} holds a value that is not a number in a column that metator network "
            f"stores ({error}): run metator network on the map again."
        ) from error


def network_weights(table, normalization):
    """The weights of the contigs of a contig data table (see contig_table) for a
    normalization of the network: those of normalization_weights, from its
    sizes, hits, shotgun coverage and restriction sites, which metator network
    computes from the columns it stores in the map and from its contacts. None
    for the normalization None, whose network is the counts."""
    if normalization == "None":
        return None

    def values(column):
        column = table[column]
        return column.to_numpy(dtype=np.float64) if pd.api.types.is_numeric_dtype(column) else None

    return normalization_weights(
        values("Size"), values("Hit"), values("Shotgun_coverage"), values("Restriction_site"), normalization
    )


def check_map_contigs(metacool, contigs, contig_data):
    """Refuse a .metacool map that is not a map of the contigs of the assembly:
    one that holds contigs that the assembly lacks, or that gives them other
    lengths. It may lack contigs of the assembly.

    Raises
    ------
    metator.metacool.MetacoolError
        With the contigs that are not in the assembly, or that have another
        length in it."""
    names = [str(name) for name in contigs["name"]]
    extra = [name for name in names if name not in contig_data]
    if extra:
        raise mtmc.MetacoolError(
            f"{metacool} is not a contact map of the contigs of the assembly: {len(extra)} of its contig(s) are not "
            f"in the assembly: {mtmc._shown(extra)}. Build it from pairs of reads aligned on this assembly."
        )
    lengths = {name: data["length"] for name, data in contig_data.items()}
    mtmc.check_map_lengths(metacool, contigs, lengths, "the assembly", "the assembly")
    return names


def read_depth(depth_file):
    """Read the depth file of jgi_summarize_bam_contig_depths (MetaBAT2): the
    length and the mean coverage of each contig, by name.

    Parameters
    ----------
    depth_file : str
        Path to the depth file: a header line, then one line per contig, with
        its name, length and mean coverage in its first three columns.

    Returns
    -------
    dict
        The length and the coverage (float) of each contig, by name: the length
        is an int, or a float when the file writes it in scientific notation
        (see depth_length_matches)."""
    depths = {}
    with open(depth_file) as depth:
        next(depth, None)
        for line in depth:
            fields = line.rstrip("\n").split("\t")
            try:
                length = int(fields[1])
            except ValueError:
                length = float(fields[1])
            depths[fields[0]] = (length, float(fields[2]))
    return depths


def depth_length_matches(depth_length, length):
    """Whether the length of a contig in the depth file is that of a contig of
    the assembly.

    jgi_summarize_bam_contig_depths writes the lengths of a million bases or
    more in scientific notation, to 6 significant digits (1217543 as
    1.21754e+06): such a length matches the length of the contig rounded so, or
    the length itself. A length written as an integer must be the length.

    Parameters
    ----------
    depth_length : int or float
        The length of the contig in the depth file (see read_depth).
    length : int
        The length of the contig in the assembly.

    Returns
    -------
    bool
        Whether the lengths match."""
    if isinstance(depth_length, float):
        return depth_length == length or depth_length == float(f"{length:.6g}")
    return depth_length == length


def create_contig_data(assembly, depth_file=None, enzyme=None, sequences=None):
    """Create a dictionnary with data on each Contig.

    Parameters
    ----------
    assembly : str or None
        Path to the assembly fasta file, plain or compressed. None: the
        sequences that the map stores (sequences).
    depth_file : str or None
        Path to the depth.txt file from jgi_summarize_bam_contig_depths from
        Metabat2 Software, read by contig name: it must hold every contig of
        the assembly, with its length.
    enzyme : str or None
        String that contains the names of the enzyme separated by a comma.
    sequences : metacooler.Sequences, optional
        The sequences of the contigs that a map stores (see
        metacooler.MetaCooler.sequences), read without an assembly: the bases
        of each contig of the map, as the assembly gives them.

    Returns
    -------
    dict
        The data of each contig of the assembly (of the map, from its
        sequences), by name, in its order: "length", "GC", "coverage" (``-``
        without a depth file) and "RS" (the restriction sites plus one,
        whatever the case of the bases; ``-`` without an enzyme).

    Raises
    ------
    ValueError
        If the assembly names a contig by several records, or the depth file
        lacks a contig of the assembly or gives it another length (the reason
        is logged as an error)."""

    # Create a contig data dictionnary from the assembly file
    contig_data = dict()

    # Extract restriction sites if an enzyme is given.
    if enzyme:
        pattern = mio.get_restriction_site(enzyme)

    # The length and coverage of each contig in the depth file, by name.
    depths = read_depth(depth_file) if depth_file else None
    missing, other_length, named_again = [], [], []

    with _contig_records(assembly, sequences) as records:
        for name, seq in records:
            # A contig is read by its name: another record of that name would
            # replace it.
            if name in contig_data:
                named_again.append(name)
                continue
            gc_content = int(SeqUtils.gc_fraction(seq) * 100 * 10**13) / 10**13
            coverage = "-"
            if depths is not None:
                if name not in depths:
                    missing.append(name)
                elif not depth_length_matches(depths[name][0], len(seq)):
                    other_length.append(name)
                else:
                    coverage = depths[name][1]
            contig_data[name] = {
                "length": len(seq),
                "GC": gc_content,
                "coverage": coverage,
                # The sites of the enzymes are in upper case: so are the bases
                # they are looked for in, as a soft-masked assembly holds some
                # (its repeats) in lower case.
                "RS": (len(re.findall(pattern, str(seq).upper())) + 1) if enzyme else "-",
            }

    if named_again:
        named_again = list(dict.fromkeys(named_again))
        what = f"{len(named_again)} contig(s) are named by several records of the assembly {assembly}"
        logger.error(
            f"{what}: {mtmc._shown(named_again)}. A contig is read by its name, the first word of its header: give each "
            "record a name of its own."
        )
        raise ValueError(f"{what}.")

    # A depth file of another assembly would give the contigs wrong coverages.
    of = "the assembly" if assembly is not None else "the map"
    for contigs, problem in [(missing, "are not in"), (other_length, "have another length in")]:
        if contigs:
            logger.error(
                f"{len(contigs)} contigs of {of} {problem} the depth file {depth_file}, such as {contigs[0]}: "
                "give the depth file of this assembly."
            )
            whose = f"the assembly {assembly}" if assembly is not None else "the assembly of the map"
            raise ValueError(f"The depth file {depth_file} is not that of {whose}.")

    return contig_data


@contextmanager
def _contig_records(assembly, sequences=None):
    """The name and the bases of each contig that create_contig_data measures, in
    order: the records of the assembly (Biopython: a record's name is the first
    word of its header), or, without it (None), those of the sequences that
    the map stores (a metacooler.Sequences), read a batch at a time."""
    if assembly is not None:
        with mio.read_compressed(assembly) as fasta:
            yield ((record.id, record.seq) for record in SeqIO.parse(fasta, "fasta"))
    elif sequences is not None:
        yield sequences.items()
    else:
        raise ValueError("No assembly, and no sequences of the contigs that a map stores: nothing gives their bases.")


# The columns of the contigs table of a .metacool map that a run from the map
# reads where it measures nothing: the restriction sites and the shotgun
# coverage of each contig, which metaTOR stores in the maps it writes (see
# metator.metacool.CONTIG_COLUMNS). By column: its key in the contig data
# (see create_contig_data), the option that measures it on the assembly
# instead, and what it holds.
MAP_COLUMNS = {
    "n_restriction_sites": ("RS", "--enzyme", "restriction sites"),
    "depth": ("coverage", "--depth", "shotgun coverage"),
}

# The columns of the maps of metaTOR 1.4.0 that held the values of
# MAP_COLUMNS, by column of MAP_COLUMNS: read when a map lacks the column of
# MAP_COLUMNS. Restriction_site holds the restriction sites plus one, as the
# contig data counts them.
LEGACY_MAP_COLUMNS = {"n_restriction_sites": "Restriction_site", "depth": "Shotgun_coverage"}


def map_columns(metacool):
    """The columns of MAP_COLUMNS that the contigs table of a .metacool map gives
    values in, itself or in the column of a map of metaTOR 1.4.0 that held
    them (LEGACY_MAP_COLUMNS), in that order (see _map_values: a column of
    ``-``, as metaTOR 1.4.0 wrote what it did not measure, gives none).

    Parameters
    ----------
    metacool : str
        Path to the .metacool file, or URI of an entry of a .mmetacool
        collection: ``file.mmetacool::entries/<name>``.

    Returns
    -------
    list of str
        The columns of MAP_COLUMNS that give values in the contigs table of the
        map.

    Raises
    ------
    metator.metacool.MetacoolError
        If the map cannot be read, or is replaced or written as it is read."""
    with mtmc.read_errors(metacool):
        contigs = mtmc.open_map(metacool).contigs
    return [column for column in MAP_COLUMNS if _map_column(contigs, column) is not None]


def _map_column(contigs, column):
    """The column of the contigs table of a map (contigs) that gives the values of
    the column of MAP_COLUMNS: itself, or else that of a map of metaTOR 1.4.0
    (LEGACY_MAP_COLUMNS); None when neither gives a value."""
    for held in (column, LEGACY_MAP_COLUMNS[column]):
        if held in contigs.columns and _map_values(contigs, held):
            return held
    return None


def _map_values(contigs, column):
    """The values of a column of MAP_COLUMNS, or of LEGACY_MAP_COLUMNS, in the
    contigs table of a map, by contig name, as create_contig_data measures
    them: for the restriction sites, an int of at least 1, the sites of a
    contig plus one (n_restriction_sites, a whole number of at least 0, plus
    one; Restriction_site as it is); a float of at least 0 for the coverage."""
    values = pd.to_numeric(contigs[column], errors="coerce").to_numpy(dtype=float)
    names = contigs["name"].astype(str).to_numpy()
    if column in ("n_restriction_sites", "Restriction_site"):
        if column == "n_restriction_sites":
            values = values + 1
        valid = np.isfinite(values) & (values >= 1) & (values == np.floor(values))
        return {name: int(value) for name, value in zip(names[valid], values[valid], strict=True)}
    valid = np.isfinite(values) & (values >= 0)
    return {name: float(value) for name, value in zip(names[valid], values[valid], strict=True)}


def contig_data_from_map(metacool, contig_data, enzyme=None, depth=None):
    """Read the restriction sites and the shotgun coverage of the contigs from a
    .metacool map that a run starts from, where it measures none: the
    n_restriction_sites and depth columns of its contigs table (MAP_COLUMNS),
    which metaTOR stores in the maps it writes, or those of a map of metaTOR
    1.4.0 (Restriction_site and Shotgun_coverage, LEGACY_MAP_COLUMNS).
    --enzyme and --depth measure them on the assembly instead
    (create_contig_data): they fill in a column that the map lacks, and replace
    one that it has, with a warning that counts the contigs whose value is not
    the map's.

    A column is read only if it gives every contig a value: a whole number of
    at least 0 for the restriction sites (1 in Restriction_site, which holds
    them plus one), a number of at least 0 for the coverage.

    Parameters
    ----------
    metacool : str
        Path to the .metacool file, or URI of an entry of a .mmetacool
        collection: ``file.mmetacool::entries/<name>``.
    contig_data : dict
        Dictionary of the all the contigs from the assembly (see
        create_contig_data): the "RS" and "coverage" of each contig are set
        from the columns of the map that are read.
    enzyme : str or None
        The enzymes given to --enzyme, if any.
    depth : str or None
        The depth file given to --depth, if any.

    Returns
    -------
    list of str
        The columns of the map read, in the order of MAP_COLUMNS: each that of
        MAP_COLUMNS, or that of LEGACY_MAP_COLUMNS.

    Raises
    ------
    metator.metacool.MetacoolError
        If the map cannot be read, or is not a map of the contigs of the
        assembly."""
    with mtmc.read_errors(metacool):
        contigs = mtmc.open_map(metacool).contigs
    check_map_contigs(metacool, contigs, contig_data)
    given = {"n_restriction_sites": enzyme, "depth": depth}
    read = []
    for of, (key, option, what) in MAP_COLUMNS.items():
        column = _map_column(contigs, of)
        if column is None:
            continue
        values = _map_values(contigs, column)
        if given[of]:
            other = [name for name, value in values.items() if name in contig_data and contig_data[name][key] != value]
            if other:
                logger.warning(
                    f"{option} replaces the {column} column of {metacool}: {len(other)} contig(s) have other {what} "
                    f"in it: {mtmc._shown(other)}."
                )
            continue
        lacking = [name for name, data in contig_data.items() if name not in values and data["length"] > 0]
        if lacking:
            valid = (
                "a number of at least 0"
                if key == "coverage"
                else "an integer of at least 1"
                if column == "Restriction_site"
                else "an integer of at least 0"
            )
            logger.warning(
                f"The {column} column of {metacool} gives no {what} to {len(lacking)} contig(s) of the assembly "
                f"(not in the map, or a value that is missing or not {valid}): {mtmc._shown(lacking)}. The run does "
                f"not read it, as without {option}."
            )
            continue
        # A contig of no length: no site (plus one), no coverage.
        empty = 1 if key == "RS" else 0.0
        for name, data in contig_data.items():
            data[key] = values.get(name, empty)
        logger.info(f"The {what} of the contigs: the {column} column of {metacool}.")
        read.append(column)
    return read


def normalization_weights(lengths, hits, coverage, sites, normalization):
    """One weight per contig whose products give the normalization of the network.

    Each normalization divides the contacts of two contigs by the geometric
    mean of one value per contig, so the normalized contact is count * w[i] *
    w[j]; a contig whose value makes that factor 0 gets no weight (NaN).

    Parameters
    ----------
    lengths : numpy.ndarray
        Length of each contig.
    hits : numpy.ndarray or None
        Hi-C hits of each contig (contig data "hit"), for length, RS and
        empirical_hit.
    coverage : numpy.ndarray or None
        Shotgun coverage of each contig (contig data "coverage"), for abundance
        and theoritical_hit.
    sites : numpy.ndarray or None
        Restriction sites of each contig, plus one, as create_contig_data
        counts them (contig data "RS"), for RS and theoritical_hit.
    normalization : str
        Mode of normalization: abundance, length, RS, empirical_hit or
        theoritical_hit.

    Returns
    -------
    numpy.ndarray
        One weight per contig, NaN for a contig that has none.

    Raises
    ------
    ValueError
        If the normalization is unknown ("None" among them: it has no weight),
        or a value it uses is not given."""

    def need(values, what):
        if values is None:
            raise ValueError(f'The "{normalization}" normalization uses the {what} of the contigs.')
        return np.asarray(values, dtype=float)

    with np.errstate(divide="ignore", invalid="ignore"):
        if normalization == "abundance":
            weights = 1 / np.sqrt(need(coverage, "shotgun coverage"))
        elif normalization == "length":
            weights = np.sqrt(need(lengths, "lengths") / need(hits, "Hi-C hits"))
        elif normalization == "RS":
            weights = 10 * np.sqrt(need(sites, "restriction sites") / need(hits, "Hi-C hits"))
        elif normalization == "empirical_hit":
            weights = 1 / np.sqrt(need(hits, "Hi-C hits"))
        elif normalization == "theoritical_hit":
            weights = 1 / np.sqrt(
                10 * need(coverage, "shotgun coverage") * np.sqrt(need(lengths, "lengths") * need(sites, "restriction sites"))
            )
        else:
            raise ValueError(f"No weights for the normalization {normalization!r}.")
    weights = np.array(weights, dtype=float)
    weights[~np.isfinite(weights)] = np.nan
    return weights


def network_digest(contacts, weights, names, normalization):
    """The identity of a network: the SHA-256 of what map_network computes it
    from, by the names of the contigs. It is that of the network, not of a run:
    two runs that store the same network give the same digest, and a run that
    regroups the map (validation, pipeline), which moves the contigs but keeps
    their names, their contacts and their weights, leaves it as it was. metator
    partition records the digest of the network that it partitioned, which
    validation checks against the network stored in the map (see
    metator.metacool.read_partition), and metator network against the network
    that it stores.

    It covers the normalization, the contig names, each contig's weight and
    each pair's count, by name: the inputs of map_network, which survive a
    regrouping of the map where the edges' last bits may not.

    Parameters
    ----------
    contacts : pandas.DataFrame
        The contacts of the map (see contig_contacts).
    weights : numpy.ndarray or None
        The weight of each contig of the map, in its order (see stored_weights
        and network_weights), or None for the normalization None.
    names : sequence of str
        The names of the contigs of the map, in its order.
    normalization : str
        The normalization of the network ("None" for the counts).

    Returns
    -------
    str
        The SHA-256, in hexadecimal."""
    import hashlib

    names = np.asarray(names, dtype=str)
    order = np.argsort(names, kind="stable")
    rank = np.empty(len(names), dtype=np.int64)
    rank[order] = np.arange(len(names), dtype=np.int64)
    between = contacts[contacts["id1"] != contacts["id2"]]
    first = rank[between["id1"].to_numpy(dtype=np.int64)]
    second = rank[between["id2"].to_numpy(dtype=np.int64)]
    # One key per pair of contigs, by the ranks of their names: one row each
    # in the contacts (see contig_contacts), so that any sort orders them so.
    key = np.minimum(first, second) * len(names) + np.maximum(first, second)
    edges = np.argsort(key)
    # Each field ended by a NUL, which no name holds.
    digest = hashlib.sha256(f"{normalization}\0".encode())
    digest.update("".join(f"{name}\0" for name in names[order].tolist()).encode())
    if weights is not None:
        ordered = np.asarray(weights, dtype=np.float64)[order]
        # One NaN, whatever the bits that the map stored for it.
        digest.update(np.where(np.isnan(ordered), np.nan, ordered).tobytes())
    for values in (key[edges], between["count"].to_numpy(dtype=np.int64)[edges]):
        digest.update(np.ascontiguousarray(values).tobytes())
    return digest.hexdigest()
