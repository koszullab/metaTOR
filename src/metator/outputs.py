#!/usr/bin/env python3

"""The files of a run beside its map: where they go in its output directory,
the FASTA files of its genomes and MGE clusters, and the cool files of its
MAGs.

Every command writes into its output directory (-o), under these names:

- ``fasta/mags_with-mges/``: the FASTA file of each final cluster, as the
  validation made it, with the MGE contigs that it holds (validation,
  pipeline);
- ``fasta/mags/``: each MAG of the map of the run, unstitched and stitched
  (see write_fasta_files): its genomes but ``__unbinned__`` and the MGE
  genomes, which hold no MGE contig once ``metator mge --reassign`` made the
  MGE clusters genomes (pipeline);
- ``fasta/mges/``: each MGE cluster, unstitched and stitched (mge, pipeline
  --mges); ``fasta/mges_random/`` for the random clusters of mge --random;
- ``cool/``: one cool file per MAG, with the MGE clusters that it hosts,
  balanced (see write_cool_files; pipeline);
- ``tables/``: the tables of metator dump (pipeline), and ``mge_hosts.txt``
  (host, pipeline --mges);
- ``plots/``: the plots, as PDF files (see metator.figures and
  metator.host).

``metator export`` writes them all again from the map of a run (the FASTA
files with the assembly): the clusters of its rounds final and mge (see
round_groups and mge_groups), its MAGs (see map_mags and hosted_mges), the
summary of its final clusters (see final_summary).
"""

import os
import shutil
import tempfile
import warnings
from os.path import join

import numpy as np
import pandas as pd

import metator.clusters as mtcl
import metator.dump as mtd
import metator.figures as mtf
import metator.host as mth
import metator.metacool as mtmc
from metator.log import logger

FASTA_DIR = "fasta"
MAGS_WITH_MGES_DIR = join(FASTA_DIR, "mags_with-mges")
MAGS_DIR = join(FASTA_DIR, "mags")
MGES_DIR = join(FASTA_DIR, "mges")
MGES_RANDOM_DIR = join(FASTA_DIR, "mges_random")
COOL_DIR = "cool"
TABLES_DIR = "tables"

#: The FASTA file of a genome or a cluster as one record, beside the one of
#: its contigs (<name>.fa): <name>.stitched.fa.
STITCHED = ".stitched.fa"

#: N between two contigs of a stitched record, as metaTOR 1.x joined the
#: contigs of an MGE cluster in mges_binned.fa.
SPACER = 200

#: The start of what cooler warns when its balancing stops at its iteration
#: limit before it converges (its ConvergenceWarning): write_cool_files
#: silences it, and logs the cool files that did not converge once, as the
#: stats of the balancing say it (converged).
UNCONVERGED = "Iteration limit reached without convergence"


def write_fasta_files(metacool, assembly, outdir, genomes=None, groups=None, temp_dir=None, stitched=True):
    """Write the FASTA files of genomes of a map, or of groups of its contigs, in
    outdir (made if missing), two for each, side by side (the first only,
    without stitched: the final clusters of fasta/mags_with-mges, as the
    validation writes them):

    - ``<name>.fa``: its contigs, the records of the assembly as they are
      (headers and lines; from the bases that the map stores, without the
      assembly: each its contig's name and bases, 80 a line), in the order of
      the map for a genome, in the order given for a group;
    - ``<name>.stitched.fa``: one record named after it, its contigs (the
      longest first for a genome, ties in the order of the map; in the order
      given for a group) joined by SPACER N, in lines of 80 bases.

    metacooler writes both (metacooler.export_sequences, one file per genome or
    group, once each: each reads the assembly); the stitched files are written
    in a directory of their own in outdir, then renamed. A file of that name in
    outdir is replaced.

    Parameters
    ----------
    metacool : str
        Path to the .metacool file, or URI of an entry of a .mmetacool
        collection: the map whose contigs they are.
    assembly : str or None
        Path to the assembly the map was made from: FASTA, plain or compressed
        with gzip. None: the bases that the map stores (see
        metacooler.MetaCooler.sequences).
    outdir : str
        The directory to write them in.
    genomes : list of str, optional
        The genomes of the map to write, by name.
    groups : dict, optional
        Name -> the names of its contigs, in their order: groups of contigs
        to write in place of genomes (the clusters of a run that the map does
        not hold yet).
    temp_dir : str, optional
        Where a compressed assembly is copied, plain, as it is read: the
        temporary directory of the run.
    stitched : bool
        Whether to write ``<name>.stitched.fa`` too.

    Returns
    -------
    list of str
        The genomes or groups written, in the order given, each once: none for
        none given.

    Raises
    ------
    metator.metacool.MetacoolError
        If the files cannot be written: the assembly lacks a contig, gives one
        another length or other bases than the map, or is not FASTA; without
        it, the map stores no bases of its contigs (a ValueError, KeyError or
        OSError of metacooler, message kept)."""
    import metacooler

    names = list(dict.fromkeys(genomes)) if genomes is not None else None
    groups = dict(groups or {}) if genomes is None else None
    written = names if names is not None else list(groups or {})
    # metacooler writes every genome for none named.
    if not written:
        return []
    os.makedirs(outdir, exist_ok=True)

    def export(directory, layout="contigs", spacer=None):
        # Each genome (group) to its own file in directory, <name>.fa: every
        # genome holds a contig, so each one named gets its file.
        metacooler.export_sequences(
            metacool,
            directory,
            genomes=names,
            groups=groups,
            layout=layout,
            spacer=spacer,
            split=True,
            fasta=assembly,
            force=True,
            temp_dir=temp_dir,
        )

    with mtmc._metacooler_logging(), mtmc._as_metacool_errors(), mtmc.read_errors(metacool):
        export(outdir)
        if not stitched:
            return written
        staged = tempfile.mkdtemp(prefix=".stitched.", dir=outdir)
        try:
            export(staged, layout="stitched", spacer=SPACER)
            for name in written:
                os.replace(join(staged, f"{name}.fa"), join(outdir, f"{name}{STITCHED}"))
        finally:
            shutil.rmtree(staged, ignore_errors=True)
    return written


def round_groups(mc, name):
    """The clusters of the clustering round name of a map (mc, opened), by name,
    in the order of the round: the names of their contigs, in the order of the
    map, as the round stores them. None for a map without that round."""
    if name not in [entry.get("name") for entry in mc.cluster_rounds]:
        return None
    members = mc.cluster_members(name)
    groups = {}
    for cluster, contig in zip(members["cluster"].astype(str), members["contig"].astype(str), strict=True):
        groups.setdefault(cluster, []).append(contig)
    return groups


def mge_groups(mc, name=mtcl.MGE):
    """The MGE clusters of the round name of a map (mc, opened: mge, or
    mge_random), by name (see round_groups): their contigs the longest first,
    ties by name, as metator mge writes them (see metator.mge.mge_binning).
    None for a map without that round."""
    groups = round_groups(mc, name)
    if groups is None:
        return None
    lengths = dict(zip(mc.contigs["name"].astype(str), mc.contigs["length"].astype(int), strict=True))
    return {cluster: sorted(contigs, key=lambda contig: (-lengths[contig], contig)) for cluster, contigs in groups.items()}


def final_summary(mc, table):
    """The final clusters of a map (mc, opened) as the plots of the validation
    read them (see metator.figures.plot_figures): by name, those of the round
    final that are genomes of the map, in its order, with their Length,
    Weighted completeness and Weighted redundancy, as the summary of the run
    computes them from the map (see metator.dump.genome_summary; table: the
    contig data of its contigs), where the validation drew the values of
    miComplete. A genome without them (a map without the marker genes of its
    contigs) is left out."""
    summary, _ = mtd.genome_summary(mc, table)
    final = mtd.final_history(mc)
    return {
        name: {column: float(summary.at[name, column]) for column in mtf.PLOTTED_COLUMNS}
        for name in summary.index
        if name in final and summary.loc[name, mtf.PLOTTED_COLUMNS].notna().all()
    }


def map_mags(mc):
    """The MAGs of a map (mc, opened), in the order of its genomes table: its
    genomes but __unbinned__ and the MGE genomes, those named after a cluster
    of its round mge (see metator.metacool.mge_genomes and
    metator.host.map_bins)."""
    mges = set(mtmc.mge_genomes(mc))
    return [str(name) for name in mc.genomes["name"] if str(name) != mtmc.UNBINNED_GENOME and str(name) not in mges]


def hosted_mges(metacool, mc):
    """The MGE clusters that each MAG of a map hosts (mc, opened; metacool, its
    path or URI, for the messages), by MAG, in the order of its genomes table,
    each list in the order of the round mge, as metator host stored them in
    the map (see metator.host.stored_hosts): the MAGs that host at least one;
    none for a map without hosts."""
    hosts = mth.stored_hosts(metacool, mc)
    if hosts is None:
        return {}
    return {name: mges for name, mges in hosts.mges_of().items() if mges}


def hosted_units(metacool, hosted):
    """The MGE clusters that each MAG of a map hosts (hosted: their names, by
    MAG, see hosted_mges; metacool, the path or URI of the map), as metacooler
    extract takes them, by MAG: the genomes of the map that bear their names,
    which metator mge --reassign made of them, and the contigs of the others,
    clusters of the round mge of the map alone (metator mge without
    --reassign, then metator host), in the order of the round.

    Returns
    -------
    dict
        By MAG, the tuple of the names of those genomes and of those contigs,
        lists."""
    with mtmc.read_errors(metacool):
        mc = mtmc.open_map(metacool)
        genomes = {str(name) for name in mc.genomes["name"]}
        units = {}
        for mag, mges in hosted.items():
            clusters = [name for name in mges if name not in genomes]
            contigs = [contig for name in clusters for contig in mc.cluster_contigs(mtcl.MGE, name)]
            units[mag] = ([name for name in mges if name in genomes], contigs)
    return units


def plot_inputs(mc, table):
    """What the plots of the final clusters of a map (mc, opened) are drawn from,
    as the validation draws them (see metator.figures.plot_figures): the length
    of its contigs, as a Size column, and the summary of its final clusters
    (see final_summary; table: the contig data of its contigs)."""
    return pd.DataFrame({"Size": mc.contigs["length"].to_numpy()}), final_summary(mc, table)


def write_cool_files(metacool, outdir, mags, hosted=None):
    """Write the cool file of each MAG of a map in outdir (made if missing):
    ``<MAG>.cool``, the contacts of its contigs and of those of the MGE
    clusters that it hosts (hosted: their names, by MAG, clusters of the round
    mge of the map, each a genome of the map once metator mge --reassign made
    it one, or its contigs otherwise: see hosted_units), as metacooler extract
    writes them, at the bins of the map, then
    balanced as cooler balance balances a cool file, the whole of it at once,
    with its defaults (the first two diagonals left out, bins with fewer than
    10 non-zero pixels masked...): the weight column of its bins. A cool file
    that cannot be balanced is a warning, and is kept without weights; one
    whose every bin is masked (too few bins, or contacts, for cooler balance)
    is a warning too, its weights all NaN. The cool files whose balancing
    stops at the iteration limit of cooler balance before it converges keep
    the weights of its last iteration: one warning names them all, once they
    are written, in place of cooler's warning for each (UNCONVERGED).

    Returns
    -------
    list of str
        The cool files written, in the order of mags.

    Raises
    ------
    metator.metacool.MetacoolError
        If metacooler cannot extract a MAG (a ValueError, KeyError or OSError
        of metacooler, message kept)."""
    import cooler
    import metacooler

    os.makedirs(outdir, exist_ok=True)
    units = hosted_units(metacool, hosted) if hosted else {}
    written, unconverged = [], []
    for mag in mags:
        path = join(outdir, f"{mag}.cool")
        genomes, contigs = units.get(mag, ([], []))
        with mtmc._metacooler_logging(), mtmc._as_metacool_errors(), mtmc.read_errors(metacool):
            metacooler.extract(metacool, genomes=[mag, *genomes], contigs=contigs or None, output=path)
        try:
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore", message=UNCONVERGED)
                weights, stats = cooler.balance_cooler(cooler.Cooler(path), store=True)
        except Exception as error:
            logger.warning(f"{path} is not balanced, and keeps its raw contacts only: {type(error).__name__}: {error}")
        else:
            if not np.isfinite(weights).any():
                logger.warning(
                    f"Every bin of {path} is masked by its balancing (too few bins, or contacts, for cooler balance): its "
                    "weights are all NaN, and its raw contacts are kept."
                )
            elif not stats.get("converged", True):
                unconverged.append(mag)
        written.append(path)
    if unconverged:
        logger.warning(
            f"The balancing of {len(unconverged)} of the {len(mags)} cool file(s) in {outdir} stopped at the iteration "
            "limit of cooler balance before it converged: their weights are those of its last iteration "
            f"({mtmc._shown(unconverged, show=str)})."
        )
    return written
