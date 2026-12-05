#!/usr/bin/env python3

"""The scaffolds of the MAGs of a map, by instaGRAAL.

The step scaffold of a run (``metator scaffold``, ``metator pipeline
--scaffold``) orders and orients the contigs of each MAG of the map of its
clusters into scaffolds, from their Hi-C contacts, as instaGRAAL's CPU mode
does (``instagraal-endtoend --mode cpu``: ``instagraal-refine --extend on``,
from the contigs alone, no GPU): refine joins two contigs whose ends are each
other's clear best partner, from the contacts of the 50 kb next to each end;
places the contigs under 15 kb where their contacts clearly fit; joins whole
scaffolds from the contacts of 200 kb next to their ends (its second pass);
and closes the circular chromosomes of 500 kb or more, which it cuts at their
replication origin, found from their GC skew. A MAG takes it about a second.

refine counts the contacts of a contig in bins of 5 kb along it (BINSIZE),
each bin of the contact map of the MAG in the one that holds its middle, and
the map must resolve them. instaGRAAL makes it with a bin per restriction
fragment, each read in the fragment it falls in (instagraal-pre); the step
makes the same from the pairs of the run, with the enzymes of the library
(see restriction_fragments), and refine then gives the scaffolds of
instagraal-endtoend --mode cpu. Without them, the pairs are binned at 5 kb
(see tiled_bins): a pair of reads in one fragment, on either side of the
bound between two bins, is counted between the two rather than within one,
which refine drops, and some joins change. Without pairs, the bins of the map
of the run are read, when they are within its contigs (see resolves_contigs:
one bin per restriction fragment, or 1 kb, as hicstuff pipeline -M metacool
makes it); a run makes its map from pairs or BAM files with one bin per
contig, which tells nothing of where the contacts are on a contig.

The step writes in ``scaffolds/`` (SCAFFOLDS_DIR) of the output directory,
for each MAG, its scaffolds and what refine wrote of them, the scaffolds
named after it (``<MAG>_scaffold_1``...), and a table of the MAGs
(SUMMARY_FILE). It reads the map, and stores nothing in it.

instaGRAAL is an optional dependency (``pip install "metator[scaffold]"``):
Python 3.10 to 3.12, as instaGRAAL itself.
"""

import contextlib
import importlib.metadata
import importlib.util
import io
import os
import shutil
from os.path import join

import numpy as np
import pandas as pd

import metator.metacool as mtmc
import metator.outputs as mto
from metator.log import logger

#: The directory of the scaffolds in the output directory of a run.
SCAFFOLDS_DIR = "scaffolds"

#: The table of the MAGs and their scaffolds, in SCAFFOLDS_DIR.
SUMMARY_FILE = "scaffolds.txt"

#: The bins, in bp, that refine counts the contacts of a contig in
#: (instagraal.refine.DEFAULT_BINSIZE): the pairs are binned at this size
#: without the enzymes of the library, and the bins of a map that resolves the
#: contigs are at most this wide.
BINSIZE = 5_000

#: The most contigs of a MAG that the step scaffolds: refine compares every
#: contig end with every other, in matrices of about 256 bytes times the square
#: of the number of contigs (some 6 GB at 5,000), the limit of
#: instagraal-endtoend (REFINE_MAX_CONTIGS).
MAX_CONTIGS = 5_000

#: The shortest contig, in bp, that refine joins to another
#: (instagraal.refine.DEFAULT_MIN_CONTIG_LENGTH): the shorter ones it only
#: places between them. A MAG without one is not scaffolded.
MIN_CONTIG_LENGTH = 15_000

#: The sequence between two contigs joined in a scaffold: that of
#: instagraal-endtoend.
JUNCTION = "NNNNNN"

#: The prefix of the names that refine gives the scaffolds, followed by their
#: number, which the step names after their MAG (<MAG>_scaffold_<number>).
REFINED_PREFIX = "refined_scaffold_"

#: The files of refine, in its output directory, and the files of each MAG that
#: the step writes from them (<MAG><suffix>), in SCAFFOLDS_DIR.
REFINE_FILES = {
    "refined_genome.fa": ".fa",
    "refined_info_frags.txt": ".info_frags.txt",
    "junctions.tsv": ".junctions.tsv",
    "refine_report.txt": ".report.txt",
}

#: The columns of SUMMARY_FILE.
SUMMARY_COLUMNS = [
    "MAG",
    "contigs",
    "length",
    "contig_N50",
    "scaffolds",
    "scaffold_N50",
    "largest_scaffold",
    "circular",
    "status",
    "reason",
]

#: The status of a MAG in SUMMARY_FILE: scaffolded; skipped, the step did not
#: run refine on it (no contig of MIN_CONTIG_LENGTH, or more than MAX_CONTIGS
#: contigs); failed, refine stopped on it (too few contacts within its contigs,
#: most often). Its reason says why.
SCAFFOLDED, SKIPPED, FAILED = "scaffolded", "skipped", "failed"

#: How to install instaGRAAL for the step, which the refusal of a run without
#: it says. refine is in no release of instaGRAAL yet (0.2.0 lacks it): until
#: the release that brings it, the extra resolves to nothing on PyPI, and
#: instaGRAAL is installed from GitHub.
INSTALL = (
    'pip install "metator[scaffold]", or, until the release of instaGRAAL that brings refine (0.2.0 lacks it), pip '
    'install "instagraal @ git+https://github.com/koszullab/instaGRAAL"; instaGRAAL runs on Python 3.10 to 3.12'
)


class ScaffoldError(mtmc.MetacoolError):
    """The step scaffold cannot run; the message says why."""


def has_refine():
    """Whether instaGRAAL's refine (instagraal.refine) can be imported."""
    try:
        return importlib.util.find_spec("instagraal.refine") is not None
    except ModuleNotFoundError:
        # No instagraal package: find_spec imports the parent of a submodule.
        return False


def instagraal_version():
    """The version of instaGRAAL that is installed; None for none."""
    try:
        return importlib.metadata.version("instagraal")
    except importlib.metadata.PackageNotFoundError:
        return None


def check_refine():
    """Refuse a run without instaGRAAL's refine (see has_refine): a
    ScaffoldError that says how to install it."""
    if not has_refine():
        version = instagraal_version()
        installed = "instaGRAAL is not installed" if version is None else f"instaGRAAL {version} is, without refine"
        raise ScaffoldError(f"The step scaffold needs instaGRAAL's refine, and {installed}: {INSTALL}.")


def resolves_contigs(mc):
    """Whether the bins of a map (mc, opened) resolve its contigs as refine reads
    them: more bins than contigs, and bins at most BINSIZE wide on median (a
    map at 1 kb, or of one bin per restriction fragment, as hicstuff pipeline
    -M metacool makes it). A map of one bin per contig, as a run makes it from
    pairs or BAM files, does not."""
    bins = mc.bins()
    widths = bins["end"].to_numpy() - bins["start"].to_numpy()
    return len(bins) > len(mc.contigs) and float(np.median(widths)) <= BINSIZE


def check_bins(metacool, mc):
    """Refuse a map (metacool, mc: opened) whose bins do not resolve its contigs
    (see resolves_contigs), when no pairs are given to count their contacts
    from: a ScaffoldError that says what to give."""
    if not resolves_contigs(mc):
        raise ScaffoldError(
            f"{metacool} has one bin per contig (or bins wider than {BINSIZE:,} bp), which tells nothing of where the "
            "contacts of a contig are, and refine reads the contacts next to its ends: give the pairs files of the run "
            "(--pairs), or a map whose bins are within the contigs (hicstuff pipeline -M metacool, one bin per "
            "restriction fragment, or --binning 1000)."
        )


def n50(lengths):
    """The N50 of lengths: the length from which the longest make half of their
    sum (0 for none)."""
    ordered = np.sort(np.asarray(lengths, dtype=np.int64))[::-1]
    if not len(ordered):
        return 0
    return int(ordered[np.searchsorted(np.cumsum(ordered), ordered.sum() / 2)])


def fasta_lengths(path):
    """The length of each record of a FASTA file, in its order."""
    lengths = []
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                lengths.append(0)
            elif lengths:
                lengths[-1] += len(line.strip())
    return lengths


def mags_and_contigs(mc):
    """The MAGs of a map (mc, opened; see metator.outputs.map_mags), in the order
    of its genomes table, with the lengths of their contigs, by MAG; and the
    contigs of the map, by name, with their genome and their length (a
    DataFrame, in the order of the map)."""
    names = mc.genomes["name"].astype(str).to_numpy()
    contigs = pd.DataFrame(
        {"genome": names[mc.contigs["genome_id"].to_numpy()], "length": mc.contigs["length"].to_numpy()},
        index=mc.contigs["name"].astype(str).to_numpy(),
    )
    grouped = contigs.groupby("genome", sort=False)["length"]
    lengths = {genome: group.to_numpy() for genome, group in grouped}
    return {mag: lengths.get(mag, np.array([], dtype=np.int64)) for mag in mto.map_mags(mc)}, contigs


def tiled_bins(lengths):
    """Bins of BINSIZE along each contig (lengths: a Series of their lengths, by
    name, in order), the last one of a contig shorter: a DataFrame of chrom,
    start and end, as metacooler.from_pairs takes them."""
    sizes = lengths.to_numpy(dtype=np.int64)
    counts = -(-sizes // BINSIZE)
    first = np.repeat(np.cumsum(counts) - counts, counts)
    starts = (np.arange(counts.sum()) - first) * BINSIZE
    return pd.DataFrame(
        {
            "chrom": np.repeat(lengths.index.to_numpy(), counts),
            "start": starts,
            "end": np.minimum(starts + BINSIZE, np.repeat(sizes, counts)),
        }
    )


def restriction_enzymes(enzyme):
    """The restriction enzymes of a Hi-C library, enzyme: their names, as
    Biopython writes them, separated by commas (DpnII,HinfI). Returns them as a
    Bio.Restriction.RestrictionBatch.

    Raises
    ------
    ScaffoldError
        If Biopython knows no enzyme of one of the names."""
    from Bio.Restriction import AllEnzymes, RestrictionBatch

    names = enzyme.split(",")
    unknown = [name for name in names if name not in AllEnzymes]
    if unknown:
        raise ScaffoldError(
            f"Biopython knows no restriction enzyme named {', '.join(map(repr, unknown))}: give the enzymes of the "
            "library as Biopython names them, separated by commas, such as DpnII or DpnII,HinfI."
        )
    return RestrictionBatch(names)


def restriction_fragments(fasta, enzymes):
    """The restriction fragments of the contigs of a FASTA file (enzymes: see
    restriction_enzymes), as instagraal-pre digests them: each contig cut where
    any of the enzymes cuts it (Biopython's search, the contig linear). A
    DataFrame of chrom, start and end (from 0, the end excluded), in the order
    of the file."""
    from Bio import SeqIO

    frames = []
    for record in SeqIO.parse(fasta, "fasta"):
        cuts = set()
        for found in enzymes.search(record.seq).values():
            cuts.update(found)
        # Biopython gives the position of the first base after each cut, from 1.
        bounds = np.unique(np.r_[0, np.array(sorted(cuts), dtype=np.int64) - 1, len(record.seq)])
        frames.append(pd.DataFrame({"chrom": record.id, "start": bounds[:-1], "end": bounds[1:]}))
    if not frames:
        return pd.DataFrame({"chrom": pd.Series(dtype=str), "start": pd.Series(dtype=np.int64), "end": pd.Series(dtype=np.int64)})
    return pd.concat(frames, ignore_index=True)


def pair_bins(contigs, chosen, fragments=None):
    """The bins that the pairs of a run are counted in (see contact_maps), along
    every contig of the map (contigs: their genome and length, by name, in
    order): along those of the MAGs to scaffold (chosen: a boolean Series, by
    contig), their restriction fragments (fragments: see
    restriction_fragments), or, without them, bins of BINSIZE (see
    tiled_bins); a bin for each other contig, whose contacts the step does not
    read. A DataFrame of chrom, start and end, in the order of the contigs."""
    lengths = contigs["length"]
    mask = chosen.to_numpy()
    within = tiled_bins(lengths[mask]) if fragments is None else fragments
    whole = pd.DataFrame(
        {"chrom": lengths.index[~mask], "start": np.zeros((~mask).sum(), dtype=np.int64), "end": lengths[~mask].to_numpy()}
    )
    bins = pd.concat([within, whole], ignore_index=True)
    rank = pd.Series(np.arange(len(lengths)), index=lengths.index)
    order = np.lexsort((bins["start"].to_numpy(), rank[bins["chrom"]].to_numpy()))
    return bins.iloc[order].reset_index(drop=True).astype({"start": np.int64, "end": np.int64})


def contact_maps(metacool, mc, mags, contigs, pairs, tmp_dir, threads=1, fragments=None):
    """Write the contact map of each MAG (mags: their names) as refine reads it,
    a cool file of its contigs, in tmp_dir: from the map metacool (mc, opened),
    with pairs None, when its bins resolve its contigs (see resolves_contigs);
    from the pairs files (pairs) otherwise, counted in the restriction
    fragments of the contigs of the MAGs (fragments: see
    restriction_fragments), or else in bins of BINSIZE along them (see
    pair_bins; contigs: those of the map, with their genome and length, by
    name), every contig but those of the MAGs in __unbinned__, as metacooler
    create pairs bins them (the contacts of every library summed). Returns the
    cool file of each MAG, by name.

    Raises
    ------
    ScaffoldError
        If the map does not resolve its contigs and no pairs are given.
    metator.metacool.MetacoolError
        If metacooler cannot bin the pairs or extract the MAGs (a ValueError,
        KeyError or OSError of metacooler, message kept)."""
    import metacooler

    source = metacool
    if pairs:
        source = join(tmp_dir, "mags.metacool")
        chosen = contigs["genome"].isin(set(mags))
        if fragments is None:
            counted = (
                f"in bins of {BINSIZE:,} bp along their contigs (instaGRAAL counts them in their restriction fragments, "
                "with the enzymes of the library: see --enzyme)"
            )
        else:
            counted = f"in the {len(fragments):,} restriction fragments of their contigs, as instaGRAAL counts them"
        logger.info(f"The contacts of the {len(mags)} MAG(s) to scaffold, from {len(pairs)} pairs file(s), {counted}.")
        with mtmc._metacooler_logging(), mtmc._as_metacool_errors():
            metacooler.from_pairs(
                source,
                # Every contig of the map, so that a pair on none of them is
                # one that is not of the assembly, which metacooler warns of;
                # its bins, as the pairs of BAM files list no contig lengths.
                bins=pair_bins(contigs, chosen, fragments),
                pairs=list(pairs),
                contig_genome_map=dict(zip(contigs.index[chosen], contigs["genome"][chosen], strict=True)),
                # No statistics of the reads.
                qc=False,
                ps=False,
                nproc=threads,
                keep_partial=False,
            )
    else:
        check_bins(metacool, mc)
        logger.info(f"The contacts of the {len(mags)} MAG(s) to scaffold, from the bins of {metacool}.")
    prefix = join(tmp_dir, "contacts")
    with mtmc._metacooler_logging(), mtmc._as_metacool_errors(), mtmc.read_errors(source):
        metacooler.extract(source, genomes=list(mags), output=prefix, split=True, force=True)
    return {mag: f"{prefix}_{mag}.cool" for mag in mags}


def run_refine(cool, fasta, outdir, junction=JUNCTION):
    """Scaffold the contigs of a MAG (fasta: their records) from its contact map
    (cool) as instagraal-endtoend --mode cpu does: instaGRAAL's refine, its
    second pass on (extend "on"), its other parameters as instaGRAAL sets them;
    junction between two contigs joined. refine writes its files in outdir and
    prints its report, which is kept in its file only. Returns the summary of
    refine (see instagraal.refine.run_refine)."""
    # An optional dependency (the extra scaffold), which Python 3.13 and later
    # do not install.
    from instagraal.refine import run_refine as refine

    with contextlib.redirect_stdout(io.StringIO()):
        return refine(None, cool, fasta, outdir, junction=junction, extend="on")


def write_mag_files(mag, refined, outdir):
    """Write the scaffolds of a MAG (mag) in outdir from what refine wrote in
    refined (REFINE_FILES): its scaffolds named after it
    (<MAG>_scaffold_<number>, for refine's refined_scaffold_<number>) in the four
    files. Returns the lengths of its scaffolds, in their order."""
    for name, suffix in REFINE_FILES.items():
        with open(join(refined, name)) as source, open(join(outdir, f"{mag}{suffix}"), "w") as target:
            for line in source:
                target.write(line.replace(REFINED_PREFIX, f"{mag}_scaffold_"))
    return fasta_lengths(join(outdir, f"{mag}.fa"))


def scaffold(metacool, assembly, outdir, tmp_dir, pairs=None, threads=1, junction=JUNCTION, enzyme=None):
    """Scaffold the MAGs of the map metacool with instaGRAAL's refine, from the
    assembly (FASTA, plain or compressed with gzip) and the contacts of the MAGs
    (see contact_maps: from the map, or from the pairs files of the run, pairs,
    counted in the restriction fragments of their contigs with enzyme, the
    enzymes of the library, see restriction_enzymes; unused without pairs), and
    write their scaffolds in outdir (made if missing; see write_mag_files),
    with the table of the MAGs (SUMMARY_FILE). tmp_dir: the temporary directory
    of the run, where the FASTA files of the contigs of the MAGs, their contact
    maps and the outputs of refine are written; threads: those binning the
    pairs; junction: the sequence between two contigs joined.

    A MAG without a contig of MIN_CONTIG_LENGTH, which refine would not join,
    or of more than MAX_CONTIGS contigs, is skipped, and one that refine stops
    on fails: the table says so, and why (SKIPPED, FAILED; the log too, the
    MAGs grouped by reason), and the other MAGs are scaffolded.

    Returns
    -------
    pandas.DataFrame
        The table of the MAGs (SUMMARY_COLUMNS), as written.

    Raises
    ------
    ScaffoldError
        If instaGRAAL's refine is not installed (see check_refine), Biopython
        knows no enzyme of one of the names of enzyme (see
        restriction_enzymes), or the map does not resolve its contigs and no
        pairs are given (see contact_maps).
    metator.metacool.MetacoolError
        If the map cannot be read, or the FASTA files or the contact maps of the
        MAGs cannot be written."""
    check_refine()
    enzymes = None if enzyme is None else restriction_enzymes(enzyme)
    with mtmc.read_errors(metacool):
        mc = mtmc.open_map(metacool)
        mags, contigs = mags_and_contigs(mc)
        if not pairs:
            # A map whose bins cannot give the contacts, refused before
            # anything is written (see contact_maps).
            check_bins(metacool, mc)
    rows = {mag: _row(mag, lengths) for mag, lengths in mags.items()}
    chosen = [mag for mag, row in rows.items() if not row["reason"]]
    os.makedirs(outdir, exist_ok=True)
    if chosen:
        version = instagraal_version()
        logger.info(
            f"Scaffolding the {len(chosen)} MAG(s) with instaGRAAL{'' if version is None else ' ' + version}'s refine, as "
            "its CPU mode runs it."
        )
        fasta_dir = join(tmp_dir, "mags")
        mto.write_fasta_files(metacool, assembly, fasta_dir, genomes=chosen, temp_dir=tmp_dir, stitched=False)
        fragments = None
        if pairs and enzymes is not None:
            fragments = pd.concat(
                [restriction_fragments(join(fasta_dir, f"{mag}.fa"), enzymes) for mag in chosen], ignore_index=True
            )
        cools = contact_maps(metacool, mc, chosen, contigs, pairs, tmp_dir, threads, fragments)
        for mag in chosen:
            refined = join(tmp_dir, "refined", mag)
            try:
                summary = run_refine(cools[mag], join(fasta_dir, f"{mag}.fa"), refined, junction)
            except Exception as error:
                # refine refuses a MAG whose contacts it cannot read (a
                # ValueError, its message the reason); another error is
                # unexpected, and its type says so.
                reason = str(error) if isinstance(error, ValueError) else f"{type(error).__name__}: {error}"
                rows[mag].update(status=FAILED, reason=f"refine stopped: {reason.rstrip('.')}")
                continue
            scaffolds = write_mag_files(mag, refined, outdir)
            # refine's files, in the temporary directory, are the step's now.
            shutil.rmtree(refined, ignore_errors=True)
            row = rows[mag]
            row.update(
                scaffolds=len(scaffolds),
                scaffold_N50=n50(scaffolds),
                largest_scaffold=max(scaffolds, default=0),
                circular=len(summary.get("circular", ())),
                status=SCAFFOLDED,
            )
            logger.info(
                f"{mag}: {row['contigs']} contig(s), N50 {row['contig_N50']:,} bp, in {row['scaffolds']} scaffold(s), "
                f"N50 {row['scaffold_N50']:,} bp" + (f", {row['circular']} circular" if row["circular"] else "")
            )
    table = pd.DataFrame([rows[mag] for mag in mags], columns=SUMMARY_COLUMNS)
    table.to_csv(join(outdir, SUMMARY_FILE), sep="\t", index=False)
    log_unscaffolded(table)
    done = int((table["status"] == SCAFFOLDED).sum())
    logger.info(f"The scaffolds of {done} of the {len(table)} MAG(s) of {metacool}, and their table: {outdir}")
    return table


def _row(mag, lengths):
    """The row of a MAG in the table of the MAGs, before it is scaffolded: its
    contigs (lengths); no scaffold yet, and the reason it is skipped, if it is
    (SKIPPED: none, no contig of MIN_CONTIG_LENGTH, or more than MAX_CONTIGS
    contigs), else none yet."""
    if not len(lengths):
        reason = "no contig"
    elif len(lengths) > MAX_CONTIGS:
        reason = f"more than {MAX_CONTIGS:,} contigs, which refine compares two by two, in memory"
    elif max(lengths) < MIN_CONTIG_LENGTH:
        reason = f"no contig of {MIN_CONTIG_LENGTH:,} bp or more, which refine joins"
    else:
        reason = ""
    return {
        "MAG": mag,
        "contigs": len(lengths),
        "length": int(np.sum(lengths)),
        "contig_N50": n50(lengths),
        "scaffolds": pd.NA,
        "scaffold_N50": pd.NA,
        "largest_scaffold": pd.NA,
        "circular": pd.NA,
        "status": SKIPPED if reason else "",
        "reason": reason,
    }


def log_unscaffolded(table):
    """Log the MAGs of the table of a run (see scaffold) that it did not
    scaffold, a line per status and reason: skipped ones as an information,
    failed ones as a warning."""
    unscaffolded = table[table["status"] != SCAFFOLDED]
    for (status, reason), group in unscaffolded.groupby(["status", "reason"], sort=False):
        mags = list(group["MAG"])
        message = f"{len(mags)} MAG(s) {status}, {reason}: {mtmc._shown(mags, show=str)}."
        if status == FAILED:
            logger.warning(message)
        else:
            logger.info(message)
