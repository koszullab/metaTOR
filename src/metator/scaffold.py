#!/usr/bin/env python3

"""The scaffolds of the MAGs of a map, by instaGRAAL.

The step scaffolds of a run (``metator scaffolds``, and ``metator pipeline``
whenever it can scaffold) orders and orients the contigs of each MAG of the
map of its clusters into scaffolds, from their Hi-C contacts, as instaGRAAL's
CPU mode does (``instagraal-endtoend --mode cpu``:
``instagraal-refine --extend on``, from the contigs alone, no GPU): refine
joins two contigs whose ends are each other's clear best partner, from the
contacts of the 50 kb next to each end; places the contigs under 15 kb where
their contacts clearly fit; joins whole scaffolds from the contacts of 200 kb
next to their ends (its second pass); and closes the circular chromosomes of
500 kb or more, which it cuts at their replication origin, found from their
GC skew. A MAG takes it about a second.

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
(SUMMARY_FILE). The map of the clusters stores them, in its order, in its
/scaffolds group (see map_scaffolds), which metator.cli stores in it
(metator.metacool.SCAFFOLD_ENTRY): the parts of the contigs of each scaffold,
in order, and the status of each MAG; metacooler reads back where each contig
is in them.

Then the map of the scaffolds (``<name>.scaffolds.metacool``, MAP_SUFFIX):
the map of the clusters, its contigs replaced by the scaffolds of the MAGs,
every other contig a sequence of its own (see sequence_pieces), in bins of
BINSIZE along each sequence. Its contacts are counted where the reads fall on
the scaffolds, from the pairs of the run: binned in bins of the contigs that
each fall within one bin of the scaffolds (see contig_bins), then moved onto
them (see write_scaffold_cool), which counts each read in the bin of the
scaffolds it falls in, as the pairs moved onto the scaffolds would be. From
the map, each bin of the map counts in the bin of the scaffolds that holds
its middle, as refine counts them. Its genomes are those of the map, with
their columns and those of the table of the MAGs (see scaffold_map). It
stores its sequences, as a map of contigs stores theirs (metacooler's
/sequences): each scaffold, as refine writes it, and each other contig (see
write_sequences), from the assembly or the bases that the map stores; or
the md5 of each alone (metator scaffolds --no-sequences).

instaGRAAL 0.3.0, the first with refine, is a dependency of metaTOR.
"""

import collections
import contextlib
import importlib.metadata
import importlib.util
import io
import os
import shutil
from dataclasses import dataclass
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

#: The map of the scaffolds, in SCAFFOLDS_DIR: <name>.scaffolds.metacool, for
#: the map of the clusters <name>.metacool (see scaffold_map).
MAP_SUFFIX = ".scaffolds.metacool"

#: The columns of the contigs table of the map that each sequence of the map
#: of the scaffolds has from those of its contigs: their mean, weighted by
#: their length (MEAN_COLUMNS), or their sum, rounded (SUM_COLUMNS); a contig
#: in parts shares its value between them by their length. The others are
#: not carried: the hits of each sequence are counted on the contacts of the
#: map of the scaffolds (see metator.network.contig_hits).
MEAN_COLUMNS = ("gc", "depth")
SUM_COLUMNS = ("n_restriction_sites",)

#: The columns of SUMMARY_FILE that the genomes table of the map of the
#: scaffolds has, for each MAG, and their names there.
GENOME_COLUMNS = {
    "scaffolds": "scaffolds",
    "scaffold_N50": "scaffold_N50",
    "largest_scaffold": "largest_scaffold",
    "circular": "circular_scaffolds",
    "status": "scaffold_status",
}

#: The pixels of a map read at a time, when they are moved onto the scaffolds.
CHUNKSIZE = 5_000_000

#: The status of a MAG in SUMMARY_FILE: scaffolded; skipped, the step did not
#: run refine on it (no contig of MIN_CONTIG_LENGTH, or more than MAX_CONTIGS
#: contigs); failed, refine stopped on it (too few contacts within its contigs,
#: most often). Its reason says why.
SCAFFOLDED, SKIPPED, FAILED = "scaffolded", "skipped", "failed"

#: How to install instaGRAAL for the step, which the refusal of a run without
#: it says. metaTOR depends on it, which pip installs with it: a run finds no
#: refine in an environment that lacks it, or holds an instaGRAAL before 0.3.0,
#: the first with refine.
INSTALL = 'pip install "instagraal>=0.3.0"'


class ScaffoldError(mtmc.MetacoolError):
    """The step scaffolds cannot run; the message says why."""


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


def refine_missing():
    """Why instaGRAAL's refine cannot be imported (see has_refine): that
    instaGRAAL is not installed, or is, without refine (its version then);
    None if it can."""
    if has_refine():
        return None
    version = instagraal_version()
    return "instaGRAAL is not installed" if version is None else f"instaGRAAL {version} is, without refine"


def check_refine():
    """Refuse a run without instaGRAAL's refine (see refine_missing): a
    ScaffoldError that says how to install it."""
    if (missing := refine_missing()) is not None:
        raise ScaffoldError(f"The step scaffolds needs instaGRAAL's refine, and {missing}: {INSTALL}.")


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


def tiled_bins(lengths, binsize=BINSIZE):
    """Bins of binsize along each contig (lengths: a Series of their lengths, by
    name, in order), the last one of a contig shorter: a DataFrame of chrom,
    start and end, as metacooler.from_pairs takes them."""
    sizes = lengths.to_numpy(dtype=np.int64)
    counts = -(-sizes // binsize)
    first = np.repeat(np.cumsum(counts) - counts, counts)
    starts = (np.arange(counts.sum()) - first) * binsize
    return pd.DataFrame(
        {
            "chrom": np.repeat(lengths.index.to_numpy(), counts),
            "start": starts,
            "end": np.minimum(starts + binsize, np.repeat(sizes, counts)),
        }
    )


def unknown_enzymes(names):
    """The names among names (a list) that Biopython knows no restriction enzyme
    of, in their order: Biopython's names are exact (DpnII, not dpnii, nor
    " DpnII")."""
    from Bio.Restriction import AllEnzymes

    # The names exactly as Biopython writes them: `in AllEnzymes` itself strips
    # a name in Biopython 1.80, the floor, and took " HinfI" for HinfI.
    known = {str(one) for one in AllEnzymes}
    return [name for name in names if name not in known]


def restriction_enzymes(enzyme):
    """The restriction enzymes of a Hi-C library, enzyme: their names, as
    Biopython writes them, separated by commas (DpnII,HinfI). Returns them as a
    Bio.Restriction.RestrictionBatch.

    Raises
    ------
    ScaffoldError
        If Biopython knows no enzyme of one of the names (see
        unknown_enzymes)."""
    from Bio.Restriction import RestrictionBatch

    names = enzyme.split(",")
    unknown = unknown_enzymes(names)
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
    # Imported once a MAG is scaffolded (instaGRAAL takes most of a second to
    # import); the run checked that it is there first (see check_refine).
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


#: The columns of the parts of the contigs of the scaffolds (see
#: read_info_frags), and their types.
LAYOUT_COLUMNS = {"sequence": str, "contig": str, "orientation": np.int64, "start": np.int64, "end": np.int64}

#: The complement of each base, IUPAC codes too, in either case, for a part of
#: a contig reverse complemented in a scaffold, as refine (Biopython)
#: complements it, and metacooler.export_scaffolds.
COMPLEMENT = str.maketrans("ACGTUMRWSYKVHDBNacgtumrwsykvhdbn", "TGCAAKYWSRMBDHVNtgcaakywsrmbdhvn")

#: The bases a line of the FASTA file of the sequences of the map of the
#: scaffolds holds (see write_sequences), as metacooler writes them.
LINE_WIDTH = 80


def read_info_frags(path):
    """The scaffolds of an info_frags file of refine (instaGRAAL's format: a
    line >NAME per scaffold, a header line, then a line per part of a contig,
    init_contig id_frag orientation start end, from 0, the end excluded), in
    their order: a DataFrame of sequence, contig, orientation (1, or -1 for a
    part reverse complemented), start and end, a row per part."""
    rows = []
    name = None
    with open(path) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith(">"):
                name = line[1:].strip()
            elif line and not line.startswith("init_contig"):
                contig, _, orientation, start, end = line.split("\t")[:5]
                rows.append((name, contig, int(orientation), int(start), int(end)))
    return pd.DataFrame(rows, columns=list(LAYOUT_COLUMNS)).astype(LAYOUT_COLUMNS)


def sequence_pieces(contigs, layout, junction=JUNCTION):
    """The sequences of the map of the scaffolds and the part of a contig that
    each stretch of them is: the scaffolds (layout: the parts of their contigs,
    see read_info_frags), then each other contig of the map (contigs: their
    genome and length, by name, in the order of the map), whole, a sequence of
    its own, in that order. Two parts of different contigs are apart by the
    junction, as refine writes the scaffolds; two parts of one contig, the ends
    of a circular scaffold cut in it, are not.

    Returns
    -------
    pieces : pandas.DataFrame
        A row per part, in the order of the sequences: sequence, contig,
        orientation, start and end, and offset, where it starts in its
        sequence.
    sequences : pandas.DataFrame
        The length and the genome of each sequence, by name, in order.

    Raises
    ------
    ScaffoldError
        If the layout names a contig that is not of the map, does not cover each
        of its contigs once, end to end (refine writes every contig of a MAG,
        whole, or in two parts at the cut of a circular scaffold), or names a
        scaffold as a contig of the map that is a sequence of its own."""
    lengths = contigs["length"].astype(np.int64)
    unknown = sorted(set(layout["contig"]) - set(lengths.index))
    if unknown:
        raise ScaffoldError(f"The layout of the scaffolds names contigs that are not of the map: {mtmc._shown(unknown)}.")
    parts = layout.sort_values(["contig", "start"], kind="stable")
    sizes = parts["end"] - parts["start"]
    previous = parts.groupby("contig", sort=False)["end"].shift(fill_value=0)
    covered = sizes.groupby(parts["contig"], sort=False).sum()
    uncovered = sorted(
        set(parts["contig"][(parts["start"] != previous) | (sizes <= 0)])
        | set(covered.index[covered.to_numpy() != lengths[covered.index].to_numpy()])
    )
    if uncovered:
        raise ScaffoldError(
            f"The layout of the scaffolds does not cover each of these contigs once, end to end: {mtmc._shown(uncovered)}."
        )
    others = lengths.index[~lengths.index.isin(covered.index)]
    clashes = sorted(set(layout["sequence"]) & set(others))
    if clashes:
        raise ScaffoldError(f"Scaffolds are named as contigs of the map: {mtmc._shown(clashes)}.")
    whole = pd.DataFrame({"sequence": others, "contig": others, "orientation": 1, "start": 0, "end": lengths[others].to_numpy()})
    pieces = pd.concat([layout, whole], ignore_index=True).astype({"orientation": np.int64, "start": np.int64, "end": np.int64})
    names = pieces["sequence"].to_numpy()
    first = np.r_[True, names[1:] != names[:-1]]
    joined = pd.Series(junctions(pieces), dtype=np.int64)
    sizes = pieces["end"] - pieces["start"]
    pieces["offset"] = (
        sizes.groupby(pieces["sequence"], sort=False).cumsum()
        - sizes
        + len(junction) * joined.groupby(pieces["sequence"], sort=False).cumsum()
    )
    ends = (pieces["offset"] + sizes).groupby(pieces["sequence"], sort=False).last()
    sequences = pd.DataFrame(
        {"length": ends, "genome": contigs["genome"][pieces["contig"][first].to_numpy()].to_numpy()}, index=ends.index
    )
    sequences.index.name = None
    return pieces, sequences


def junctions(pieces):
    """Whether each part of a contig of the sequences (pieces: their sequence
    and contig, in order) is joined to the part before it in its sequence by
    the junction, as refine writes the scaffolds: a part that follows a part
    of another contig is; the first part of a sequence, and a part that
    follows a part of its own contig (the ends of a circular scaffold cut in
    it), are not. A boolean array, in the order of the parts."""
    sequence, contig = pieces["sequence"], pieces["contig"]
    return ((sequence == sequence.shift()) & (contig != contig.shift())).to_numpy(dtype=bool)


def write_sequences(metacool, assembly, pieces, path, tmp_dir, junction=JUNCTION):
    """Write the sequences of the map of the scaffolds (pieces: the parts of the
    contigs of each, in order, see sequence_pieces) at path, as FASTA: a record
    each, in their order, its bases LINE_WIDTH to a line, the parts of its
    contigs, reverse complemented where they are turned, apart by the
    junction where they are of different contigs (see junctions), as refine
    writes the scaffolds. The bases of the contigs are those of the assembly
    (FASTA, plain or compressed with gzip), or without it (None) those that
    the map metacool stores: metacooler writes them in tmp_dir first, each
    once, in the order the sequences read them (metacooler.write_fasta, which
    checks them against the map), and a contig's are held only until its
    last part is written.

    Raises
    ------
    metator.metacool.MetacoolError
        If metacooler cannot write the bases of the contigs: the assembly lacks
        one, or gives one another length, or other bases than those whose md5s
        the map records; without it, the map stores no bases (a ValueError,
        KeyError or OSError of metacooler, message kept)."""
    import metacooler
    from Bio.SeqIO.FastaIO import SimpleFastaParser

    contigs = pieces["contig"].tolist()
    with mtmc._metacooler_logging(), mtmc._as_metacool_errors():
        written = metacooler.write_fasta(
            metacool,
            assembly,
            join(tmp_dir, "scaffold_contigs"),
            groups={"contigs": list(dict.fromkeys(contigs))},
            force=True,
            temp_dir=tmp_dir,
        )
    # The parts of each contig still to write, and the bases of the contigs
    # read and not yet written whole.
    left = collections.Counter(contigs)
    held = {}
    with open(written["contigs"]) as source, open(path, "w") as target:
        records = SimpleFastaParser(source)

        def bases_of(contig):
            # The contigs are written in the order the sequences first read
            # them: the next unread is the one asked for.
            while contig not in held:
                title, bases = next(records)
                held[title.split(None, 1)[0]] = bases
            return held[contig]

        current, parts = None, []

        def flush():
            if current is not None:
                sequence = "".join(parts)
                target.write(f">{current}\n")
                target.writelines(sequence[start : start + LINE_WIDTH] + "\n" for start in range(0, len(sequence), LINE_WIDTH))

        columns = (pieces[column].tolist() for column in ("sequence", "contig", "orientation", "start", "end"))
        for (name, contig, orientation, start, end), joined in zip(zip(*columns, strict=True), junctions(pieces), strict=True):
            if name != current:
                flush()
                current, parts = name, []
            if joined:
                parts.append(junction)
            bases = bases_of(contig)[start:end]
            parts.append(bases if orientation != -1 else bases.translate(COMPLEMENT)[::-1])
            left[contig] -= 1
            if not left[contig]:
                del held[contig]
        flush()


@dataclass
class Scaffolded:
    """What the step scaffolds made of the MAGs of a map (see scaffold).

    Attributes
    ----------
    table : pandas.DataFrame
        The table of the MAGs (SUMMARY_COLUMNS), as written (SUMMARY_FILE).
    layout : pandas.DataFrame
        The parts of the contigs of the scaffolds of the MAGs that refine
        scaffolded, those of each MAG in their order (see read_info_frags).
    circular : list of str
        The scaffolds that refine closed.
    settings : dict
        How the scaffolds were made, which the map of the scaffolds records
        (see scaffold), and the map of the clusters with them (see
        map_scaffolds): the version of instaGRAAL, where the contacts came
        from (pairs or map), the enzymes of the library, the junction and the
        bins that refine counts the contacts in."""

    table: pd.DataFrame
    layout: pd.DataFrame
    circular: list
    settings: dict


def map_scaffolds(scaffolded, entry):
    """The scaffolds that the map of the clusters stores (a
    metator.metacool.Scaffolds) of what the step made of its MAGs
    (scaffolded, see scaffold): the parts of the contigs of each scaffold, in
    order, the junction of the run before each part that follows a part of
    another contig (see junctions), and the circular scaffolds; the status
    of each MAG, and why the step skipped it, or refine stopped on it;
    entry: what the map records of the run (see metator.cli.scaffold_entry)."""
    layout = scaffolded.layout
    pieces = pd.DataFrame(
        {
            "scaffold": layout["sequence"].to_numpy(dtype=object),
            "contig": layout["contig"].to_numpy(dtype=object),
            "start": layout["start"].to_numpy(dtype=np.int64),
            "end": layout["end"].to_numpy(dtype=np.int64),
            "orientation": layout["orientation"].to_numpy(dtype=np.int64),
            "gap": junctions(layout) * len(scaffolded.settings["junction"]),
        }
    )
    table = scaffolded.table
    genomes = pd.DataFrame(
        {
            "genome": table["MAG"].astype(str).to_numpy(dtype=object),
            "status": table["status"].astype(str).to_numpy(dtype=object),
            "reason": table["reason"].fillna("").astype(str).to_numpy(dtype=object),
        }
    )
    return mtmc.Scaffolds(pieces, list(scaffolded.circular), genomes, entry)


def sequence_bins(sequences, binsize=BINSIZE):
    """Bins of binsize along each sequence (sequences: their length, by name, in
    order), the last one of a sequence shorter: a DataFrame of chrom, start and
    end."""
    return tiled_bins(sequences["length"], binsize)


def contig_bins(pieces, contigs, binsize=BINSIZE):
    """The bins of the contigs that the pairs are counted in for the map of the
    scaffolds: each part of a contig (pieces: see sequence_pieces) cut where a
    bin of binsize of its sequence starts, so that each bin of the contigs is
    within one of the sequences, whatever the orientation of its part. A
    DataFrame of chrom, start and end, from 0, the end excluded, along every
    contig, in the order of the contigs of the map (contigs, by name)."""
    offset, start, end = (pieces[column].to_numpy(dtype=np.int64) for column in ("offset", "start", "end"))
    size = end - start
    first = offset // binsize
    counts = (offset + size - 1) // binsize - first + 1
    part = np.repeat(np.arange(len(pieces)), counts)
    rank = np.arange(counts.sum()) - np.repeat(np.cumsum(counts) - counts, counts)
    # The stretch of each bin of the contigs on its sequence, then on its contig.
    low = np.maximum(offset[part], (first[part] + rank) * binsize) - offset[part]
    high = np.minimum(offset[part] + size[part], (first[part] + rank + 1) * binsize) - offset[part]
    forward = pieces["orientation"].to_numpy()[part] == 1
    bins = pd.DataFrame(
        {
            "chrom": pieces["contig"].to_numpy()[part],
            "start": np.where(forward, start[part] + low, end[part] - high),
            "end": np.where(forward, start[part] + high, end[part] - low),
        }
    )
    order = pd.Series(np.arange(len(contigs)), index=contigs.index)
    return bins.iloc[np.lexsort((bins["start"].to_numpy(), order[bins["chrom"]].to_numpy()))].reset_index(drop=True)


def lifted_bin_ids(bins, pieces, sequences, binsize=BINSIZE):
    """The bin of the map of the scaffolds (see sequence_bins) of each bin of a
    map of the contigs (bins: chrom, start and end): the one that holds its
    middle on its sequence (pieces, sequences: see sequence_pieces), the bin of
    the sequences that holds it whole for a bin of contig_bins. An array of bin
    ids, in the order of bins.

    Raises
    ------
    ScaffoldError
        If a bin is not on a contig of the pieces."""
    names = pd.Index(pd.unique(pieces["contig"]))
    code = names.get_indexer(pieces["contig"])
    chrom = names.get_indexer(bins["chrom"].astype(str))
    middle = (
        bins["start"].to_numpy(dtype=np.int64)
        + (bins["end"].to_numpy(dtype=np.int64) - bins["start"].to_numpy(dtype=np.int64) - 1) // 2
    )
    # The part of a contig that holds each middle: the last that starts before.
    shift = np.int64(2**40)
    keys = code.astype(np.int64) * shift + pieces["start"].to_numpy(dtype=np.int64)
    order = np.argsort(keys, kind="stable")
    found = np.searchsorted(keys[order], chrom.astype(np.int64) * shift + middle, side="right") - 1
    part = order[np.clip(found, 0, None)]
    start, end = pieces["start"].to_numpy()[part], pieces["end"].to_numpy()[part]
    lost = (chrom < 0) | (found < 0) | (code[part] != chrom) | (middle >= end)
    if lost.any():
        raise ScaffoldError(
            f"{int(lost.sum()):,} bin(s) of the map are on no contig of the scaffolds, such as "
            f"{bins['chrom'].astype(str).to_numpy()[lost][0]}."
        )
    offset = pieces["offset"].to_numpy()[part]
    position = np.where(pieces["orientation"].to_numpy()[part] == 1, offset + middle - start, offset + end - 1 - middle)
    counts = -(-sequences["length"].to_numpy(dtype=np.int64) // binsize)
    firsts = pd.Series(np.cumsum(counts) - counts, index=sequences.index)
    return firsts[pieces["sequence"].to_numpy()[part]].to_numpy() + position // binsize


def write_scaffold_cool(source, pieces, sequences, path, binsize=BINSIZE, chunksize=CHUNKSIZE):
    """Write the contacts of the map source on the sequences of the scaffolds
    (pieces, sequences: see sequence_pieces) as a cool file at path, in bins of
    binsize along them (see sequence_bins): each pixel of the map moved to the
    bins of the scaffolds of its two bins (see lifted_bin_ids), and those that
    meet in one summed. Returns the contacts (their sum).

    metacooler's writer of cool files writes it (metacooler.io._utils.write_cooler,
    which metacooler keeps private), not cooler.create_cooler. Every contig that
    no scaffold holds is a sequence of the map, some 200,000 in a metagenome,
    and cooler, at each file it writes (one per chunk of pixels, then the one it
    merges them into), first types the sequence of each bin as an HDF5 enum of
    their names: it takes a time that grows as the square of their number (some
    minutes at 200,000), and is lost, as HDF5 refuses an enum of more than some
    4,000 names, and cooler writes them as integers instead. metacooler's
    writer writes them as integers from the start. It also writes a map with
    no contact, which cooler's merge refuses ("No objects to concatenate").

    Raises
    ------
    metator.metacool.MetacoolError
        If the map cannot be read."""
    from metacooler.io._utils import write_cooler

    with mtmc.read_errors(source):
        mc = mtmc.open_map(source)
        target = lifted_bin_ids(mc.bins()[["chrom", "start", "end"]], pieces, sequences, binsize)
        chunks = mc.iter_pixels(chunksize)
        total = 0

        def lifted():
            nonlocal total
            for chunk in chunks:
                one, two = target[chunk["bin1_id"].to_numpy()], target[chunk["bin2_id"].to_numpy()]
                moved = pd.DataFrame(
                    {
                        "bin1_id": np.minimum(one, two),
                        "bin2_id": np.maximum(one, two),
                        "count": chunk["count"].to_numpy(dtype=np.int64),
                    }
                )
                total += int(moved["count"].sum())
                yield moved.groupby(["bin1_id", "bin2_id"], sort=True, as_index=False)["count"].sum()

        write_cooler(
            path,
            sequence_bins(sequences, binsize),
            lifted(),
            dtypes={"count": np.int64},
            ordered=False,
            temp_dir=os.path.dirname(os.path.abspath(path)),
        )
    return total


def scaffold_tables(mc, pieces, sequences, table, circular):
    """The tables that the map of the scaffolds is made with, from the map of
    the clusters (mc, opened): the contigs table, a row per sequence (pieces,
    sequences: see sequence_pieces), with its genome, the contigs of the
    assembly it holds (assembly_contigs), whether refine closed it (circular:
    the names of those it did, 1 or 0), and the columns of the contigs of the
    map that MEAN_COLUMNS and SUM_COLUMNS name; and the genomes table, the
    columns of that of the map but those metacooler computes (the size of each
    genome, the fingerprint of its contigs and the contact quality), and those
    of the table of the MAGs
    (table: see scaffold) that GENOME_COLUMNS names, for the MAGs."""
    sizes = pieces["end"] - pieces["start"]
    contigs_table = pd.DataFrame(
        {
            "contig_name": sequences.index,
            "genome_name": sequences["genome"].to_numpy(),
            "assembly_contigs": pieces.groupby("sequence", sort=False)["contig"].nunique()[sequences.index].to_numpy(),
            "circular": sequences.index.isin(set(circular)).astype(np.int64),
        }
    )
    of = mc.contigs.set_index(mc.contigs["name"].astype(str))
    lengths = of["length"].astype(np.int64)[pieces["contig"]].to_numpy()
    sequence = pieces["sequence"].to_numpy()
    for column in (*MEAN_COLUMNS, *SUM_COLUMNS):
        if column not in of.columns:
            continue
        values = pd.to_numeric(of[column], errors="coerce")[pieces["contig"]].to_numpy(dtype=float)
        known = ~np.isnan(values)
        # The share of each part: its length, for a mean; the part of its
        # contig that it is, for a sum.
        weights = sizes.to_numpy() * known if column in MEAN_COLUMNS else sizes.to_numpy() / lengths
        summed = pd.Series(np.where(known, values, 0.0) * weights).groupby(sequence, sort=False).sum()
        # A mean, by length; a count, a whole number, as metator network reads
        # it.
        summed = summed / pd.Series(weights).groupby(sequence, sort=False).sum() if column in MEAN_COLUMNS else summed.round()
        # A sequence none of whose contigs has a value has none.
        summed = summed.where(pd.Series(known).groupby(sequence, sort=False).any())
        contigs_table[column] = summed[sequences.index].to_numpy()
    from metacooler.schema import reserved_columns

    # Those that metacooler computes for the genomes of the map of the
    # scaffolds: their sizes, the fingerprint of their sequences and their
    # contact quality.
    computed = {*reserved_columns("genomes"), *GENOME_COLUMNS.values()}
    carried = [column for column in mc.genomes.columns if column not in computed and not column.startswith("qc_")]
    genomes_table = mc.genomes[carried].copy()
    genomes_table.insert(0, "genome_name", mc.genomes["name"].astype(str).to_numpy())
    summary = table.set_index("MAG")[list(GENOME_COLUMNS)].rename(columns=GENOME_COLUMNS)
    genomes_table = genomes_table.join(summary, on="genome_name")
    return contigs_table, genomes_table


def scaffold_map(
    metacool,
    output,
    contigs,
    layout,
    table,
    circular,
    tmp_dir,
    pairs=None,
    threads=1,
    junction=JUNCTION,
    metadata=None,
    assembly=None,
    bases=True,
):
    """Write the map of the scaffolds at output: the map of the clusters
    metacool, its contigs (contigs: their genome and length, by name, in its
    order) replaced by the scaffolds of the MAGs (layout: the parts of their
    contigs, see read_info_frags; circular: those refine closed), every other
    contig a sequence of its own (see sequence_pieces), in bins of BINSIZE
    along each; its genomes those of the map (see scaffold_tables; table: that
    of the MAGs, see scaffold). Its contacts are counted from the pairs files
    pairs (threads binning them), each read in the bin of the scaffolds it
    falls in (see contig_bins); without them, each bin of the map counts in the
    bin of the scaffolds that holds its middle (see write_scaffold_cool). The
    dendrograms of its genomes and sequences are computed when the map holds
    some. It stores its sequences (see write_sequences), from the assembly
    (FASTA, plain or compressed with gzip), or without it (None) from the
    bases that the map stores; their bases, or without bases the md5 of each
    alone. metadata: stored in the map, with metacooler's. The cool file, the
    tables and the sequences it is made from are written in tmp_dir.

    Raises
    ------
    ScaffoldError
        If the layout is not of the contigs of the map (see sequence_pieces).
    metator.metacool.MetacoolError
        If metacooler cannot read the map, the pairs or the bases of its
        contigs (see write_sequences), or write the map of the scaffolds (a
        ValueError, KeyError or OSError of metacooler, message kept)."""
    import metacooler

    pieces, sequences = sequence_pieces(contigs, layout, junction)
    scaffolds = int(sequences.index.isin(set(layout["sequence"])).sum())
    source = metacool
    if pairs:
        source = join(tmp_dir, "scaffold_bins.metacool")
        logger.info(
            f"The map of the scaffolds: the contacts of {len(pairs)} pairs file(s), counted where their reads fall on the "
            f"{scaffolds:,} scaffold(s) and the other {len(sequences) - scaffolds:,} contig(s), in bins of {BINSIZE:,} bp."
        )
        with mtmc._metacooler_logging(), mtmc._as_metacool_errors():
            metacooler.from_pairs(
                source,
                bins=contig_bins(pieces, contigs),
                pairs=list(pairs),
                contig_genome_map=None,
                qc=False,
                ps=False,
                nproc=threads,
                keep_partial=False,
            )
    else:
        logger.info(
            f"The map of the scaffolds: the contacts of the bins of {metacool}, each in the bin of {BINSIZE:,} bp of the "
            f"{scaffolds:,} scaffold(s) and the other {len(sequences) - scaffolds:,} contig(s) that holds its middle."
        )
    cool = join(tmp_dir, "scaffolds.cool")
    contacts = write_scaffold_cool(source, pieces, sequences, cool)
    with mtmc.read_errors(metacool):
        mc = mtmc.open_map(metacool)
        contigs_table, genomes_table = scaffold_tables(mc, pieces, sequences, table, circular)
        dendrograms = bool(mc.dendrograms)
    tables = {"contigs": contigs_table, "genomes": genomes_table}
    for name, frame in tables.items():
        frame.to_csv(join(tmp_dir, f"scaffolds_{name}.tsv"), sep="\t", index=False)
    fasta = join(tmp_dir, "scaffolds.fa")
    write_sequences(metacool, assembly, pieces, fasta, tmp_dir, junction)
    import metator.report as mtrp

    with mtmc._metacooler_logging(), mtmc._as_metacool_errors():
        metacooler.from_cool(
            cool,
            output,
            contig_genome_map=join(tmp_dir, "scaffolds_contigs.tsv"),
            genomes_table=join(tmp_dir, "scaffolds_genomes.tsv"),
            assembly_name=f"{mtrp.sample_name(metacool)}.scaffolds",
            metadata=metadata,
            keep_partial=False,
            fasta=fasta,
            sequences=bases,
            temp_dir=tmp_dir,
        )
        if dendrograms:
            metacooler.compute_dendrograms(output)
    logger.info(
        f"The map of the scaffolds, {len(sequences):,} sequence(s) ({scaffolds:,} scaffold(s)), {contacts:,} contact(s)"
        + (", with the dendrograms of its genomes and of their sequences" if dendrograms else "")
        + f", and {'the bases of its sequences' if bases else 'the md5 of each of its sequences'}: {output}"
    )


def scaffold(
    metacool,
    assembly,
    outdir,
    tmp_dir,
    pairs=None,
    threads=1,
    junction=JUNCTION,
    enzyme=None,
    command=None,
    sequences=True,
):
    """Scaffold the MAGs of the map metacool with instaGRAAL's refine, from the
    assembly (FASTA, plain or compressed with gzip; None: the bases that the
    map stores) and the contacts of the MAGs
    (see contact_maps: from the map, or from the pairs files of the run, pairs,
    counted in the restriction fragments of their contigs with enzyme, the
    enzymes of the library, see restriction_enzymes; unused without pairs), and
    write their scaffolds in outdir (made if missing; see write_mag_files),
    with the table of the MAGs (SUMMARY_FILE), then the map of the scaffolds,
    <name>.scaffolds.metacool (MAP_SUFFIX; see scaffold_map, the contacts from
    the pairs, or else from the map), when it scaffolded some, which records
    command, the command line of the run, and keeps the enzymes of the library
    that the metadata of the map records (metator.metacool.ENZYMES_KEY), as
    they are, and stores its sequences: their bases, or without sequences the
    md5 of each alone. tmp_dir: the temporary directory of the run, where the
    FASTA files of the contigs of the MAGs, their contact maps, the outputs of
    refine and what the map of the scaffolds is made from are written;
    threads: those binning the pairs; junction: the sequence between two
    contigs joined. The map itself is only read: what it stores of the
    scaffolds is returned (see map_scaffolds).

    A MAG without a contig of MIN_CONTIG_LENGTH, which refine would not join,
    or of more than MAX_CONTIGS contigs, is skipped, and one that refine stops
    on fails: the table says so, and why (SKIPPED, FAILED; the log too, the
    MAGs grouped by reason), and the other MAGs are scaffolded.

    Returns
    -------
    Scaffolded
        The table of the MAGs (SUMMARY_COLUMNS), as written, where each contig
        of the scaffolds is in them, and how they were made.

    Raises
    ------
    ScaffoldError
        If instaGRAAL's refine is not installed (see check_refine), Biopython
        knows no enzyme of one of the names of enzyme (see
        restriction_enzymes), the map does not resolve its contigs and no pairs
        are given (see contact_maps), or refine wrote scaffolds that are not of
        the contigs of a MAG (see sequence_pieces).
    metator.metacool.MetacoolError
        If the map cannot be read, or the FASTA files or the contact maps of the
        MAGs, or the map of the scaffolds, cannot be written."""
    check_refine()
    enzymes = None if enzyme is None else restriction_enzymes(enzyme)
    with mtmc.read_errors(metacool):
        mc = mtmc.open_map(metacool)
        mags, contigs = mags_and_contigs(mc)
        if not pairs:
            # A map whose bins cannot give the contacts, refused before
            # anything is written (see contact_maps).
            check_bins(metacool, mc)
        # The enzymes of the library that the metadata of the map records
        # (metator.metacool.ENZYMES_KEY), which the map of the scaffolds keeps
        # as they are, as every map that metaTOR writes from a map keeps them.
        kept = {key: mc.metadata[key] for key in [mtmc.ENZYMES_KEY] if key in mc.metadata}
    rows = {mag: _row(mag, lengths) for mag, lengths in mags.items()}
    chosen = [mag for mag, row in rows.items() if not row["reason"]]
    os.makedirs(outdir, exist_ok=True)
    # The parts of the contigs of each scaffold, and the circular scaffolds, of
    # the MAGs that refine scaffolded.
    layouts, circular = [], []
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
            layouts.append(read_info_frags(join(outdir, f"{mag}{REFINE_FILES['refined_info_frags.txt']}")))
            closed = [name.replace(REFINED_PREFIX, f"{mag}_scaffold_") for name in summary.get("circular", ())]
            circular += closed
            row = rows[mag]
            row.update(
                scaffolds=len(scaffolds),
                scaffold_N50=n50(scaffolds),
                largest_scaffold=max(scaffolds, default=0),
                circular=len(closed),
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
    settings = {
        "instagraal": instagraal_version(),
        "contacts": "pairs" if pairs else "map",
        "enzyme": enzyme if pairs else None,
        "junction": junction,
        "binsize": BINSIZE,
    }
    layout = pd.concat(layouts, ignore_index=True) if layouts else pd.DataFrame(columns=list(LAYOUT_COLUMNS))
    layout = layout.astype(LAYOUT_COLUMNS)
    if layouts:
        import metator.report as mtrp

        scaffold_map(
            metacool,
            join(outdir, f"{mtrp.sample_name(metacool)}{MAP_SUFFIX}"),
            contigs,
            layout,
            table,
            circular,
            tmp_dir,
            pairs=pairs,
            threads=threads,
            junction=junction,
            metadata={
                **({"commands": [command]} if command else {}),
                **kept,
                "metator": {mtmc.SCAFFOLD_ENTRY: {"map": str(metacool), **settings}},
            },
            assembly=assembly,
            bases=sequences,
        )
    else:
        logger.info(f"No MAG scaffolded: no map of the scaffolds ({MAP_SUFFIX}).")
    return Scaffolded(table, layout, circular, settings)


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
