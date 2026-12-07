"""A synthetic community for CI's end-to-end jobs (ci.yml, the jobs End to
end): its assembly, depth, Hi-C pairs and truth, as tests/synthetic.py
simulates them, and, with --reads, the pairs as 100 bp Hi-C reads.

From the repository's root: python -m tests.e2e.simulate OUTDIR --community
reads|pairs [--reads [--junctions SHARE]]. Writes in OUTDIR assembly.fa,
depth.txt, synthetic.pairs, truth.tsv (one row per contig), molecules.tsv (one
row per genome or MGE: its kind, length, host and whether it is circular),
mges.txt (the MGE contigs, for metator pipeline --mges) and, with --reads,
R1.fq.gz and R2.fq.gz. The same arguments draw the same community and reads."""

import argparse
import gzip
from pathlib import Path

import numpy as np

from tests import synthetic

G = synthetic.GenomeSpec
M = synthetic.MgeSpec

# Each community: the arguments of synthetic.make_metagenome. Both are large
# enough for instaGRAAL's refine, which needs contacts inside contigs at several
# distances to measure how they decay (tests/synthetic.py's default community,
# of genomes of about 100 kb, is too small).
COMMUNITIES = {
    # The community of tests/test_scaffold.py, which refine scaffolds, with two
    # more genomes and the default MGEs: 77 contigs, 2.18 Mb. Small, because
    # its reads are aligned in the job.
    "reads": dict(
        seed=20251114,
        genomes=(
            G("genome_1", gc=0.35, abundance=1.0, length=520_000),
            G("genome_2", gc=0.55, abundance=1.5, length=240_000),
            G("genome_3", gc=0.45, abundance=0.8, length=1_000_000),
            G("genome_4", gc=0.65, abundance=2.0, length=400_000, circular=False),
        ),
        n_pairs=800_000,
        contig_median=30_000,
        contig_sigma=0.5,
        contig_bounds=(4_000, 70_000),
        p_noise=0.01,
        intra_uniform=0.05,
    ),
    # Closer to a real run, since nothing is aligned: 9 genomes of 0.5 to 3 Mb,
    # circular and linear, in contigs of 3 to 100 kb, and 4 MGEs.
    "pairs": dict(
        seed=20261207,
        genomes=(
            G("genome_1", gc=0.32, abundance=1.0, length=2_000_000),
            G("genome_2", gc=0.38, abundance=2.5, length=1_200_000),
            G("genome_3", gc=0.42, abundance=0.7, length=3_000_000),
            G("genome_4", gc=0.46, abundance=1.8, length=800_000, circular=False),
            G("genome_5", gc=0.50, abundance=1.2, length=2_500_000),
            G("genome_6", gc=0.54, abundance=3.0, length=500_000),
            G("genome_7", gc=0.58, abundance=0.9, length=1_600_000, circular=False),
            G("genome_8", gc=0.63, abundance=1.5, length=1_000_000),
            G("genome_9", gc=0.68, abundance=2.2, length=1_800_000),
        ),
        mges=(
            M("phage_1", host="genome_2", gc=0.45, abundance=6.0, contig_lengths=(30_000, 12_000)),
            M("phage_2", host="genome_5", gc=0.40, abundance=4.0, contig_lengths=(45_000,)),
            M("plasmid_1", host="genome_6", gc=0.52, abundance=10.0, contig_lengths=(60_000,)),
            M("plasmid_2", host="genome_9", gc=0.60, abundance=8.0, contig_lengths=(25_000, 15_000)),
        ),
        n_pairs=1_500_000,
        contig_median=25_000,
        contig_sigma=0.8,
        contig_bounds=(3_000, 100_000),
        p_noise=0.01,
        intra_uniform=0.05,
    ),
}

READ_LENGTH = 100


def write_molecules(metagenome, path):
    """One row per genome or MGE: Name, Kind, Length, Circular and Host."""
    with open(path, "w") as out:
        out.write("Name\tKind\tLength\tCircular\tHost\n")
        for molecule in metagenome.molecules:
            out.write(f"{molecule.name}\t{molecule.kind}\t{molecule.length}\t{molecule.circular}\t{molecule.host or ''}\n")


def write_reads(metagenome, r1_path, r2_path, junctions=0.0, seed=1, length=READ_LENGTH):
    """Each pair as two reads of length bp, read from the assembly at the
    pair's positions and strands: from pos on strand +, up to pos on strand -
    (reverse complemented), clamped within the contig.

    A share junctions of the pairs, drawn with seed, are short inserts that
    span a DpnII ligation junction (GATCGATC), which both reads cross, as
    hicstuff's mode cutsite expects them: read 1 is the start of its own read,
    the junction, then the reverse complement of the start of read 2, and read
    2 the other way round; each part is 30 bp or more."""
    contigs = {contig.name: contig.seq for contig in metagenome.contigs}
    quality = "I" * length
    junction = "GATCGATC"

    def read(name, pos, strand):
        seq = contigs[name]
        if strand == "+":
            start = min(max(pos - 1, 0), len(seq) - length)
            return seq[start : start + length]
        end = max(min(pos, len(seq)), length)
        return synthetic.reverse_complement(seq[end - length : end])

    pairs = metagenome.pairs
    rng = np.random.default_rng(seed)
    chimeric = rng.random(len(pairs)) < junctions
    # The bp of read 1 before the junction.
    split = rng.integers(30, length - len(junction) - 30 + 1, len(pairs))
    columns = (pairs[c].to_numpy() for c in ("readID", "chr1", "pos1", "strand1", "chr2", "pos2", "strand2"))
    # Level 1: level 9, gzip's default, takes most of the time.
    with gzip.open(r1_path, "wt", compresslevel=1) as r1, gzip.open(r2_path, "wt", compresslevel=1) as r2:
        for rid, c1, p1, s1, c2, p2, s2, cut, a in zip(*columns, chimeric, split, strict=True):
            seq1, seq2 = read(c1, int(p1), s1), read(c2, int(p2), s2)
            if cut:
                b = length - len(junction) - a
                seq1, seq2 = (
                    seq1[:a] + junction + synthetic.reverse_complement(seq2[:b]),
                    seq2[:b] + junction + synthetic.reverse_complement(seq1[:a]),
                )
            r1.write(f"@{rid}\n{seq1}\n+\n{quality}\n")
            r2.write(f"@{rid}\n{seq2}\n+\n{quality}\n")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("outdir", type=Path)
    parser.add_argument("--community", choices=sorted(COMMUNITIES), required=True)
    parser.add_argument("--reads", action="store_true", help="write the pairs as reads too: R1.fq.gz and R2.fq.gz")
    parser.add_argument(
        "--junctions", type=float, default=0.0, help="with --reads, the share of the pairs whose reads cross a ligation junction"
    )
    args = parser.parse_args(argv)

    metagenome = synthetic.make_metagenome(**COMMUNITIES[args.community])
    files = metagenome.write_all(args.outdir)
    write_molecules(metagenome, args.outdir / "molecules.tsv")
    mges = [contig.name for contig in metagenome.contigs if contig.molecule in {m.name for m in metagenome.mges}]
    (args.outdir / "mges.txt").write_text("".join(f"{name}\n" for name in mges))
    if args.reads:
        write_reads(metagenome, args.outdir / "R1.fq.gz", args.outdir / "R2.fq.gz", junctions=args.junctions)

    lengths = np.array([contig.length for contig in metagenome.contigs])
    print(
        f"{args.community}: {len(metagenome.genomes)} genomes, {len(metagenome.mges)} MGEs, {len(lengths)} contigs, "
        f"{lengths.sum():,} bp, {len(metagenome.pairs):,} pairs; in {args.outdir}: "
        + ", ".join(sorted([*(path.name for path in files.values()), "molecules.tsv", "mges.txt"]))
        + (", R1.fq.gz, R2.fq.gz" if args.reads else "")
    )


if __name__ == "__main__":
    main()
