"""The run of an end-to-end job of CI (ci.yml, the jobs End to end) against the
truth of its community (tests/e2e/simulate.py): its outputs, its steps, its
MAGs and MGE clusters, and its scaffolds.

From the repository's root: python -m tests.e2e.check OUTDIR SIMULATION
--prefix NAME --from map|pairs [--mges], where OUTDIR is the run's output
directory and SIMULATION the directory that simulate.py wrote. Prints, for
each MAG, the genomes that its contigs come from and its scaffolds, and each
join of two contigs that the truth does not have, then each check that
fails; exits with status 1 if one does.

The thresholds are loose enough to survive upstream changes that shift the
results a little (bwa, igraph's Louvain, NumPy's random numbers), since the
seeds of the community and of the run are fixed:

- each MAG holds --min-purity (95 %) or more of its bp from one genome, its
  MGEs counted with it when the run had no --mges;
- each genome has --min-completeness (90 %) or more of its bp in one MAG;
- with --mges, each MGE is one MGE cluster of its contigs alone, hosted by the
  MAG of its host genome;
- the map holds the marker genes of its contigs (its /markers group), which
  the validation stores;
- every MAG with a contig that refine joins (metator.scaffold's
  MIN_CONTIG_LENGTH, 15 kb, or more) is scaffolded, as both the map's
  scaffolds and scaffolds/scaffolds.txt say;
- --min-joins (90 %) or more of the joins of two contigs in a scaffold are
  those of the truth. refine cannot orient a contig of about one of its bins
  (5 kb), so a contig under --short (10 kb) in its place but turned counts as
  right."""

import argparse
import itertools
import os
import re
import sys
from pathlib import Path

import metacooler
import pandas as pd

from metator.scaffold import MIN_CONTIG_LENGTH

STEPS = ["network", "partition", "validation", "dendrogram", "scaffolds", "export"]


def expected_steps(start, mges):
    """The steps of metator pipeline, in order: from pairs or BAM files it
    builds the map first, and --mges adds mge and host after validation."""
    steps = list(STEPS)
    if mges:
        steps[3:3] = ["mge", "host"]
    return ["map", *steps] if start == "pairs" else steps


class Checks:
    """Collects the checks that fail, printed as GitHub's annotations in a job."""

    def __init__(self):
        self.failed = []

    def require(self, ok, message):
        if not ok:
            self.failed.append(message)
        return ok

    def report(self):
        annotate = os.environ.get("GITHUB_ACTIONS") == "true"
        for message in self.failed:
            print(f"::error::{message}" if annotate else f"FAILED: {message}")
        if not self.failed:
            print("Every check passed.")
        return 1 if self.failed else 0


def check_outputs(checks, outdir, prefix):
    """The files and directories of a run with the step scaffolds."""
    for name in [
        f"{prefix}.metacool",
        f"{prefix}.report.html",
        f"{prefix}.report.txt",
        f"{prefix}.report_mqc.yaml",
        "scaffolds/scaffolds.txt",
        f"scaffolds/{prefix}.scaffolds.metacool",
    ]:
        checks.require((outdir / name).is_file(), f"{outdir / name} is missing")
    for name in ["fasta/mags", "cool", "tables"]:
        path = outdir / name
        checks.require(path.is_dir() and any(path.iterdir()), f"{path} is missing or empty")


def check_steps(checks, outdir, prefix, steps):
    """The log of the run lists each step, as [i/n] step:, in order."""
    logs = sorted(outdir.glob(f"{prefix}.metator_*.log"))
    if not checks.require(len(logs) == 1, f"{outdir} has {len(logs)} log(s) of the run, not 1"):
        return
    found = re.findall(r"\[(\d+)/(\d+)\] (\w+):", logs[0].read_text())
    listed = [name for _, _, name in found]
    numbered = all(int(i) == rank and int(n) == len(steps) for rank, (i, n, _) in enumerate(found, start=1))
    print(f"Steps: {', '.join(listed)}")
    checks.require(listed == steps and numbered, f"the log lists the steps {listed}, not {steps}")


def joins(parts, molecules, short):
    """Each pair of contigs next to each other in a scaffold (parts, in the
    scaffold's order), and whether the truth has them so: the second follows
    the first on their molecule, in the direction the scaffold reads them.
    The direction of a contig under short bp is not held against it."""
    # Each contig's direction along its molecule, as the scaffold reads it.
    way = parts["orientation"] * parts["Reverse"].map({True: -1, False: 1})
    rows = list(zip(parts.index, parts["Genome"], parts["Start"], parts["End"], way, parts["Length"] < short, strict=True))
    pairs = list(itertools.pairwise(rows))
    first = rows[0][1]
    whole = len(rows) == molecules.loc[first, "n_contigs"] and (parts["Genome"] == first).all()
    if len(rows) > 1 and whole and molecules.loc[first, "Circular"]:
        pairs.append((rows[-1], rows[0]))  # a whole circular molecule closes
    for (a, ga, sa, ea, wa, a_short), (b, gb, sb, eb, wb, b_short) in pairs:
        if ga != gb:
            yield a, b, False
            continue
        n = molecules.loc[ga, "Length"]
        # The direction the scaffold reads the pair in: that of the contigs
        # that refine can orient, either if neither can.
        known = {w for w, too_short in ((wa, a_short), (wb, b_short)) if not too_short}
        if len(known) > 1:
            yield a, b, False  # two contigs turned against each other
            continue
        yield a, b, any(sb == ea % n if w > 0 else eb % n == sa for w in known or {1, -1})


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("outdir", type=Path, help="the run's output directory")
    parser.add_argument("simulation", type=Path, help="the directory that tests/e2e/simulate.py wrote")
    parser.add_argument("--prefix", required=True, help="the run's --prefix")
    parser.add_argument("--from", dest="start", choices=["map", "pairs"], required=True, help="what the run started from")
    parser.add_argument("--mges", action="store_true", help="the run had --mges")
    parser.add_argument("--min-purity", type=float, default=0.95)
    parser.add_argument("--min-completeness", type=float, default=0.90)
    parser.add_argument("--min-joins", type=float, default=0.90)
    parser.add_argument("--short", type=int, default=10_000)
    args = parser.parse_args(argv)
    checks = Checks()

    check_outputs(checks, args.outdir, args.prefix)
    check_steps(checks, args.outdir, args.prefix, expected_steps(args.start, args.mges))
    if checks.failed:
        return checks.report()

    truth = pd.read_csv(args.simulation / "truth.tsv", sep="\t", index_col="Name")
    molecules = pd.read_csv(args.simulation / "molecules.tsv", sep="\t", index_col="Name", keep_default_na=False)
    molecules["n_contigs"] = truth["Genome"].value_counts().reindex(molecules.index, fill_value=0)

    mc = metacooler.MetaCooler(str(args.outdir / f"{args.prefix}.metacool"))
    genomes = mc.genomes.set_index("name")
    contigs = mc.contigs.set_index("name")
    contigs["cluster"] = contigs["genome_id"].map(mc.genomes["name"])
    contigs = contigs.join(truth)  # Genome, Kind, Host, Start, End, Reverse... of each contig
    # The MGE clusters: the genomes named after a cluster of the round mge,
    # which mge --reassign makes of them; a run without --mges has no round mge.
    rounds = [str(entry.get("name")) for entry in mc.cluster_rounds]
    mge_clusters = set(mc.cluster_members("mge")["cluster"].astype(str)) if "mge" in rounds else set()
    is_mge = pd.Series([name in mge_clusters for name in genomes.index], index=genomes.index, dtype=bool)
    mags = [name for name in genomes.index if name != "__unbinned__" and not is_mge[name]]
    print(f"{len(mags)} MAG(s), {int(is_mge.sum())} MGE cluster(s)")
    # The marker genes of the contigs, which the validation stores in the map
    # (none found on the random sequences of the community, but the group).
    checks.require(mc.markers is not None, "the map holds no marker genes of its contigs: it has no /markers group")

    # The MAGs: the genome each comes from, and where each genome went.
    origin = contigs["Genome" if args.mges else "Host"]
    for mag in mags:
        members = contigs[contigs["cluster"] == mag]
        bp = members.groupby(origin[members.index])["Length"].sum().sort_values(ascending=False)
        purity = bp.iloc[0] / bp.sum()
        print(f"{mag}: {len(members)} contigs, {bp.sum():,} bp, " + ", ".join(f"{g} {n:,} bp" for g, n in bp.items()))
        checks.require(
            purity >= args.min_purity, f"{mag} has {purity:.1%} of its bp from {bp.index[0]}, under {args.min_purity:.0%}"
        )
    for genome, row in molecules[molecules["Kind"] == "genome"].iterrows():
        members = contigs[(contigs["Genome"] == genome) & contigs["cluster"].isin(mags)]
        best = members.groupby("cluster")["Length"].sum().max() if len(members) else 0
        checks.require(
            best / row["Length"] >= args.min_completeness,
            f"{genome} has {best / row['Length']:.1%} of its bp in one MAG, under {args.min_completeness:.0%}",
        )

    # The MGEs: each one cluster of its own contigs, hosted by its host's MAG.
    if args.mges:
        # The MAGs that host each MGE cluster: the links that are hosts in the
        # link set mge_hosts, which metator host stores in the map, from the
        # MGE clusters to the genomes.
        stored = "mge_hosts" in mc.link_sets
        checks.require(stored, "the map holds no hosts: it has no link set mge_hosts")
        links = mc.links("mge_hosts") if stored else pd.DataFrame({"source": [], "target": [], "host": []})
        hosted = links[links["host"].astype(bool)].groupby("source")["target"].agg(list).to_dict()
        for mge, row in molecules[molecules["Kind"] == "mge"].iterrows():
            clusters = set(contigs.loc[contigs["Genome"] == mge, "cluster"])
            cluster = next(iter(clusters), None)
            if not checks.require(
                len(clusters) == 1 and is_mge.get(cluster, False),
                f"the contigs of {mge} are in {sorted(clusters)}, not one MGE cluster",
            ):
                continue
            others = sorted(set(contigs.loc[contigs["cluster"] == cluster, "Genome"]) - {mge})
            checks.require(not others, f"the MGE cluster {cluster} of {mge} holds contigs of {others} too")
            host = contigs[contigs["Genome"] == row["Host"]].groupby("cluster")["Length"].sum().idxmax()
            hosts = [mag for mag in mags if mag in hosted.get(cluster, [])]
            print(f"{mge}: {cluster}, hosted by {', '.join(hosts) or 'no MAG'}")
            checks.require(hosts == [host], f"{cluster} ({mge}) is hosted by {hosts}, not by {host}, the MAG of {row['Host']}")

    # The scaffolds: the status of each MAG, and the joins of its contigs, where
    # metacooler reads each in the scaffolds of its MAG.
    table = pd.read_csv(args.outdir / "scaffolds" / "scaffolds.txt", sep="\t", index_col="MAG")
    scaffolds = mc.scaffolds
    checks.require(scaffolds is not None, "the map holds no scaffolds")
    status_of = {} if scaffolds is None else dict(zip(scaffolds.genomes["genome"], scaffolds.genomes["status"], strict=True))
    places = pd.DataFrame(columns=["contig", "scaffold", "rank", "orientation"]) if scaffolds is None else scaffolds.contigs
    contigs = contigs.join(places.set_index("contig")[["scaffold", "rank", "orientation"]])
    right = total = 0
    for mag in mags:
        members = contigs[contigs["cluster"] == mag]
        if (members["length"] >= MIN_CONTIG_LENGTH).any():
            status = (status_of.get(mag), table["status"].get(mag))
            checks.require(status == ("scaffolded", "scaffolded"), f"{mag} is not scaffolded: {status}")
        good = bad = 0
        for scaffold, parts in members.dropna(subset=["scaffold"]).groupby("scaffold"):
            parts = parts.sort_values("rank")
            for a, b, ok in joins(parts, molecules, args.short):
                good, bad = good + ok, bad + (not ok)
                if not ok:
                    show = parts.loc[[a, b], ["Genome", "Start", "End", "Reverse", "orientation"]]
                    print(f"   wrong join in {scaffold}: {a} then {b}\n" + show.to_string().replace("\n", "\n      "))
            print(f"   {scaffold}: {len(parts)} contigs, {parts['Length'].sum():,} bp")
        print(f"   joins right: {good}/{good + bad}")
        right, total = right + good, total + good + bad
    print(f"Joins right: {right}/{total}")
    checks.require(
        total > 0 and right / total >= args.min_joins, f"{right} of {total} joins are right, under {args.min_joins:.0%}"
    )
    return checks.report()


if __name__ == "__main__":
    sys.exit(main())
