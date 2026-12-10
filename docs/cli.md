# CLI reference

The `metator` command has one subcommand per task. This page documents every
command and option; `-h/--help` prints the same in a terminal.

```console
metator --help
metator <command> --help
metator --version
```

As in `metator --help`, the commands are grouped in
[Pipeline](#pipeline-commands) (`pipeline`), [Steps](#steps) (`network`,
`partition`, `validation`, `markers`, `mge`, `host`, `scaffolds`) and
[Outputs](#outputs) (`dump`, `export`, `report`).

New to metaTOR? Start with the [Quickstart](quickstart.md) or
[The end-to-end pipeline](end-to-end.md); for the clusters, see
[Concepts](concepts.md). [Other tools](other-tools.md) replaces the commands
that 2.0 removed (`qc`, `contactmap`, `metacool`, `pairs`) and the heatmap, GC
and coverage plots; 1.x's `scaffold` gave way to [`scaffolds`](#scaffolds), with
instaGRAAL, which `scaffold` still runs.

## Conventions

| Convention | Meaning |
|---|---|
| `<name>` | The name of the run's map without `.metacool`: `sample` for `sample.metacool`, `NAME` for `file.mmetacool::entries/NAME`. A map that `network` or `pipeline` makes from pairs or BAM files is `<prefix>.metacool` (`pipeline --prefix`) or `<assembly>.metacool`. `--prefix` of `partition` and `validation` only names the clusters. |
| The map of a run | A run writes its map to its output directory (`-o`) as `<name>.metacool` and leaves `MAP` as it was. `--inplace` updates `MAP` itself, and so does a run whose output directory already holds `MAP`: the steps can run one by one in one directory (`network MAP -o DIR`, then `partition DIR/MAP -o DIR`…). |
| Writing a map | Through metacooler: the run locks the map (`<map>.lock`) and writes a staged copy beside it, renamed into place once validated, so a run that stops leaves the map as it was. A map held by another process, or that cannot be written, is refused before any work. A killed run leaves its lock and copy: the next run on the same host removes them; on another host, delete the files the error names. |
| Several libraries | Give the pairs or BAM files of every library to `network` or `pipeline`, which sum them in one map (see [The inputs of a run](#inputs)), or merge the maps with `metacooler merge` (see [Other tools](other-tools.md)). |
| Several enzymes | Comma-separated: `DpnII,HinfI`. A map that hicstuff made, or that a run made from pairs or BAM files with `--enzyme`, records the enzymes of its library, which a run from it takes without `--enzyme` (see [The enzymes of the library](formats.md#the-enzymes-of-the-library)). |
| `-F, --force` | Replace what an earlier run of the command wrote in the output directory (map, folders, cluster plots, tables, report); without it, the command refuses. A `pipeline` or `export` run that writes no hosts (`pipeline` without `--mges` or with `--no-host`, `export` of a map without hosts) removes those of an earlier run, `tables/mge_hosts.txt` and `plots/mge_hosts.pdf`, which it refuses without `-F`: its report links only the hosts that its map holds. Outputs of earlier versions (1.x, development builds of 2.0: `final_clusters/`, `plot/`, `mges_binned.fa`…) are always refused and never removed. A run that updates its map in place first warns of the clusters it replaces. |
| `-T, --tmpdir`, `-N, --no-clean-up` | Each run works in its own directory inside `-T`, removed at the end unless `-N` is given or the run fails; the log names it. |
| Log files | `<name>.metator_<date>.log`, the date as `%Y%m%d%H%M%S` (`sample.metator_20261123225838.log`), in the output directory (`mge`: in the current directory; `scaffolds` writes none, and logs to the terminal). It opens with the version, command line and options, and ends with the files written and the run time. `pipeline` numbers its steps: `[1/5] network` … `[3/5] validation`, `[4/5] dendrogram`, `[5/5] export`, plus `map` first from pairs or BAM files, `mge` and `host` before `dendrogram` with `--mges`, and `scaffolds` before `export` whenever the run can scaffold (see [`pipeline`](#pipeline)); no `host` with `--no-host`, no `dendrogram` with `--no-dendrograms`, no `scaffolds` with `--no-scaffold`. |
| Random numbers | Louvain and Leiden (`partition`, `pipeline`, the recursive partition of `validation`) and `mge --random` draw new random numbers at each run, so two runs give close but not identical clusters. `--seed S` makes a run reproducible for the same map, options, igraph and metaTOR; `pipeline --seed S` gives the clusters of `partition --seed S` then `validation --seed S`. The map records the seed. |

### Files of a run { #files }

Besides its map and its log, a run writes:

| Path | Written by | Contents |
|---|---|---|
| `fasta/mags_with-mges/` | `validation`, `pipeline` | One FASTA file per final cluster, MGE contigs included. |
| `fasta/mags/` | `pipeline` | Each MAG (the genomes of the map but the MGE genomes) as its contigs, `<MAG>.fa`, and stitched, `<MAG>.stitched.fa` (one record, contigs joined by 200 `N`). |
| `fasta/mges/` | `mge`, `pipeline --mges` | Each MGE cluster, the same two ways (`fasta/mges_random/` for `mge --random`). |
| `cool/` | `pipeline` | One balanced cool file per MAG, with the MGE clusters it hosts. |
| `tables/` | `pipeline`; `host` | The tables of [`dump`](#dump), and `mge_hosts.txt` (`host`, `pipeline --mges` but with `--no-host`). |
| `plots/` | `validation`, `host`, `pipeline` | PDF plots of the clusters and of the hosts. |
| `<name>.report.txt`, `<name>.report.html`, `<name>.report_mqc.yaml` | `pipeline` | The report of the run. |
| `scaffolds/` | `scaffolds`, `pipeline` | The scaffolds of each MAG, their table, `scaffolds.txt`, and the map of the scaffolds, `<name>.scaffolds.metacool` (see [`scaffolds`](#scaffolds)). |

[`export`](#export) writes them all again from the map of a run, but
`scaffolds/`, which [`scaffolds`](#scaffolds) writes; [`report`](#report) writes
the report alone.

## The inputs of a run { #inputs }

`network` and `pipeline` take `INPUT...`: a contact map of the contigs, or the
pairs or BAM files to make it from.

| Input | What the run does |
|---|---|
| A `.metacool` map, or an entry `file.mmetacool::entries/NAME` | Reads the network from it and writes the map of the run to the output directory (see [Conventions](#conventions)). |
| Pairs files, one per library: plain, or compressed with gzip, bzip2, zstd or LZ4 | Makes the map first, the libraries summed, as `metacooler create pairs` does: one bin per contig, with the read contact statistics that `mge` needs. |
| BAM or SAM files: both mates in each (as `bwa mem -5SP` writes them), one per library; or one mate each (as bowtie2 aligns them), an R1 and an R2 file per library | Takes their pairs, then makes the map as from pairs files. A pair counts when both primary alignments reach `--min-quality` (30) on contigs of the assembly and neither is flagged as a duplicate (0x400) or as failing QC (0x200). Each read is placed at its 5' end, as pairtools and hicstuff's 5spm mode do. |

- **Arguments**: each is a path, a comma-separated list or a glob pattern
  (its files sorted by name). `a.pairs b.pairs`, `a.pairs,b.pairs` and
  `'*.pairs'` are the same two libraries.
- **File type** comes from the first bytes, not the name: HDF5 is a map,
  BAM/SAM is alignments, anything else is pairs. FASTQ, FASTA and CRAM files
  are refused, as are mixed inputs (a map with other files, pairs with BAM,
  both-mate with one-mate BAM files) and a file given twice.
- **One-mate BAM files**: give the R1 files, then the R2 files
  (`'*_R1.bam' '*_R2.bam'`, or `*_R1.bam *_R2.bam` expanded by the shell). The
  i-th R1 and R2 files are one library, matched by read name. Files that are
  neither in the aligner's order nor sorted by name are sorted by name first,
  in the temporary directory.
- **Both-mate BAM files** sorted by coordinate are grouped by read name first
  (`samtools collate`).
- **Sequences** (`@SQ` lines of BAM files, `#chromsize` lines of pairs files)
  must match the contigs of the assembly: a sequence of another length is
  refused, and one that is no contig (a spike-in) is dropped with a warning,
  with its pairs. Inputs that give no contact on the assembly are refused.
- **The map the run makes** is `<prefix>.metacool` (`pipeline --prefix`) or
  `<assembly>.metacool` (`assembly.fa.gz` gives `assembly.metacool`) in the
  output directory; the run then updates it in place. An existing map there is
  replaced only with `-F`; `--inplace` is refused. If the run stops later, a
  new run can start from that map without reading the pairs again. Its
  metadata records the enzymes of `--enzyme`, as hicstuff's maps do: a run
  from it, or `metator scaffolds --pairs`, takes them without `--enzyme` (see
  [The enzymes of the library](formats.md#the-enzymes-of-the-library)).
- **The pairs of BAM files** go to the temporary directory, one file per
  library (about 25 bytes per pair, plus the contig names; `-N` keeps them).
  `--threads` reads the BAM files and bins the pairs in parallel.

### The sequences of the contigs { #sequences }

A map can store the sequences of its contigs, as metacooler stores them (its
`/sequences` group, see [metacooler's format](https://github.com/js2264/metacooler/blob/devel/docs/format.md#sequences)):
the bases of each contig, as the assembly has them, a quarter of a byte per
base (44 MB for an assembly of 174 Mbp), and the md5 of each.
`hicstuff pipeline -M metacool` and `metacooler create pairs --fasta` store
them, and so does a run of `network` or `pipeline`:

- **From pairs or BAM files**, the map that the run makes stores them, from
  the assembly (`-a`, required).
- **From a map that stores them**, every command of metaTOR reads them
  without the assembly: `-a` may be left out, as in
  `metator pipeline sample.metacool`. Given, the assembly is checked against
  their md5s before any work, and an assembly of other bases is refused; the
  run then reads the assembly, whose records it writes as they are.
- **From a map that stores none**, `-a` is required (the run refuses to start
  without it, and says how to store them: `metacooler sequences add MAP
  --fasta ASSEMBLY`), and the map that `network` or `pipeline` writes stores
  them; `--no-sequences` stores the md5 of each contig alone, which names the
  assembly without holding it. A map that stores their md5s alone needs the
  assembly too, which is checked against them.

The map of the clusters then holds them for the later steps, `export`,
`scaffolds` and `metacooler sequences export`, and the map of the scaffolds
holds the sequences of its scaffolds (see [`scaffolds`](#scaffolds)).

## Pipeline { #pipeline-commands }

### `pipeline` { #pipeline }

Run `network`, `partition` and `validation` in one command; with `--mges`,
then `mge` and `host` (`mge` only with `--no-host`); then `dendrogram` and
`scaffolds`; last, `export`. **Guide:**
[Running the pipeline](guides/pipeline.md).

```console
metator pipeline [OPTIONS] INPUT...
```

- **Input**: a `.metacool` map of the contigs, made by
  `hicstuff pipeline -M metacool` or `metacooler create pairs` (see
  [Other tools](other-tools.md#from-the-reads-to-the-map)), or pairs or BAM
  files, from which the run makes that map first (see
  [The inputs of a run](#inputs)).
- **Validation**: writes the map of the clusters, `fasta/mags_with-mges/` and
  `plots/`. It is the step that needs the most memory: miComplete runs
  Prodigal and HMMER (pyrodigal, pyhmmer) on every cluster. As
  [`validation`](#validation) does, it finds miComplete's marker genes on
  each contig, in its final cluster, as [`markers`](#markers) finds them, and
  stores them in the map of the clusters, which computes the quality of its
  genomes and clusters from them; with `--mges`, before the step `mge`
  regroups the contigs, as its log and the report say.
- **With `--mges`**: the step `mge` (as [`mge --reassign`](#mge)) clusters the
  MGE contigs, makes each MGE cluster a genome of the map and writes
  `fasta/mges/`; the step `host` (as [`host`](#host)) finds their host MAGs
  and writes `tables/mge_hosts.txt` and `plots/mge_hosts.pdf`. What they would
  refuse (an unreadable list, a list with no contig in the map, a map without
  the read contact statistics that `mge` needs) is refused before any work. If
  the run stops in one of them, the log says what to run to finish the map.
  `--no-host` leaves out the step `host`: the map of the clusters holds the
  MGE clusters without hosts, the run writes neither `tables/mge_hosts.txt`
  nor `plots/mge_hosts.pdf`, and the cool file of a MAG holds none of the MGE
  clusters; `host` finds the hosts later.
- **Dendrogram**: as `metacooler dendrogram`, clusters the genomes of the map
  of the clusters hierarchically, from the contacts between them, and the
  contigs of each genome, from the contacts within it, and stores the trees in
  the map (see [Dendrograms](formats.md#dendrograms)); `--no-dendrograms`
  leaves the step out, and `metacooler dendrogram MAP` stores them later.
- **Scaffolds**: the step `scaffolds` (as [`scaffolds`](#scaffolds))
  orders and orients the contigs of each MAG into scaffolds with instaGRAAL,
  stores them in the map of the clusters (each contig's scaffold, rank and
  orientation) and writes `scaffolds/`, with the map of the scaffolds,
  `<name>.scaffolds.metacool`, from the pairs of the run (its pairs files, or
  those it takes from its BAM files), counted in the restriction fragments of
  the contigs with `-e, --enzyme`, as instaGRAAL counts them, or else in bins
  of 5 kb; or from its map, whose bins must then be within the contigs. A run
  that cannot scaffold, from a map of one bin per contig, or without
  instaGRAAL's refine (a warning: metaTOR depends on it), has no step
  `scaffolds`, and its log says why; `--scaffold` refuses such a run before any
  work instead. `--no-scaffold` leaves the step out, and `scaffolds` stores the
  scaffolds later. An enzyme that Biopython does not know is refused before
  any work, but with `--no-scaffold`.
- **Export**: as [`export`](#export), writes all the outputs from the map,
  replacing those of the steps, and the report last (see
  [Files of a run](#files)). The cool files are balanced with the defaults of
  `cooler balance`; one too small to balance is a warning, and one warning
  names those whose balancing did not converge. The outputs of an earlier
  version that it would refuse (`mges_binned.fa`, `mge_hosts.txt`…) are
  refused before any work, with or without `--mges`. Without `--mges`, or
  with `--no-host`, the run writes neither `tables/mge_hosts.txt` nor
  `plots/mge_hosts.pdf`: those of an earlier run are refused before any work
  without `-F`, and removed with it.

| Option | Default | Description |
|---|---|---|
| `INPUT...` | *required* | A map, an entry of a collection, or pairs or BAM files (see [The inputs of a run](#inputs) and [Starting from a contact map](guides/metacool.md#starting-from-a-contact-map)). |
| `-a, --assembly` | the map's sequences | The assembly FASTA file, plain or gzip-compressed. Required from pairs or BAM files, and from a map that stores no bases of its contigs; from a map that stores them, the run reads them without it (see [The sequences of the contigs](#sequences)). Given, it must hold the bases whose md5s the map records; the map that the run writes stores them when the map holds none. |
| `--no-sequences` | off | Store the md5 of each contig alone, not its bases, in the map that the run makes from pairs or BAM files, or writes from a map that stores no sequences, and the md5 of each sequence alone in the map of the scaffolds. A map that stores their bases keeps them. |
| `-d, --depth` | none | Contig coverage from MetaBAT2's `jgi_summarize_bam_contig_depths`; replaces the map's `depth` column. |
| `-e, --enzyme` | none | The restriction enzymes; replaces the map's `n_restriction_sites` column. Without it, a run from a map takes the enzymes that the metadata of the map gives (hicstuff stores them, and so does a run from pairs or BAM files, those of `--enzyme`: see [The enzymes of the library](formats.md#the-enzymes-of-the-library)), as if given with it, else reads that column. The step `scaffolds` counts the pairs of the run in their restriction fragments (see [`scaffolds`](#scaffolds)). |
| `-m, --normalization` | `empirical_hit` | `None`, `abundance`, `length`, `RS`, `empirical_hit` or `theoritical_hit` (see [Normalising the network](guides/network.md#normalising-the-network)); `RS` and `theoritical_hit` need restriction sites, `abundance` and `theoritical_hit` coverage. |
| `-q, --min-quality` | `30` | BAM files only: the mapping quality both mates must reach. |
| `-A, --algorithm` | `louvain` | `louvain` or `leiden`. |
| `-i, --iterations` | `100` | Iterations of the partition. |
| `-O, --overlap` | `80` | Percentage of iterations in which two core clusters must fall together to merge into one overlapping cluster. |
| `-r, --res-param` | `1.0` | Resolution of the Leiden algorithm. |
| `-s, --size` | `500000` | Size (bp) from which an overlapping cluster is checked, and that a recursive cluster must exceed. |
| `-j, --rec-iter` | `10` | Iterations of the recursive partition. |
| `-P, --rec-overlap` | `90` | Overlap threshold (%) of the recursive partition. |
| `--seed` | none | Seed of the partition and the recursive partition (see [Conventions](#conventions)). |
| `--no-markers` | off | Taken for earlier command lines, and changes nothing, with a warning: the run has no step `markers`, as its validation finds the marker genes of the contigs in the final clusters. |
| `--mges` | none | The MGE contigs, one name per line: adds the steps `mge` and `host` (`mge` only with `--no-host`). |
| `--mge-threshold-bin` | `0.8` | `--threshold-bin` of the step `mge`. |
| `--mge-min-share` | `10` | `--min-share` of the step `host`. |
| `--mge-min-contigs` | `5` | `--min-contigs` of the step `host`. |
| `--no-host` | off | Leave out the step `host` of a run with `--mges`: the map of the clusters gets no hosts of its MGE clusters, and the run writes neither `tables/mge_hosts.txt` nor `plots/mge_hosts.pdf` (those of an earlier run are refused without `-F`, and removed with it). `--mge-min-share` and `--mge-min-contigs`, the thresholds of the step, are refused with it. Without `--mges`, the run has no step `host` anyway. |
| `--no-dendrograms` | off | Leave out the step `dendrogram`: the map of the clusters gets no dendrograms of its genomes and contigs. |
| `--no-scaffold` | off | Leave out the step `scaffolds`: the map of the clusters gets no scaffolds of its MAGs, and the run writes no `scaffolds/`. |
| `--scaffold` | off | Require the step `scaffolds`: a run that cannot scaffold (from a map of one bin per contig, or without instaGRAAL's refine) is refused before any work, rather than left without it. |
| `-o, --outdir` | the current directory | The output directory. |
| `-p, --prefix` | none | Name the clusters `<prefix>_metator_…`, and a map made from pairs or BAM files `<prefix>.metacool`; letters, digits, `_` and `-` only. |
| `-F, --force` | off | Replace the map, outputs and report of an earlier run. With `--mges`, but `--no-host`, `tables/mge_hosts.txt` and `plots/mge_hosts.pdf` are replaced without it; without `--mges`, or with `--no-host`, the run writes neither, and those of an earlier run are refused without it and removed with it. |
| `-T, --tmpdir` | `./tmp` | Temporary directory: the clusters that miComplete checks (up to the size of the assembly), its results, the validation tables, a decompressed assembly and the pairs of BAM files; with the step `scaffolds`, what refine reads and what the map of the scaffolds is made from (see [`scaffolds`](#scaffolds)). |
| `-t, --threads` | `1` | Threads for the partition, miComplete, the marker genes and reading BAM files. |
| `-N, --no-clean-up` | off | Keep the temporary directory: miComplete's results and the validation tables (`cluster_summary.txt` holds miComplete's values, `cluster_summary_full.txt` at full precision). |
| `--inplace` | off | Update `MAP` in place; refused for a collection entry and for pairs or BAM files. |

```bash
# The map of the contigs, from the reads, with hicstuff
hicstuff pipeline -g assembly.fa -e DpnII -m cutsite -a bwa -M metacool -o hicstuff -P sample R1.fq.gz R2.fq.gz

# The clusters in binning/sample.metacool; hicstuff/sample.metacool is left as it was
metator pipeline hicstuff/sample.metacool -a assembly.fa -e DpnII -d depth.txt -t 16 -o binning

# The same without the assembly: the map of hicstuff stores the sequences of
# its contigs, and its metadata the enzymes of the library
metator pipeline hicstuff/sample.metacool -d depth.txt -t 16 -o binning

# The same, updating hicstuff/sample.metacool in place
metator pipeline hicstuff/sample.metacool -a assembly.fa -e DpnII -o binning --inplace

# From the pairs files of two libraries: makes binning/sample.metacool, and
# scaffolds the MAGs from those pairs
metator pipeline 'hicstuff_*/*.valid_idx.pairs.gz' -a assembly.fa -e DpnII -d depth.txt -p sample -o binning

# From BAM files: both mates in each; or one mate each, the R1 files then the R2 files
metator pipeline L1.bam,L2.bam -a assembly.fa -e DpnII -o binning
metator pipeline 'L*_R1.bam' 'L*_R2.bam' -a assembly.fa -e DpnII -o binning

# The clusters, then the MGE clusters and their hosts
metator pipeline hicstuff/sample.metacool -a assembly.fa -e DpnII -t 16 -o binning --mges mges.txt

# The clusters and the MGE clusters, without their hosts
metator pipeline hicstuff/sample.metacool -a assembly.fa -e DpnII -t 16 -o binning --mges mges.txt --no-host

# The clusters, without the scaffolds of the MAGs
metator pipeline 'hicstuff_*/*.valid_idx.pairs.gz' -a assembly.fa -e DpnII -p sample -o binning --no-scaffold
```

## Steps

### `network` { #network }

Build the network of the contigs and store it in the map: the first step.
**Guide:** [Building the network](guides/network.md).

```console
metator network [OPTIONS] INPUT...
```

The run stores in the map:

- the contig data, in the contigs table: `gc`, and `depth` and
  `n_restriction_sites` when known (the hits of the contigs are not stored:
  each step counts them on the contacts of the map);
- the network, as the bin weights `metator_<normalization>` (none for
  `None`), replacing an earlier network;
- its command line, under `metator` → `network` in the metadata.

The clusters of the map are kept. If the new network differs from the one
they were made on, the run warns: `validation` refuses the map until
`partition` runs again, and [`dump`](#dump) refuses it too. The run writes no
table: `dump` writes `network.txt` from the map of the clusters, and
metacooler from any map that holds a network (see
[The network](formats.md#the-network)).

| Option | Default | Description |
|---|---|---|
| `INPUT...` | *required* | As in `pipeline`: a map, or pairs or BAM files (see [The inputs of a run](#inputs)). |
| `-a, --assembly` | the map's sequences | The assembly FASTA file, plain or gzip-compressed. Required from pairs or BAM files, and from a map that stores no bases of its contigs; from a map that stores them, the run reads them without it (see [The sequences of the contigs](#sequences)). Given, it must hold the bases whose md5s the map records; the map that the run writes stores them when the map holds none. |
| `--no-sequences` | off | Store the md5 of each contig alone, not its bases, in the map that the run makes from pairs or BAM files, or writes from a map that stores no sequences. A map that stores their bases keeps them. |
| `-d, --depth` | none | As in `pipeline`. |
| `-e, --enzyme` | none | As in `pipeline`. |
| `-n, --normalization` | `empirical_hit` | As `--normalization` (`-m`) in `pipeline`. |
| `-q, --min-quality` | `30` | As in `pipeline`: BAM files only. |
| `-o, --outdir` | the current directory | Output directory of the map and the log. |
| `-F, --force` | off | Replace the map of an earlier run. |
| `-T, --tmpdir` | `./tmp` | Temporary directory: the contig data (`contig_data_network.txt`) and the pairs of BAM files. |
| `-t, --threads` | `1` | Threads to read BAM files and bin their pairs. |
| `-N, --no-clean-up` | off | Keep the temporary directory. |
| `--inplace` | off | Store the network in `MAP` itself; refused for a collection entry and for pairs or BAM files. |

```bash
# binning/sample.metacool, with the network of the contigs
metator network sample.metacool -a assembly.fa -e DpnII -o binning

# The same from a map that stores the sequences of its contigs (hicstuff
# pipeline -M metacool stores them): no assembly
metator network sample.metacool -e DpnII -o binning

# binning/assembly.metacool, made from the pairs files, with its network
metator network L1.pairs.gz L2.pairs.gz -a assembly.fa -e DpnII -o binning
```

### `partition` { #partition }

Partition the network many times into core and overlapping clusters: the
second step. **Guide:** [Partition and validation](guides/binning.md).

```console
metator partition [OPTIONS] MAP
```

The run reads the network that `network` stored (a map without one is
refused) and stores in the map:

- every core cluster (`core_00001`…) and overlapping cluster
  (`<prefix>_metator_00001_00000`…), whatever its size, as the clustering
  rounds `core` and `overlapping`, replacing earlier ones;
- its parameters under `metator` → `partition` in the metadata, with the
  digest of the network it partitioned (`network_digest`).

It writes no table or FASTA file, and leaves the genomes and contigs tables as
they were. `validation` checks the overlapping clusters that reach its
`--size`. See [Step by step](guides/metacool.md#step-by-step).

| Option | Default | Description |
|---|---|---|
| `MAP` | *required* | A map with the network of `network`, or an entry of a collection. |
| `-A, --algorithm` | `louvain` | `louvain` or `leiden`. |
| `-i, --iterations` | `100` | Iterations of the partition. |
| `-O, --overlap` | `80` | Overlap threshold (%). |
| `-r, --res-param` | `1.0` | Resolution of the Leiden algorithm. |
| `--seed` | none | Random seed: the same map and seed give the same partition. |
| `-o, --outdir` | `./` | Output directory of the map and the log. |
| `-p, --prefix` | none | Name the overlapping clusters `<prefix>_metator_…`. |
| `-F, --force` | off | Replace the map of an earlier run. |
| `-T, --tmpdir` | `./tmp` | Temporary directory; `partition` writes nothing there. |
| `-t, --threads` | `1` | Threads for the partition. |
| `-N, --no-clean-up` | off | Keep the temporary directory; `partition` leaves nothing there. |
| `--inplace` | off | Store the partition in `MAP` itself; refused for a collection entry. |

```bash
# The map that metator network wrote in binning, updated in place
metator partition binning/sample.metacool -t 16 -o binning
```

### `validation` { #validation }

Check the clusters with miComplete and partition the contaminated ones again:
the third step. **Guide:** [Partition and validation](guides/binning.md#validation).

```console
metator validation [OPTIONS] MAP
```

- **Checked clusters**: the overlapping clusters of the partition that reach
  `--size`. A cluster is partitioned again when its weighted completeness
  reaches 33% and its contamination, (weighted redundancy − 1) / weighted
  completeness, reaches 5%. Its parts replace it when the most complete part
  keeps enough of its completeness.
- **Writes** `fasta/mags_with-mges/`, one FASTA file per final cluster (MGE
  contigs included), and two plots in `plots/`: `bins_distribution.pdf`, the
  completeness and contamination of each final cluster, and
  `bins_size_distribution.pdf`, the size of the clusters by quality class (see
  [Cluster quality](concepts.md#cluster-quality)). A plot that fails is a
  warning.
- **Stores** in the map the final clusters, every clustering round, the
  normalization of the network and the marker genes of the contigs, found in
  the final clusters as [`markers`](#markers) finds them, as `pipeline`
  does. The map computes the summary of the clusters from them (see
  [`dump`](#dump)).
- **Keeps** the validation tables (`cluster_summary.txt` and
  `cluster_summary_full.txt`, with miComplete's numbers, `contig_data_final.txt`,
  `binning.txt`, `clusters.txt`, `cluster_members.txt`) and
  `recursive_clusters/` in its temporary directory only; [`dump`](#dump)
  writes the tables from the map.
- **Refuses** a map without the network or the partition, or whose partition
  was made on another network (run `partition` again).

See [Step by step](guides/metacool.md#step-by-step).

| Option | Default | Description |
|---|---|---|
| `MAP` | *required* | A map with the network and partition of `network` and `partition`, or an entry of a collection. |
| `-a, --assembly` | the map's sequences | The assembly FASTA file, plain or gzip-compressed. Without it, the run reads the sequences of the contigs that the map stores (see [The sequences of the contigs](#sequences)); given, it must hold the bases whose md5s the map records. |
| `-A, --algorithm` | `louvain` | `louvain` or `leiden`. |
| `-i, --iterations` | `10` | Iterations of the recursive partition. |
| `-O, --overlap` | `90` | Overlap threshold (%) of the recursive partition. |
| `-r, --res-param` | `1.0` | Resolution of the Leiden algorithm. |
| `-s, --size` | `500000` | Size (bp) from which an overlapping cluster is checked, and that a recursive cluster must exceed. |
| `--seed` | none | Seed of the recursive partition: `partition --seed S` then `validation --seed S` give the clusters of `pipeline --seed S`. |
| `-o, --outdir` | `./` | Output directory: the map, `fasta/mags_with-mges/`, `plots/` and the log. |
| `-p, --prefix` | none | Name the recursive clusters `<prefix>_metator_…`. |
| `-F, --force` | off | Replace the map, `fasta/mags_with-mges/` and the cluster plots of an earlier run. |
| `-T, --tmpdir` | `./tmp` | Temporary directory: the clusters that miComplete checks (up to the size of the assembly), its results, the validation tables and a decompressed assembly. |
| `-t, --threads` | `1` | Threads for the partition, miComplete and the marker genes of the contigs. |
| `-N, --no-clean-up` | off | Keep the temporary directory: miComplete's results and the validation tables. |
| `--inplace` | off | Write the map of the clusters over `MAP`; refused for a collection entry. |

```bash
# The map of a step-by-step run in binning becomes the map of the clusters
metator validation binning/sample.metacool -a assembly.fa -t 16 -o binning
```

### `markers` { #markers }

Find miComplete's marker genes on each contig of the map, as miComplete finds
them in a bin, and store them in the map's `/markers` group, with metacooler:
metacooler computes the completeness, redundancy, weighted completeness and
weighted redundancy of any group of contigs from them as it reads the map,
those that miComplete gives a genome of the map, with no gene to find again,
and an estimate of those of a bin of any other group (see below).
[`validation`](#validation) and [`pipeline`](#pipeline) find them in their
final clusters: run `markers` on a map whose genomes changed since, or whose
genomes another binner made. **API:** `metator.markers.contig_markers`,
`metator.metacool.write_map`; metacooler's `MetaCooler.genome_stats`,
`MetaCooler.cluster_stats` and `MetaCooler.group_stats`.

```console
metator markers [OPTIONS] MAP
```

- **Genomes as bins.** Each genome of the map (the final clusters of
  `validation` or `pipeline`, or another binner's bins set with
  `metacooler reassign`; not `__unbinned__`) is a bin: pyrodigal is trained on
  its contigs in map order, then finds their genes, and pyhmmer searches the
  marker HMMs of both sets (`Bact105`, 105 bacterial markers; `Arch131`, 131
  archaeal ones) in their proteins, E-values counted over the proteins of the
  genome. The hits are read as miComplete reads them, with its thresholds.
  Summed over a genome, the markers give exactly what miComplete gives its
  FASTA file in map order (`fasta/mags/`, `metacooler sequences export
  --split`), which metacooler says (`markers_exact`).
- **Other contigs.** miComplete finds no gene in a bin under 20 kb (with the
  12-bp linkers between its contigs), too little to train on. The contigs of
  such a genome, and those of `__unbinned__`, get their genes in metagenome
  mode, contig by contig, and the E-values of their hits counted over the
  median number of proteins of the genomes trained on: every genome of 20 kb
  or more, whatever it is, the MGE genomes of `mge --reassign` too, which
  have fewer proteins than a MAG and lower it (on a map without one, over
  their own proteins, as one bin).
- **Curated groups.** Summed over any other group of contigs (two MAGs
  merged, a contig moved from one MAG to another, contigs recruited from
  `__unbinned__`), the markers give an estimate, from the genes found in the
  genomes of the map: miComplete, run on the FASTA file of the group, trains
  pyrodigal on the group itself and counts the E-values over its proteins,
  and can give other numbers. On a mock community, 23 of 28 curated groups
  came out exact; the merge of the MAGs of two organisms has a redundancy of
  1.6667 from the markers, 1.1827 from miComplete (see
  [Marker genes of the contigs](formats.md#marker-genes-of-the-contigs)).
- **Stores** the markers in the `/markers` group of the map: the markers and
  weights of both sets, the markers found on each contig (the copies that
  miComplete keeps; `0` for a marker that miComplete sees on the contig but
  drops, which counts in the weighted completeness only), the genes of each
  contig and the genome that they were found in, and the run (its command
  line, thresholds, and how the genes were found; see
  [Marker genes of the contigs](formats.md#marker-genes-of-the-contigs)).
  They replace those of an earlier run, and so does a validation, which finds
  them again in its final clusters. The columns `markers_Bact105` and
  `markers_Arch131` and the `markers` metadata entry of a development build
  of 2.0 go.
- **Every other run keeps them**, those that regroup the contigs too
  (`mge --reassign`, `metacooler reassign`): they are facts about the
  contigs. Their genes were found in the genomes as the run read them, which
  the group records (`assignment_digest`, and the genomes trained on,
  `trained_genomes`): a run that regroups the contigs into other genomes says
  once, in its log, that the markers predate them, and [`report`](#report)
  says so too (`markers_predate_genomes`). Run `markers` again for the
  numbers that miComplete gives the genomes as they are now.
- **Refuses** an assembly that lacks a contig of the map, gives one another
  length, or names a contig by several records, before any work.

| Option | Default | Description |
|---|---|---|
| `MAP` | *required* | A map whose genomes are bins, or an entry of a collection. |
| `-a, --assembly` | the map's sequences | The assembly FASTA file, plain or gzip-compressed. Without it, the run reads the sequences of the contigs that the map stores (see [The sequences of the contigs](#sequences)); given, it must hold the bases whose md5s the map records. |
| `--evalue` | `4e-10` | E-value threshold of a hit, counted over the proteins of the genome: miComplete's `--evalue`. |
| `--bias` | `0.3` | A hit whose score times this is no more than its bias is dropped: miComplete's `--bias`. |
| `--domain-cutoff` | `1e-05` | A hit whose best domain's E-value exceeds the protein's by more than this is dropped: miComplete's `--domain-cutoff`. |
| `-o, --outdir` | the current directory | Output directory of the map and the log. |
| `-F, --force` | off | Replace the map of an earlier run. |
| `-T, --tmpdir` | `./tmp` | Taken for earlier command lines, and unused: the run writes no temporary file. |
| `-t, --threads` | `1` | Threads: genomes, and groups of the other contigs, searched side by side. |
| `-N, --no-clean-up` | off | Taken for earlier command lines, and unused. |
| `--inplace` | off | Store the markers in `MAP` itself; refused for a collection entry. |

```bash
# The marker genes of the contigs of the map of a run, in binning, updated in place
metator markers binning/sample.metacool -a assembly.fa -t 16 -o binning
```

### `mge` { #mge }

Cluster the contigs of mobile genetic elements (MGEs) from their contacts and
store the MGE clusters in the map. [`pipeline --mges`](#pipeline) runs it with
`--reassign`. **API:** `metator.mge.mge_binning`,
`metator.mge.write_mges_fasta`, `metator.metacool.write_map`. **Guide:**
[Clustering mobile genetic elements](guides/mge.md).

```console
metator mge [OPTIONS] MAP
```

- **The map** needs the network of `network`, and metacooler's contact
  statistics of the reads, which give the contacts within each contig (its QC
  block, made from the pairs at 1001 bp by `hicstuff pipeline -M metacool` or
  `metacooler create pairs`, metacooler 0.4.0 or later). A map without them,
  or with none of the MGE contigs, is refused before any work; an MGE contig
  missing from the map is skipped with a warning. The MGE contigs are taken
  longest first, ties by name (see [How it works](guides/mge.md#how-it-works)).
- **Writes** `fasta/mges/`, two files per MGE cluster:
  `MetaTOR_MGE_<ID>.fa`, its contigs, and `MetaTOR_MGE_<ID>.stitched.fa`, one
  record, its contigs joined by 200 `N`.
- **Stores** the round `mge` (the contigs of each cluster and its clustering
  score, `binning_score`; the map computes its length, GC content and hits
  from its contigs, which [`dump`](#dump) writes), replacing an earlier one,
  and the run under `metator` → `mge` in the metadata.
- **`--reassign`** makes each MGE cluster a genome of the map
  (`MetaTOR_MGE_<ID>`): the genomes named after a cluster of the round `mge`
  are the MGE genomes. Its contigs leave the final clusters that held them
  (the log names them); a final cluster left without contigs is no longer a
  genome. The map computes the values of each genome from its contigs, which
  follow; metacooler blanks the results stored on a genome whose contigs
  change (a column of `metacooler annotate`).
- **Replacing the round `mge`** first undoes the earlier MGE genomes (their
  contigs go back to their final cluster) and drops the hosts that `host`
  stored, with a warning.
- **`--random`** stores the round `mge_random` and writes
  `fasta/mges_random/`, leaving the round `mge` alone; refused with
  `--reassign`.

`partition`, `validation` and `pipeline` drop the rounds `mge` and
`mge_random` when they replace the clusters of the map, with a warning: run
`mge` again (`pipeline --mges` makes its own round `mge`).

| Option | Default | Description |
|---|---|---|
| `MAP` | *required* | A map with the network of `network`, or an entry of a collection. |
| `-a, --assembly` | the map's sequences | The assembly FASTA file, plain or gzip-compressed. Without it, the run reads the sequences of the contigs that the map stores (see [The sequences of the contigs](#sequences)); given, it must hold the bases whose md5s the map records. |
| `-m, --mges` | *required* | The MGE contigs, one name per line. |
| `-s, --threshold-bin` | `0.8` | Score above which two contigs, or clusters, are merged. |
| `-r, --random` | off | Shuffle the contigs between the clusters: a random clustering of the same shape. |
| `--reassign` | off | Make each MGE cluster a genome of the map. |
| `--seed` | none | Seed of the random clustering of `--random`. |
| `-o, --outdir` | the current directory | Output directory: the map and `fasta/mges/` (`fasta/mges_random/`). |
| `-F, --force` | off | Replace the map and `fasta/mges/` (`fasta/mges_random/`) of an earlier run. |
| `-T, --tmpdir` | `./tmp` | Temporary directory, where metacooler decompresses a compressed assembly. |
| `-N, --no-clean-up` | off | Keep the temporary directory; `mge` leaves nothing there. |
| `--inplace` | off | Store the MGE clusters in `MAP` itself; refused for a collection entry. |

```bash
# The map of the clusters of a run, in binning, updated in place
metator mge binning/sample.metacool -a assembly.fa -m mges.txt -o binning
# The same, with the MGE clusters as genomes: binning.txt lists the MAGs and the MGE genomes
metator mge binning/sample.metacool -a assembly.fa -m mges.txt -o binning --reassign
metator dump binning/sample.metacool -o tables
```

### `host` { #host }

Find the MAGs that host the MGE clusters of the map from their contacts, and
store them in the map. [`pipeline --mges`](#pipeline) runs it after
`mge --reassign`, but with `--no-host`. **API:** `metator.host.find_hosts`,
`metator.host.stored_hosts`, `metator.host.write_hosts`,
`metator.metacool.write_map`. **Guide:**
[Clustering mobile genetic elements](guides/mge.md#the-hosts).

```console
metator host [OPTIONS] MAP
```

- **The map** needs the network of `network`, the round `mge` of `mge`, and
  MAGs as its genomes: the final clusters of `validation` or `pipeline`, or
  the bins of another binner set with `metacooler reassign`. `__unbinned__`
  and the MGE genomes are not MAGs, and a MAG counts without the MGE contigs
  it holds. A map without any of these is refused before any work.
- **The rule**: the signal of an MGE cluster with a MAG is the sum of the
  network weights between their contigs. A MAG hosts the MGE cluster when it
  has at least `--min-share` % of the cluster's signal with all the MAGs, and
  at least `--min-contigs` of its contigs touch the cluster. An MGE cluster
  can have no host, one or several. Contacts with contigs in no MAG and with
  other MGE clusters do not count, so a host can come from a small part of
  the contacts: `share_of_all` in `mge_hosts.txt` says how small.
- **Writes** `tables/mge_hosts.txt` and `plots/mge_hosts.pdf` (see
  [Hosts of the MGE clusters](formats.md#hosts-of-the-mge-clusters)),
  replacing earlier ones.
- **Stores** the rows of `mge_hosts.txt` in the map, as its link set
  `mge_hosts` (see [Hosts of the MGE clusters](formats.md#hosts-of-the-mge-clusters)):
  one link per MGE cluster and MAG in contact, from the cluster of the round
  `mge` to the genome, with the thresholds of the run. `export`, `report` and
  `dump` read the hosts from there, and `metacooler dump -t links MAP` prints
  them. The run is recorded under `metator` → `host` in the metadata, with
  the digest of the network (`network_digest`).

A run that later replaces the round `mge` (`mge`, but not `--random`), the
genomes (`partition`, `validation`, `pipeline` without `--mges`) or the
network (`network`) drops the hosts, with a warning: run `host` again. So
does an edit of metacooler that changes the contacts or the MGE clusters; one
that only moves them to other rows, or renames a MAG, keeps them. A
`metacooler reassign` that moves a contig keeps the hosts of each MGE cluster
in contact with neither the genomes it changes nor their contigs, and the
set then says nothing of the other MGE clusters (its `unresolved` units,
which metacooler names): run `host` again for theirs.

| Option | Default | Description |
|---|---|---|
| `MAP` | *required* | A map with MGE clusters from `mge`, or an entry of a collection. |
| `-s, --min-share` | `10` | Share (%) of an MGE cluster's signal with the MAGs from which a MAG is a host. |
| `-c, --min-contigs` | `5` | Contigs of a MAG in contact with the MGE cluster from which the MAG is a host. |
| `-o, --outdir` | the current directory | Output directory: the map, `tables/mge_hosts.txt`, `plots/mge_hosts.pdf` and the log. |
| `-F, --force` | off | Replace the map of an earlier run (`mge_hosts.txt` and `mge_hosts.pdf` are replaced without it). |
| `--inplace` | off | Store the hosts in `MAP` itself; refused for a collection entry. |

```bash
# The hosts of the MGE clusters of the map of a run, in binning, updated in place
metator host binning/sample.metacool -o binning
```

### `scaffolds` { #scaffolds }

Order and orient the contigs of each MAG of the map into scaffolds, from their
Hi-C contacts, with instaGRAAL's refine, as instaGRAAL's CPU mode runs it
(`instagraal-endtoend --mode cpu`, no GPU). [`pipeline`](#pipeline) runs it
before `export`, whenever it can scaffold. **API:**
`metator.scaffold.scaffold`. **Guide:**
[Scaffolding the MAGs](guides/pipeline.md#scaffolding-the-mags).
`metator scaffold`, its name in metaTOR 1.x, is an alias: it runs
`metator scaffolds`.

```console
metator scaffolds [OPTIONS] MAP
```

- **The MAGs**: the genomes of the map but `__unbinned__` and the MGE
  genomes, as `export` writes them.
- **The method** (instaGRAAL's refine, its defaults): two contigs of 15 kb
  or more whose ends are each other's clear best partner, from the contacts of
  the 50 kb next to each end, are joined; a contig under 15 kb is placed where
  its contacts clearly fit (a contig under 5 kb, a single bin, has no
  orientation of its own); whole scaffolds are joined from the contacts of the
  200 kb next to their ends; and a circular chromosome of 500 kb or more is
  closed, then cut at its replication origin, from its GC skew. A MAG takes
  about a second.
- **The contacts**: from the pairs files of the run (`--pairs`, the
  libraries summed), each read counted in the restriction fragment it falls
  in with the enzymes of the library (`-e, --enzyme`, or else those that the
  metadata of the map gives: see [The enzymes of the
  library](formats.md#the-enzymes-of-the-library)), as instaGRAAL's own
  pre-processing counts them: refine then writes the scaffolds of
  `instagraal-endtoend --mode cpu`, the same files, byte for byte. Without
  the enzymes, the pairs are counted in bins of 5 kb, by where their reads
  fall: a pair of reads in one fragment on either side of the bound between
  two bins counts between them, where instaGRAAL counts it within one and
  refine drops it, and some joins change (about 8% of instaGRAAL's on the
  MAGs of a mock community, for about the same N50). Or else from the map,
  when its bins are within the contigs (a map of `hicstuff pipeline -M
  metacool`, one bin per restriction fragment, or `--binning 1000`). A map of
  one bin per contig, as `network` and `pipeline` make it from pairs or BAM
  files, tells nothing of where the contacts of a contig are: it is refused
  without `--pairs`.
- **Skipped**: a MAG without a contig of 15 kb or more, which refine would
  not join, and one of more than 5,000 contigs (refine compares every contig
  end with every other, in memory). A MAG that refine stops on (too few
  contacts within its contigs, most often) fails, with a warning; the others
  are scaffolded.
- **Writes** in `scaffolds/` of the output directory, for each MAG
  scaffolded, its scaffolds, `<MAG>_scaffold_1`, `<MAG>_scaffold_2`…, in
  four files (`<MAG>.fa`, `<MAG>.info_frags.txt`, `<MAG>.junctions.tsv`,
  `<MAG>.report.txt`), the table of the MAGs, `scaffolds.txt`, and the map
  of the scaffolds, `<name>.scaffolds.metacool` (see
  [Scaffolds](formats.md#scaffolds)).
- **The map of the scaffolds**: the map of the clusters with the scaffolds of
  each MAG in place of its contigs, each as `<MAG>.fa` holds it, junctions
  included, and every other contig as it is (those of `__unbinned__`, of the
  MGE genomes, of a MAG skipped or failed), in bins of 5 kb along each. Its
  contacts are those of the pairs of `--pairs`, each read counted in the bin
  of the scaffolds that it falls in, whatever `-e`; or else those of the map,
  each bin of the map counted in the bin of the scaffolds that holds its
  middle, as refine counts them. Its genomes are those of the map, with their
  columns and those of `scaffolds.txt`, and their dendrograms when the map has
  some (see [The map of the scaffolds](formats.md#the-map-of-the-scaffolds)).
  It records the command line, and stores its sequences, as a map of the
  contigs stores theirs (see [The sequences of the contigs](#sequences)):
  each scaffold as `<MAG>.fa` holds it, and each other contig, from the
  assembly or the sequences that the map stores; `--no-sequences`, the md5 of
  each alone. A run that scaffolds no MAG writes none.
- **Stores** the scaffolds in the map of the clusters, in its `/scaffolds`
  group, with metacooler (see
  [In the map of the clusters](formats.md#in-the-map-of-the-clusters)): the
  pieces of the contigs of each scaffold, in order and oriented, the
  junctions, the circular scaffolds and the status of each MAG; and the run,
  under `metator` → `scaffolds` of its metadata. The map keeps its order and
  its tables. metacooler reads them back (`MetaCooler.scaffolds`): for each
  contig of a MAG scaffolded, its scaffold, its rank among the contigs of its
  MAG in the order of their scaffolds, which a viewer orders the contigs of
  each genome by, and its orientation there; for each MAG, its scaffolds,
  their N50, its status. Those of an earlier run are replaced. A later run
  that regroups the contigs (`validation`, `mge`), as `metacooler reassign`,
  keeps those of each MAG whose contigs stay together; metacooler drops the
  others, with a warning that names them and `metator scaffolds`, and
  `metacooler merge`, whose summed contacts are other contacts, drops them
  all. The run writes its map as [the steps](#conventions) do:
  `<name>.metacool` in the output directory, or `MAP` itself with
  `--inplace`, or when the output directory holds it.
- **instaGRAAL** 0.3.0 or later, the first with refine, is a dependency of
  metaTOR, which `pip install metator` installs. A run without refine is
  refused before any work.
- **No log file**: it logs to the terminal.

| Option | Default | Description |
|---|---|---|
| `MAP` | *required* | The map of the clusters of a run (`pipeline`, or `validation`, then `mge` and `host` if run), or an entry of a collection. The run writes it, with the scaffolds, to the output directory, under its name, and leaves `MAP` as it was; but `MAP` is updated in place when it is that map already, or with `--inplace`. |
| `-a, --assembly` | the map's sequences | The assembly FASTA file, plain or gzip-compressed. Without it, the run reads the sequences of the contigs that the map stores (see [The sequences of the contigs](#sequences)); given, it must hold the bases whose md5s the map records. |
| `--no-sequences` | off | Store the md5 of each sequence of the map of the scaffolds alone, not its bases. |
| `--pairs` | none | The pairs files of the run: a path, a comma-separated list or a glob pattern; plain, or compressed with gzip, bzip2, zstd or LZ4. Needed for a map of one bin per contig. |
| `-e, --enzyme` | none | The restriction enzymes of the library, as Biopython names them, separated by commas (`DpnII,HinfI`): the pairs of `--pairs` are counted in the restriction fragments of the contigs, as instaGRAAL counts them, for the scaffolds of `instagraal-endtoend --mode cpu`. Without it, in those of the enzymes that the metadata of `MAP` gives (hicstuff stores them, and so does a run of `network` or `pipeline` from pairs or BAM files, those of `--enzyme`: see [The enzymes of the library](formats.md#the-enzymes-of-the-library)), else in bins of 5 kb. Needs `--pairs` (without it, the enzymes of `MAP` go unused); a name that Biopython does not know is refused. |
| `-j, --junctions` | `NNNNNN` | The sequence between two contigs joined in a scaffold, letters only (that of `instagraal-endtoend`; empty: none). |
| `-o, --outdir` | the current directory | The output directory, of the map of the run and of `scaffolds/`. |
| `-F, --force` | off | Replace the map and the `scaffolds/` of an earlier run. |
| `-T, --tmpdir` | `./tmp` | Temporary directory: the FASTA file of the contigs of each MAG and its contact map, which refine reads, and, with `--pairs`, the map of the contigs they are taken from (in restriction fragments with the enzymes of the library, else at 5 kb); then the cool file and the tables that the map of the scaffolds is made from, and, with `--pairs`, the map of the contigs that its contacts are counted in. |
| `-t, --threads` | `1` | Threads binning the pairs. |
| `-N, --no-clean-up` | off | Keep the temporary directory: `mags/<MAG>.fa` and `contacts_<MAG>.cool`, to run `instagraal-refine` on them with other parameters. |
| `--inplace` | off | Store the scaffolds in `MAP` itself; refused for a collection entry. |

```bash
# From the map of a run made from pairs files: their pairs give the contacts,
# counted in the restriction fragments of DpnII, as instaGRAAL counts them;
# the scaffolds are stored in the map, in place (binning holds it)
metator scaffolds binning/sample.metacool -a assembly.fa --pairs 'hicstuff_*/*.valid_idx.pairs.gz' -e DpnII -o binning

# From a map of hicstuff pipeline -M metacool, whose bins are within the
# contigs; the map with the scaffolds written to scaffolded/sample.metacool.
# The map stores the sequences of its contigs: no assembly
metator scaffolds binning/sample.metacool -o scaffolded
```

## Outputs

`dump`, `export` and `report` read the map of the clusters of a run (from
`pipeline`, or from `validation`, then `mge` and `host` if run), or an entry
of a collection. They only read it: a map that another run writes meanwhile is
refused (run the command again). `export` and `report` refuse any map that
`dump` refuses.

### `dump` { #dump }

Write the tables of a run from the map of its clusters: those of its
validation, which a run keeps only in its temporary directory, and its
network. **API:** `metator.dump.dump`.

```console
metator dump [OPTIONS] MAP
```

| Table | Contents |
|---|---|
| `contig_data_final.txt` | One row per contig, in the order of the map: `Name`, `Size`, `GC_content`, `Hit`, `Shotgun_coverage`, `Restriction_site`, the ID, contigs and size of its core, overlapping and recursive clusters, then `Final_cluster`, its genome (`ND` for none). No `ID` column. See [The contig data tables](formats.md#the-contig-data-tables). |
| `cluster_summary.txt` | One row per genome, the final clusters first, in the order of the validation, then the other genomes (the MGE genomes, a curation's), with the columns of metaTOR 1.x, each value computed from the map as it is (see [The summary of the clusters](formats.md#cluster-summary)): `Length` and `Contigs`, `GC-content`, the quality of the marker genes of its contigs and their genes (`CDs`), `N50` to `L90`, the recursive history of a final cluster (`recursive`, `step`, `parent`: empty for the other genomes), `HiC_abundance` and `SG_abundance`. After `host`, `n_mges` and `mges` come last: the MGE clusters that each MAG hosts, from the hosts in the map (empty for the genomes that are no MAG). |
| `binning.txt` | Each contig of a genome and its genome, without a header: the binning that anvi'o imports. |
| `clusters.txt`, `cluster_members.txt` | Every clustering round (`core`, `overlapping`, `recursive_<k>`, `final`, `mge`, `mge_random`), each cluster with its parent, `n_contigs`, `length` and the columns of its round (`recursion_step` of the round `final`, `binning_score` of the round `mge`), then what the map computes of it from its contigs: `gc`, `hits`, `n50` to `l90`, and, from their marker genes, `marker_set` to `weighted_redundancy`, `n_genes` and `markers_exact`; and the contigs of each cluster. The hosts of the MGE clusters are in `mge_hosts.txt`, which `host` and `export` write. |
| `network.txt` | The network, without a header: `contig1`, `contig2` and the weight of their edge (the contact count for `None`), one row per pair of contigs in contact, without contacts within a contig. See [The network](formats.md#the-network). |

- **Genomes**: the tables follow the genomes of the map, which need not be the
  final clusters: the MGE genomes of `mge --reassign`, or a curation by hand
  with `metacooler reassign`. Each value comes from the contigs of a genome
  as they are, so none goes stale. Until a later command changes the genomes
  or the rounds, the tables match those that the run kept in its temporary
  directory, but for the quality of the marker genes, which the map computes
  from the markers that the validation found in the final clusters (those
  of miComplete for a cluster whose genes were found together: see
  [`markers`](#markers)), and the GC content, within 0.01 of miComplete's.
- **Refused**: a map without the clusters of a validation, or without the
  network or the partition of its run (the error names the step to run); a map
  whose network was replaced after the run (run `network -n <normalization>`
  with the run's normalization, or `partition` and `validation` again).
- **Output directory**: give the dump a directory of its own; a `validation`
  or `pipeline` run would refuse its tables as those of an earlier version.
  The tables are written all at once, so a dump that fails leaves the
  directory as it was.

| Option | Default | Description |
|---|---|---|
| `MAP` | *required* | The map of the clusters of a run, or an entry of a collection. |
| `-o, --outdir` | the current directory | Output directory of the tables, made if needed. |
| `-F, --force` | off | Replace the tables of an earlier dump. |

```bash
# The tables of a run, from the map of its clusters
metator dump binning/sample.metacool -o tables
```

### `export` { #export }

Write the outputs of a run again from the map of its clusters, without
running it again: in another directory, or in place of the run's own.
**API:** `metator.outputs`.

```console
metator export [OPTIONS] MAP
```

| Output | Contents | Needs |
|---|---|---|
| `fasta/mags_with-mges/` | The FASTA file of each final cluster, MGE contigs included, its records in the order of the map. | `--assembly`, or the map's sequences |
| `fasta/mags/` | Each MAG as its contigs and stitched, as `pipeline` writes it. | `--assembly`, or the map's sequences |
| `fasta/mges/`, `fasta/mges_random/` | Each MGE cluster of the round `mge` (`mge_random`), as `mge` writes it. | `--assembly`, or the map's sequences; the round |
| `cool/` | One balanced cool file per MAG, with the MGE clusters it hosts. | |
| `tables/` | The tables of [`dump`](#dump), and `mge_hosts.txt`, as the host run stored it in the map. | `mge_hosts.txt`: hosts in the map |
| `plots/` | The plots of the final clusters, from the miComplete values in the map, and `mge_hosts.pdf`. | `mge_hosts.pdf`: hosts in the map |
| `<name>.report.txt`, `<name>.report.html`, `<name>.report_mqc.yaml` | The report, as [`report`](#report) writes it, last. | |

Without `--assembly`, the FASTA files are written from the sequences of the
contigs that the map stores (see [The sequences of the contigs](#sequences)),
each record its contig's name and bases; from a map that stores none, they
are left out and the log names the assembly that the run recorded. The log of the run and its temporary files
cannot be rebuilt (`metacooler sequences export MAP --round overlapping
--split -o DIR` writes the FASTA files of a round). Earlier outputs are replaced only with `-F`, except
`tables/mge_hosts.txt` and `plots/mge_hosts.pdf`, always replaced from a map
that holds hosts. From a map without hosts, the run writes neither: those of
an earlier run are refused without `-F`, and removed with it, so that the
report links no hosts that the map does not hold.

| Option | Default | Description |
|---|---|---|
| `MAP` | *required* | The map of the clusters of a run, or an entry of a collection. |
| `-a, --assembly` | the map's sequences | The assembly FASTA file, plain or gzip-compressed, which `fasta/` is written from, its records as they are; without it, from the sequences that the map stores, and left out from a map that stores none. Given, it must hold the bases whose md5s the map records. |
| `-o, --outdir` | the current directory | Output directory, made if needed. |
| `-F, --force` | off | Replace the folders, tables, cluster plots and report of an earlier run; from a map without hosts, remove the `tables/mge_hosts.txt` and `plots/mge_hosts.pdf` of an earlier run. |
| `-T, --tmpdir` | `./tmp` | Temporary directory, for a decompressed assembly. |

```bash
# Every output of a run, from the map of its clusters and its assembly
metator export binning/sample.metacool -a assembly.fa -o outputs

# The same from the sequences that the map stores; from a map that stores
# none, without the FASTA files: cool/, tables/, plots/ and the report
metator export binning/sample.metacool -o outputs

# The outputs of the run written again in its own output directory
metator export binning/sample.metacool -a assembly.fa -o binning -F
```

### `report` { #report }

Write the report of a run from the map of its clusters. `pipeline` and
`export` write it too. **API:** `metator.report`.

```console
metator report [OPTIONS] MAP
```

| Part | Contents |
|---|---|
| The run | Its steps, input and assembly, the parameters of each step and their command lines; whether the marker genes of the contigs predate the genomes of the map (found in another binning, which a run changed since). |
| The contigs | Number, length, N50, L50, N90, longest and median contig, GC content, median coverage; and how many are in a final cluster, a MAG, an MGE cluster or no cluster. |
| The contacts | The read contacts that metacooler counted (within a contig, within a genome, between genomes, and their ratios), and the network. |
| The clusters | The clusters of each round, and the final clusters by quality class (HQ, MQ, LQ, Contaminated, Other) with their length, from the miComplete values at full precision. |
| The MAGs | One row per MAG: quality class, length, contigs, completeness, contamination, GC content, N50, abundances, share of its contacts within it, and the MGE clusters it hosts. |
| The MGE clusters | After `mge` and `host`: one row per MGE cluster, with its contigs, length, GC content and hosts, and the share of its signal with each. |

It writes three files in the output directory (see
[The report of a run](formats.md#the-report-of-a-run)):

- `<name>.report.txt`: text in a fixed format (key–value sections, then
  tables) for a script or a MultiQC module.
- `<name>.report_mqc.yaml`: [MultiQC](https://multiqc.info) custom content,
  one row of its General Statistics table named `<name>`: `multiqc` on a
  directory of runs gathers them in one table.
- `<name>.report.html`: a page to read the run: its numbers; a table of the
  MAGs that sorts, filters and downloads as CSV, with links to their FASTA
  and cool files when they are beside it; the MGE clusters and their hosts;
  the command lines; and interactive plots, drawn by plotly.js from its CDN.
  Offline, the page shows its numbers and tables without the plots.

An earlier report is replaced only with `-F`.

| Option | Default | Description |
|---|---|---|
| `MAP` | *required* | The map of the clusters of a run, or an entry of a collection. |
| `-o, --outdir` | the current directory | Output directory of the report and the log, made if needed. |
| `-F, --force` | off | Replace the report of an earlier run. |

```bash
# The report of a run, from the map of its clusters
metator report binning/sample.metacool -o report

# The reports of the runs of a project, gathered in one table by MultiQC
metator pipeline sample_1.metacool -a sample_1.fa -o runs/sample_1
metator pipeline sample_2.metacool -a sample_2.fa -o runs/sample_2
multiqc runs
```
