"""Maps that metaTOR reads and writes, made from pairs files in the tests: the map
of the contigs that a run starts from, and the map of a binning written from
its pairs, the oracle of the maps that metaTOR writes from a map of the
contigs."""

import os
import tempfile

import metacooler
import pandas as pd

import metator.metacool as mtmc
from metator.version import __version__

# What metaTOR measures on the assembly, by column of the contigs table of a
# map and by key of the contig data of metator.network.create_contig_data, as
# metaTOR stores it (metator.metacool.CONTIG_COLUMNS): a run reads the
# restriction sites and the coverage from the map, where --enzyme and --depth
# measure none.
ASSEMBLY_COLUMNS = {"gc": "GC", "depth": "coverage", "n_restriction_sites": "RS"}

# The same, as metaTOR 1.4.0 stored it, the restriction sites plus one as the
# contig data counts them (metator.metacool.LEGACY_CONTIG_COLUMNS).
LEGACY_ASSEMBLY_COLUMNS = {"GC_content": "GC", "Shotgun_coverage": "coverage", "Restriction_site": "RS"}


def contig_map(pairs, contig_data, outfile, assembly_name=None, columns=True, metadata=None):
    """The map of the contigs that a run starts from, made from its pairs files as
    metacooler create pairs makes it: one bin per contig (hicstuff pipeline -M
    metacool makes one bin per restriction fragment, which gives the same
    network), every contig in __unbinned__, the longest first, with the contact
    statistics of the reads (the QC block)."""
    pairs = [str(pairs)] if isinstance(pairs, (str, os.PathLike)) else [str(path) for path in pairs]
    names = list(contig_data)
    metacooler.from_pairs(
        str(outfile),
        bins=pd.DataFrame({"chrom": names, "start": 0, "end": [contig_data[name]["length"] for name in names]}),
        pairs=pairs,
        contig_genome_map=None,
        assembly_name=assembly_name,
        metadata=metadata,
        qc=True,
        ps=False,
        keep_partial=False,
    )
    if columns:
        store_assembly_columns(outfile, contig_data)
    return outfile


def pairs_map(pairs, contig_data, outfile, bin_summary=None, assembly_name=None, metadata=None):
    """The map of a binning written from its pairs, as metator metacool of metaTOR
    1.4.0 wrote it (metator.metacool.write_metacool): metacooler create pairs
    with the final clusters (Final_cluster of the contig data file contig_data,
    ND for none), then the contig columns that metaTOR measured (those of
    CONTIG_COLUMNS whose column of the contig data, TABLE_COLUMNS, the table
    fills) stored as metaTOR stores them."""
    table = pd.read_csv(str(contig_data), sep="\t", dtype=str, keep_default_na=False)
    bins = pd.DataFrame({"chrom": table["Name"], "start": 0, "end": table["Size"].astype("int64")})
    final = table["Final_cluster"].str.strip()
    binned = ~final.isin(mtmc.UNBINNED)
    contig_bin = dict(zip(table["Name"][binned], final[binned], strict=True))
    contig_columns = [
        column
        for column in mtmc.CONTIG_COLUMNS
        if mtmc.TABLE_COLUMNS[column] in table and not table[mtmc.TABLE_COLUMNS[column]].str.strip().eq("-").all()
    ]
    metacooler.from_pairs(
        str(outfile),
        bins=bins,
        pairs=[str(pairs)],
        contig_genome_map={name: contig_bin.get(name, "ND") for name in bins["chrom"]},
        assembly_name=assembly_name,
        genomes_table=str(bin_summary) if bin_summary and contig_bin else None,
        genomes_table_format="1",
        metadata={"metator": {"version": __version__, **(metadata or {})}},
        ps=False,
        keep_partial=False,
    )
    # In an edit session, as metaTOR stores its columns: a fresh copy of the
    # map, as metacooler stages every map it writes.
    with tempfile.TemporaryDirectory() as scratch, metacooler.staged_edit(str(outfile)) as staged:
        stored = pd.DataFrame({"Name": table["Name"]})
        for column in contig_columns:
            values = pd.to_numeric(table[mtmc.TABLE_COLUMNS[column]])
            stored[column] = mtmc.map_values(column, values)
        columns = os.path.join(scratch, "contig_columns.txt")
        stored.to_csv(columns, sep="\t", index=False)
        mtmc._write_back_columns(staged, columns, contig_columns)
    return outfile


def store_assembly_columns(metacool, contig_data, legacy=False):
    """Add to the contigs table of a map what metaTOR measures on the assembly
    (ASSEMBLY_COLUMNS: gc, and depth and n_restriction_sites where measured,
    as contig_data gives them, the restriction sites without the one that it
    adds), with metacooler annotate, as metaTOR stores them; with legacy, as
    metaTOR 1.4.0 stored them in the maps it wrote (LEGACY_ASSEMBLY_COLUMNS)."""
    assembly_columns = LEGACY_ASSEMBLY_COLUMNS if legacy else ASSEMBLY_COLUMNS
    measured = [column for column, key in assembly_columns.items() if any(str(data[key]) != "-" for data in contig_data.values())]
    if not measured:
        return

    def value(data, column):
        held = data[assembly_columns[column]]
        # The restriction sites without the one that the contig data adds.
        return str(held - 1 if column == "n_restriction_sites" and held != "-" else held)

    with tempfile.TemporaryDirectory() as scratch:
        table = os.path.join(scratch, "contig_columns.txt")
        with open(table, "w") as handle:
            handle.write("\t".join(["Name", *measured]) + "\n")
            for name, data in contig_data.items():
                handle.write("\t".join([name, *(value(data, column) for column in measured)]) + "\n")
        # A contig of no length, which metacooler leaves out of the map, has a
        # row in the table: no warning about it.
        metacooler.annotate(str(metacool), contigs_table=table, contigs_table_format="Name", unmatched="ignore", inplace=True)
