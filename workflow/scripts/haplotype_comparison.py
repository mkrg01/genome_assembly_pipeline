"""Compare two prepared haplotypes while keeping matching local IDs distinct."""
from collections import Counter
import csv
import json
from pathlib import Path
import tempfile

from gene_synteny import GENE_FIELDS, blocks, fasta_records, read_genes, search, write_table


def combine(prepared, target):
    genes, contigs = [], []
    with (target / "proteins.fa").open("w") as aa, (target / "data.gff").open("w") as gff:
        for i, folder in enumerate(prepared, 1):
            label, prefix = f"hap{i}", f"h{i}"
            for row in read_genes(folder / "genes.tsv"):
                for key in ("gene_id", "protein_id", "contig"):
                    row[key] = f"{label}:{row[key]}"
                for key in ("tool_id", "tool_contig"):
                    row[key] = prefix + row[key]
                genes.append(row)
                gff.write(f"{row['tool_contig']}\t{row['tool_id']}\t{row['start']+1}\t{row['end']}\n")
            for name, seq in fasta_records(folder / "proteins.fa"):
                aa.write(f">{prefix}{name}\n{seq}\n")
            metadata = json.loads((folder / "inputs.json").read_text())
            for row in metadata["contigs"]:
                contigs.append({"assembly": label, **row})
    write_table(target / "genes.tsv", GENE_FIELDS, genes)
    return contigs


def cross_hits(raw, output):
    with raw.open() as source, output.open("w") as dest:
        for line in source:
            query, subject, _ = line.split("\t", 2)
            if query[:2] != subject[:2]:
                dest.write(line)


def summarize_pairs(path, output):
    counts = Counter()
    with path.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            a, b = sorted((row["contig_a"], row["contig_b"]))
            if not a.startswith("hap1:") or not b.startswith("hap2:"):
                raise ValueError(f"Unexpected haplotype pair {a}, {b}")
            counts[a[5:], b[5:]] += 1
    with output.open("w") as handle:
        handle.write("hap1_contig\thap2_contig\tanchors\n")
        for (a, b), n in sorted(counts.items(), key=lambda pair: (-pair[1], pair[0])):
            handle.write(f"{a}\t{b}\t{n}\n")


def compare(prepared, outdir, threads):
    outdir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=outdir) as tmp:
        work = Path(tmp)
        contigs = combine(prepared, work)
        write_table(outdir/"contigs.tsv", ["assembly", "name", "length", "genes"], contigs)
        search(work/"proteins.fa", work/"hits.tsv", threads)
        cross_hits(work/"hits.tsv", work/"cross.tsv")
        blocks(work, work/"cross.tsv", outdir)
        summarize_pairs(outdir/"anchors.tsv", outdir/"sequence_pairs.tsv")


if __name__ == "__main__":
    compare([Path(f).parent for f in snakemake.input.genes],
            Path(snakemake.output.pairs).parent, snakemake.threads)
    Path(snakemake.log[0]).write_text("Compared hap1 and hap2\n")
