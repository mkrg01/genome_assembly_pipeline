"""Validate the inputs to all without launching analysis tools."""
import csv
import gzip
from itertools import zip_longest
from pathlib import Path
import re
import shutil
import zlib

from gene_synteny import genome_lengths

KNOWN_KEYS = set("""
pipeline_version organism_name assembly_name genome_version assembly_version plots_only
sample_sheet external_assembly external_gff3 external_repeatmasker selected_assemblies
hifiasm_dual_scaf ont_reads hic_reads_r1 hic_reads_r2 oatk_lineage oatk_organelle
oatk_minimum_kmer_coverage taxid fcs_gx_taxid purge_dups_enabled purge_dups_cutoffs
longstitch_enabled yahs_restriction_enzymes busco_lineage_dataset tidk_clade
tidk_telomeric_repeat_unit dfam_version dfam_lineage_name braker4_rnaseq_source
orthodb_version orthodb_lineage orthodb_md5sum min_long_contig_length
self_dotplot_min_alignment_length self_dotplot_additional_alignment_lengths
circos_plot_tracks circos_plot_x_major_tick_interval circos_plot_x_minor_tick_interval
organelle_annotation organelle_reference_cds_qc curated_annotations pga_v2_form
pga_v2_ir pga_v2_pidentity pga_v2_link pga_v2_redundancy pga_v2_qcoverage pga_v2_warning
""".split())


def fastq_ids(path, mate=None):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rb") as handle:
        count = 0
        while header := handle.readline():
            count += 1
            seq = handle.readline().rstrip(b"\r\n")
            plus = handle.readline()
            quality = handle.readline().rstrip(b"\r\n")
            tokens = header[1:].split()
            if (not header.startswith(b"@") or not tokens or not seq or
                    not plus.startswith(b"+") or len(seq) != len(quality)):
                raise ValueError(f"{path}: malformed FASTQ record {count}")
            name = tokens[0]
            if mate and (name.endswith((b"/1", b"/2")) and not name.endswith(b"/" + mate)
                         or len(tokens) > 1 and tokens[1].startswith((b"1:", b"2:"))
                         and tokens[1][:1] != mate):
                raise ValueError(f"{path}: wrong mate at record {count}")
            yield re.sub(rb"/[12]$", b"", name)
        if not count:
            raise ValueError(f"{path}: no reads")


def check_reads(r1, r2):
    if not r2:
        for _ in fastq_ids(r1):
            pass
        return
    pairs = zip_longest(fastq_ids(r1, b"1"), fastq_ids(r2, b"2"))
    for number, (a, b) in enumerate(pairs, 1):
        if a != b:
            raise ValueError(f"{r1}, {r2}: different read IDs or counts at pair {number}")


def check_gff3(path, lengths):
    with open(path) as handle:
        count = 0
        for number, line in enumerate(handle, 1):
            if line.startswith("##FASTA"):
                break
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"{path}:{number}: expected nine GFF3 fields")
            start, end = int(fields[3]), int(fields[4])
            if start < 1 or end < start or (lengths is not None and end > lengths.get(fields[0], 0)):
                raise ValueError(f"{path}:{number}: invalid interval or unknown FASTA ID {fields[0]}")
            count += 1
        if not count:
            raise ValueError(f"{path}: no GFF3 features")


def check(job):
    problems = []
    unknown = set(job.config) - KNOWN_KEYS
    if unknown:
        problems.append("Unknown configuration: " + ", ".join(sorted(unknown)))
    name = job.params.organism
    if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", name) or len(name.replace("_", " ").split()) < 2:
        problems.append("Use a genus_species organism_name for BRAKER4 and release")
    with open(job.input.manifest) as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    types = {row["type"] for row in rows}
    for role, required in (("hifi", job.params.require_hifi), ("rnaseq", job.params.require_rna)):
        if required and not types.intersection({role, role + "_curated"}):
            problems.append(f"No {role} samples")
    for name in job.params.references:
        if not any(row["type"] == "reference" and row["sample"] == name for row in rows):
            problems.append(f"No GenBank references for {name}")
    lengths = None
    for row in rows:
        kind, first, second = row["type"], row["read1"], row["read2"]
        try:
            for path in filter(None, (first, second)):
                if not Path(path).is_file() or not Path(path).stat().st_size:
                    raise ValueError(f"Missing or empty file: {path}")
            if kind in {"rnaseq", "rnaseq_curated", "hic", "ont", "hifi_curated"}:
                check_reads(first, second)
            elif kind == "hifi":
                with gzip.open(first, "rb") as handle:
                    if handle.read(4) != b"BAM\x01":
                        raise ValueError(f"{first}: invalid BAM header")
                    while handle.read(1024 * 1024):
                        pass
            elif kind == "assembly":
                lengths = genome_lengths(first)
            elif kind == "gff3":
                check_gff3(first, lengths)
        except (OSError, ValueError, EOFError, zlib.error) as error:
            problems.append(f"{kind}/{row['sample']}: {error}")
    free = shutil.disk_usage(".").free / 2**30
    summary = f"{len(rows)} input groups, {free:.1f} GiB free. See {job.input.manifest}"
    Path(job.log[0]).write_text("\n".join([summary, *problems]) + "\n")
    print(summary)
    if problems:
        raise ValueError("Preflight failed:\n" + "\n".join(problems))


if __name__ == "__main__":
    check(snakemake)
