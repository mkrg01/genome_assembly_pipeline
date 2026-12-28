"""Resolve the active samples once, independently of previous runs."""
import csv
import os
from pathlib import Path
import re


def file_key(path):
    try:
        s = os.stat(path)
    except FileNotFoundError:
        return os.path.realpath(path)
    return s.st_dev, s.st_ino


def discover(reserved, hifi, rna):
    if hifi:
        for path in sorted(Path("raw_data").glob("*.hifi_reads.bam")):
            yield "hifi", path.name.removesuffix(".hifi_reads.bam"), str(path), ""
    if not rna:
        return
    pairs = {}
    for path in sorted(Path("raw_data").glob("*")):
        match = re.fullmatch(r"(.+)_([12])\.(?:fq|fastq)(?:\.gz)?", path.name)
        if not match or file_key(path) in reserved:
            continue
        sample, mate = match.groups()
        slots = pairs.setdefault(sample, ["", ""])
        if slots[int(mate) - 1]:
            raise ValueError(f"Multiple RNA-seq files for {sample} read {mate}")
        slots[int(mate) - 1] = str(path)
    for sample, pair in pairs.items():
        yield "rnaseq", sample, *pair


def from_sheet(sheet):
    with open(sheet, encoding="utf-8-sig", newline="") as handle:
        rows = csv.reader(handle, delimiter="\t")
        if next(rows, []) != ["type", "sample", "read1", "read2"]:
            raise ValueError(f"{sheet}: expected TSV columns type, sample, read1, read2")
        for row in rows:
            if not row:
                continue
            if len(row) not in (3, 4):
                raise ValueError(f"{sheet}:{rows.line_num}: invalid sample row")
            yield (*row, "") if len(row) == 3 else tuple(row)


def resolve_samples(sheet, reserved_paths, use_hifi=True, use_rna=True):
    used = {}

    def reserve(path, role):
        key = file_key(path)
        if key in used:
            raise ValueError(f"Input {path} used twice ({used[key]} and {role})")
        used[key] = role

    for path in reserved_paths:
        reserve(path, "Hi-C/ONT")
    rows = from_sheet(sheet) if sheet else discover(used, use_hifi, use_rna)
    groups = {"hifi": {}, "rnaseq": {}}
    for kind, sample, r1, r2 in rows:
        group = kind.removesuffix("_curated")
        if group not in groups:
            raise ValueError(f"Unknown sample type: {kind}")
        if (group == "hifi" and not use_hifi) or (group == "rnaseq" and not use_rna):
            continue
        if not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", sample):
            raise ValueError(f"Invalid sample ID: {sample!r}")
        if sample in groups[group]:
            raise ValueError(f"Duplicate {group} sample: {sample}")
        if not r1 or bool(r2) != (group == "rnaseq"):
            raise ValueError(f"{kind} sample {sample} expects " +
                             ("paired R1 and R2" if group == "rnaseq" else "one input"))
        paths = [r1, r2] if r2 else [r1]
        if kind == "hifi":
            if not r1.endswith(".bam"):
                raise ValueError(f"{sample}: expected a HiFi BAM")
            paths.append(r1 + ".pbi")
        if kind == "hifi_curated" and not r1.endswith((".fq.gz", ".fastq.gz")):
            raise ValueError(f"{sample}: curated HiFi inputs must be gzipped FASTQ")
        for path in paths:
            reserve(path, f"{kind}/{sample}")
        groups[group][sample] = (kind, paths)
    return groups["hifi"], groups["rnaseq"]


def raw_pattern(samples):
    return "|".join(re.escape(name) for name, (kind, _) in samples.items()
                    if not kind.endswith("_curated")) or r"(?!)"


def processed(samples, name):
    kind, paths = samples[name]
    if kind.endswith("_curated"):
        return paths
    if kind == "hifi":
        return [f"results/hifi_reads/fastplong/{name}_hifi_reads_curated.fastq.gz"]
    return [f"results/rnaseq_reads/fastp/{name}_{i}.fastq" for i in (1, 2)]
