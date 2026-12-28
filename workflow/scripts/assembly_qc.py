"""Summarize declared inputs only. Coordinates and IDs may change between stages."""
from collections import Counter
import csv
import math
from pathlib import Path
import re


def fasta_stats(path):
    lengths = []
    n_bases = n_runs = 0
    last_n = False
    with open(path, "rb") as handle:
        # Unwrapped chromosome sequences can span hundreds of megabytes.
        at_start = True
        while line := handle.readline(1024 * 1024):
            if at_start and line.startswith(b">"):
                while not line.endswith(b"\n") and line:
                    line = handle.readline(1024 * 1024)
                lengths.append(0)
                last_n = False
                continue
            at_start = line.endswith(b"\n")
            seq = line.strip().upper()
            if not seq:
                continue
            if not lengths:
                raise ValueError(f"{path}: sequence before FASTA header")
            lengths[-1] += len(seq)
            if b"N" in seq:
                n_bases += seq.count(b"N")
                n_runs += sum(1 for _ in re.finditer(b"N+", seq)) - int(last_n and seq.startswith(b"N"))
            last_n = seq.endswith(b"N")
    if not lengths or not min(lengths):
        raise ValueError(f"{path}: missing or empty FASTA record")
    total = sum(lengths)
    cumulative = 0
    for length in sorted(lengths, reverse=True):
        cumulative += length
        if 2 * cumulative >= total:
            break
    return dict(sequences=len(lengths), total_bp=total, n50_bp=length,
                n_runs=n_runs, n_pct=round(100 * n_bases / total, 6))


def busco_calls(directory):
    tables = list(Path(directory).glob("run_*/full_table.tsv"))
    if len(tables) != 1:
        raise ValueError(f"{directory}: expected one BUSCO run_*/full_table.tsv")
    codes = {"Complete": "S", "Duplicated": "D", "Fragmented": "F", "Missing": "M"}
    calls = {}
    with tables[0].open() as handle:
        for row in csv.reader(handle, delimiter="\t"):
            if not row or row[0].startswith("#"):
                continue
            key, status = row[:2]
            if status not in codes or calls.setdefault(key, codes[status]) != codes[status]:
                raise ValueError(f"{tables[0]}: unexpected status for {key}: {status}")
    if not calls:
        raise ValueError(f"Empty BUSCO table in {directory}")
    return calls


def merqury_value(path, column):
    rows = [line.split() for line in Path(path).read_text().splitlines() if line.strip()]
    if len(rows) != 1 or len(rows[0]) != 5:
        raise ValueError(f"{path}: expected one single-assembly Merqury record")
    return float(rows[0][column])


def end_windows(path):
    # Count only sequences with distinct first and last TIDK windows.
    ends = {}
    with open(path) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            hit = int(row["forward_repeat_number"]) + int(row["reverse_repeat_number"]) > 0
            window = int(row["window"])
            bounds = ends.setdefault(row["id"], [window, window, hit, hit])
            if window < bounds[0]:
                bounds[0], bounds[2] = window, hit
            if window > bounds[1]:
                bounds[1], bounds[3] = window, hit
    hits = Counter(int(a) + int(b) for lo, hi, a, b in ends.values() if lo != hi)
    return dict(tidk_evaluated=sum(hits.values()), tidk_one_end=hits[1], tidk_both_ends=hits[2])


def summarize(rows, summary, matrix):
    results, previous, calls = [], {}, {}
    for label, stage, sources in rows:
        stats = fasta_stats(sources["fasta"])
        if "busco" in sources:
            statuses = busco_calls(sources["busco"])
            calls[f"{label}:{stage}"] = statuses
            counts = Counter(statuses.values())
            stats.update({f"busco_{code}": counts[code] for code in "SDFM"})
            stats["qv"] = merqury_value(sources["qv"], 3)
            stats["completeness_pct"] = merqury_value(sources["completeness"], 4)
        if "tidk" in sources:
            stats.update(end_windows(sources["tidk"]))
        before = previous.get(label, {})
        differences = {}
        for key in ("total_bp", "sequences", "n50_bp", "busco_S", "busco_D",
                    "busco_M", "qv", "completeness_pct"):
            if key in stats and key in before:
                delta = stats[key] - before[key]
                if math.isfinite(delta):
                    differences[f"delta_{key}"] = round(delta, 6)
        results.append(dict(assembly=label, stage=stage, **stats, **differences))
        previous[label] = stats

    fields = ["assembly", "stage", "sequences", "total_bp", "n50_bp", "n_runs", "n_pct",
              "busco_S", "busco_D", "busco_F", "busco_M", "qv", "completeness_pct",
              "tidk_evaluated", "tidk_one_end", "tidk_both_ends",
              "delta_total_bp", "delta_sequences", "delta_n50_bp", "delta_busco_S",
              "delta_busco_D", "delta_busco_M", "delta_qv", "delta_completeness_pct"]
    with open(summary, "w", newline="") as handle:
        table = csv.DictWriter(handle, fields, restval="NA", delimiter="\t", lineterminator="\n")
        table.writeheader()
        table.writerows(results)
    if matrix:
        with open(matrix, "w", newline="") as handle:
            table = csv.writer(handle, delimiter="\t", lineterminator="\n")
            table.writerow(["busco_id", *calls])
            for key in sorted(set().union(*calls.values())):
                table.writerow([key, *(c.get(key, "NA") for c in calls.values())])


if __name__ == "__main__":
    summarize(snakemake.params.rows, snakemake.output.summary,
              snakemake.output.busco[0] if snakemake.output.busco else None)
    Path(snakemake.log[0]).write_text(f"{len(snakemake.params.rows)} assembly stages\n")
