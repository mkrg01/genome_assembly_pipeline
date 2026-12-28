"""Record the actual files selected for this analysis."""
import csv
import json
from pathlib import Path


def record(job):
    with open(job.output.tsv, "w", newline="") as handle:
        table = csv.writer(handle, delimiter="\t", lineterminator="\n")
        table.writerow(["type", "sample", "read1", "read2", "bytes1", "bytes2"])
        for kind, sample, files in job.params.rows:
            r1, *rest = files
            r2 = rest[0] if rest else ""
            table.writerow([kind, sample, r1, r2, Path(r1).stat().st_size,
                            Path(r2).stat().st_size if r2 else ""])
    Path(job.output.metadata).write_text(json.dumps({
        "git_commit": job.params.revision,
        "pipeline_image": job.params.image,
        "config": job.params.settings,
    }, indent=2, sort_keys=True) + "\n")
    Path(job.log[0]).write_text(f"{len(job.params.rows)} input groups\n")


if __name__ == "__main__":
    record(snakemake)
