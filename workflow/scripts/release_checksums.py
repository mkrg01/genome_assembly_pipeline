"""Copy small QC tables and checksum only the files in the current release."""
import hashlib
from pathlib import Path
import shutil


def release(job):
    for sources, targets in ((job.input.qc, job.output.qc),
                             (job.input.mappings, job.output.mappings)):
        for source, target in zip(sources, targets, strict=True):
            shutil.copyfile(source, target)
    paths = [*job.input.nuclear, *job.input.organelle, *job.output.qc, *job.output.mappings]
    checksums = Path(job.output.checksums)
    with checksums.open("w") as handle:
        for path in sorted(map(Path, paths)):
            digest = hashlib.sha256()
            with path.open("rb") as source:
                for chunk in iter(lambda: source.read(1024 * 1024), b""):
                    digest.update(chunk)
            handle.write(f"{digest.hexdigest()}  {path.relative_to(checksums.parent)}\n")
    Path(job.log[0]).write_text(f"{len(paths)} release files\n")


if __name__ == "__main__":
    release(snakemake)
