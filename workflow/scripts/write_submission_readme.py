import argparse
from pathlib import Path

from rename_submission_gene_models import make_submission_prefix


def parse_args():
    parser = argparse.ArgumentParser(
        description="Write a README.md describing release file provenance."
    )
    parser.add_argument("--assembly-name", required=True)
    parser.add_argument("--genome-version", required=True)
    parser.add_argument("--input-assembly", type=Path, required=True)
    parser.add_argument("--input-isoform-cds", type=Path, required=True)
    parser.add_argument("--input-isoform-gff3", type=Path, required=True)
    parser.add_argument("--input-longest-cds", type=Path, required=True)
    parser.add_argument("--input-longest-gff3", type=Path, required=True)
    parser.add_argument("--output-assembly", type=Path, required=True)
    parser.add_argument("--output-isoform-cds", type=Path, required=True)
    parser.add_argument("--output-isoform-gff3", type=Path, required=True)
    parser.add_argument("--output-longest-cds", type=Path, required=True)
    parser.add_argument("--output-longest-gff3", type=Path, required=True)
    parser.add_argument("--output-readme", type=Path, required=True)
    return parser.parse_args()


def quote_path(path: Path):
    return f"`{path.as_posix()}`"


def write_readme(args):
    prefix = make_submission_prefix(args.assembly_name)
    args.output_readme.parent.mkdir(parents=True, exist_ok=True)

    content = f"""# {args.assembly_name} {args.genome_version}

{quote_path(args.output_assembly)} contains the soft-masked genome from {quote_path(args.input_assembly)}.

| Models | GFF3 source | CDS source |
| --- | --- | --- |
| All isoforms | {quote_path(args.input_isoform_gff3)} | {quote_path(args.input_isoform_cds)} |
| One representative per gene | {quote_path(args.input_longest_gff3)} | {quote_path(args.input_longest_cds)} |

GFF3, CDS, protein and transcript files share the same IDs (e.g. `{prefix}_000001.t1`).
`*_gene_ids.tsv` maps the original BRAKER4 IDs to release IDs and marks representative transcripts.
"""

    args.output_readme.write_text(content)


def main():
    args = parse_args()
    write_readme(args)


if __name__ == "__main__":
    main()
