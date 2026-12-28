import argparse
from pathlib import Path


ORGANELLE_LABELS = {
    "mitochondrion": "mitochondrial",
    "mitochondria": "mitochondrial",
    "mito": "mitochondrial",
    "chloroplast": "chloroplast",
    "plastid": "plastid",
    "pltd": "plastid",
}


def parse_args():
    parser = argparse.ArgumentParser(
        description="Write a README.md describing organelle release file provenance."
    )
    parser.add_argument("--organelle", required=True)
    parser.add_argument("--annotation-tool")
    parser.add_argument("--assembly-name", required=True)
    parser.add_argument("--genome-version", required=True)
    parser.add_argument("--input-genome", type=Path, required=True)
    parser.add_argument("--input-annotation", type=Path)
    parser.add_argument("--output-genome", type=Path, required=True)
    parser.add_argument("--output-annotation", type=Path)
    parser.add_argument("--output-readme", type=Path, required=True)
    return parser.parse_args()


def organelle_label(organelle: str):
    try:
        return ORGANELLE_LABELS[organelle]
    except KeyError as exc:
        raise ValueError(
            f"Unsupported organelle '{organelle}'. Expected one of: {', '.join(ORGANELLE_LABELS)}"
        ) from exc


def quote_path(path: Path):
    return f"`{path.as_posix()}`"


def write_readme(args):
    label = organelle_label(args.organelle)
    args.output_readme.parent.mkdir(parents=True, exist_ok=True)
    annotation_tool = getattr(args, "annotation_tool", None)
    input_annotation = getattr(args, "input_annotation", None)
    output_annotation = getattr(args, "output_annotation", None)
    annotation_args = [annotation_tool, input_annotation, output_annotation]
    if any(annotation_args) and not all(annotation_args):
        raise ValueError(
            "--annotation-tool, --input-annotation, and --output-annotation must be "
            "provided together."
        )

    content = f"""# {args.assembly_name} {args.genome_version}

The {label} genome in {quote_path(args.output_genome)} comes from {quote_path(args.input_genome)}.
The FASTA and any accompanying GenBank file use the same sequence IDs and coordinates.
"""
    if input_annotation:
        if annotation_tool == "manual curation":
            source = f"manually curated in {quote_path(Path(input_annotation.name))}"
        else:
            source = f"taken from {quote_path(input_annotation)} (generated with `{annotation_tool}`)"
        content += (
            f"\nThe annotation in {quote_path(output_annotation)} was {source}. "
            "DDBJ-style `/locus_tag` qualifiers were added during release.\n"
        )
    else:
        content += "\nGenBank is omitted because no annotation tool was configured.\n"

    args.output_readme.write_text(content)


def main():
    args = parse_args()
    write_readme(args)


if __name__ == "__main__":
    main()
