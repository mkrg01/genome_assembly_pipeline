import sys
sys.path.insert(0, os.path.join(workflow.basedir, "scripts"))
from sample_inputs import processed, raw_pattern, resolve_samples

sample_sheet = config.get("sample_sheet")
if sample_sheet is not None and (not isinstance(sample_sheet, str) or not sample_sheet.strip()):
    raise ValueError("sample_sheet must be a TSV path or null.")
reserved_reads = [*(hic_reads_r1 or []), *(hic_reads_r2 or [])]
if config.get("ont_reads"):
    reserved_reads.append(config["ont_reads"])
use_local_rna = braker4_rnaseq_config["source"] == "local" or (
    enable_organelle_submission and bool(configured_oatk_organelles_with_rna_editing_post_curation())
)
hifi_samples, rna_samples = resolve_samples(
    sample_sheet, reserved_reads, external_assembly is None, use_local_rna
)
rnaseq_sample_ids = list(rna_samples)

rule record_inputs:
    input:
        sources = source_files,
        sheet = [sample_sheet] if sample_sheet else []
    output:
        tsv = "results/provenance/input_files.tsv",
        metadata = "results/provenance/run.json"
    log:
        "logs/record_inputs.log"
    params:
        rows = lambda w: list(source_rows()),
        settings = lambda w: dict(config),
        image = pipeline_image_uri,
        revision = pipeline_revision
    conda:
        "../envs/pybase.yml"
    script:
        "../scripts/record_inputs.py"


rule preflight:
    input:
        manifest = rules.record_inputs.output.tsv,
        reader = os.path.join(workflow.basedir, "scripts/gene_synteny.py")
    params:
        require_rna = use_local_rna,
        require_hifi = external_assembly is None,
        references = [name for name in configured_oatk_organelles_with_annotation()
                      if enable_organelle_submission and has_organelle_reference_cds_qc(name)],
        organism = organism_name
    log:
        "logs/preflight.log"
    conda:
        "../envs/pybase.yml"
    script:
        "../scripts/preflight.py"
