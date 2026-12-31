# Only request measurements already produced for each stage.
qc_stages = ["external"] if external_assembly else [
    "hifiasm", "organelle_removal", "fcs",
    *(["purge_dups"] if purge_dups_enabled else []),
    *(["longstitch"] if longstitch_enabled else []),
    *(["yahs"] if hic_reads_enabled else []),
    "renamed",
]
qc_rows = []
for label in selected_assemblies:
    for stage in qc_stages:
        base = f"results/{stage}"
        sources = {"fasta": f"{base}/assembly/{label}/{assembly_name}.fa"}
        if stage in {"hifiasm", "organelle_removal", "fcs", "purge_dups", "renamed"}:
            sources["busco"] = f"{base}/busco_genome/{label}/BUSCO_{assembly_name}.fa"
            stem = f"{base}/merqury/{label}/{assembly_name}.merqury"
            sources["qv"] = f"{stem}.qv"
            sources["completeness"] = f"{stem}.completeness.stats"
        if stage in {"hifiasm", "organelle_removal", "fcs", "renamed"}:
            sources["tidk"] = f"{base}/tidk/{label}/{assembly_name}_tidk_search_telomeric_repeat_windows.tsv"
        qc_rows.append((label, stage, sources))


rule qc_summary:
    input:
        [path for _, _, sources in qc_rows for path in sources.values()]
    output:
        summary = "results/qc/assembly_summary.tsv",
        busco = [] if external_assembly else ["results/qc/busco_by_id.tsv"]
    params:
        rows = qc_rows
    log:
        "logs/qc_summary.log"
    conda:
        "../envs/pybase.yml"
    script:
        "../scripts/assembly_qc.py"


release_root = f"results/release/{genome_version}"


rule release_all:
    input:
        nuclear = nuclear_release_files(assembly_name),
        organelle = (organelle_submission_output_paths(assembly_name, genome_version)
                     if enable_organelle_submission else []),
        qc = rules.qc_summary.output,
        mappings = ([] if external_assembly else expand_selected_assembly_paths(
            "results/renamed/mapping/{selected_assembly}/{assembly_name}_rename.tsv", assembly_name
        ))
    output:
        checksums = f"{release_root}/SHA256SUMS",
        citations = f"{release_root}/CITATIONS.md",
        versions = f"{release_root}/software_versions.tsv",
        qc = [f"{release_root}/qc/{os.path.basename(path)}" for path in rules.qc_summary.output],
        mappings = ([] if external_assembly else [
            f"{release_root}/nuclear/{label}/{assembly_name}_{genome_version}_{label}_sequence_ids.tsv"
            for label in selected_assemblies
        ])
    params:
        citation_plan = citation_plan
    log:
        "logs/release_all.log"
    conda:
        "../envs/pybase.yml"
    script:
        "../scripts/release_checksums.py"
