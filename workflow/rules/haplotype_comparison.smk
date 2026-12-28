# Optional cross-haplotype comparison. The existing self-comparisons stay independent.
hap_base = f"results/haplotype_comparison/{assembly_name}"
hap_prepared = f"results/gene_synteny/{{hap}}/{assembly_name}/prepared"
hap_labels = ["hap1", "hap2"]


rule haplotype_alignments:
    input:
        target = downstream_assembly_path(assembly_name, "hap1"),
        query = downstream_assembly_path(assembly_name, "hap2")
    output:
        f"{hap_base}/hap2_to_hap1.paf"
    log:
        "logs/haplotype_alignments.log"
    threads:
        min(16, workflow.cores)
    conda:
        "../envs/minimap2.yml"
    shell:
        "minimap2 -t {threads} -x asm5 {input.target:q} {input.query:q} > {output:q} 2> {log:q}"


rule haplotype_synteny:
    input:
        genes = expand(f"{hap_prepared}/genes.tsv", hap=hap_labels),
        proteins = expand(f"{hap_prepared}/proteins.fa", hap=hap_labels),
        metadata = expand(f"{hap_prepared}/inputs.json", hap=hap_labels),
        support = os.path.join(workflow.basedir, "scripts/gene_synteny.py")
    output:
        pairs = f"{hap_base}/sequence_pairs.tsv",
        contigs = f"{hap_base}/contigs.tsv",
        anchors = f"{hap_base}/anchors.tsv",
        blocks = f"{hap_base}/blocks.tsv",
        bedpe = f"{hap_base}/anchors.bedpe",
        summary = f"{hap_base}/summary.json",
        matches = f"{hap_base}/data.blast",
        gff = f"{hap_base}/data.gff",
        collinearity = f"{hap_base}/data.collinearity"
    log:
        "logs/haplotype_synteny.log"
    threads:
        min(16, workflow.cores)
    resources:
        mem_mb = 16000
    container:
        None
    conda:
        "../envs/gene_synteny.yml"
    script:
        "../scripts/haplotype_comparison.py"


rule haplotype_comparison:
    input:
        rules.haplotype_alignments.output,
        rules.haplotype_synteny.output
