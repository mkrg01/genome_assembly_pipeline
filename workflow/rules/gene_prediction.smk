import os
import re

BRAKER4_VERSION = "v1.1.1"
BRAKER4_COMMIT = "3cdf7fcaaa8f35b3eeef0d011dac0a3a4f86ed79"
BRAKER4_ARCHIVE_SHA256 = "f338c778d13231c629db286ed357dc73ecc7fa0d9b54e10b021a315854d86507"
BRAKER4_DOWNLOAD_DIR = f"results/downloads/braker4/{BRAKER4_VERSION}"

wildcard_constraints:
    assembly_name = organism_name,
    selected_assembly = selected_assembly_pattern

rule fastp_rnaseq_sample:
    input:
        rnaseq_1 = lambda w: rna_samples[w.rnaseq_sample_id][1][0],
        rnaseq_2 = lambda w: rna_samples[w.rnaseq_sample_id][1][1]
    output:
        rnaseq_1 = "results/rnaseq_reads/fastp/{rnaseq_sample_id}_1.fastq",
        rnaseq_2 = "results/rnaseq_reads/fastp/{rnaseq_sample_id}_2.fastq",
        html = "results/rnaseq_reads/fastp/{rnaseq_sample_id}_fastp.html",
        json = "results/rnaseq_reads/fastp/{rnaseq_sample_id}_fastp.json"
    log:
        out = "logs/fastp_rnaseq_sample_{rnaseq_sample_id}.out",
        err = "logs/fastp_rnaseq_sample_{rnaseq_sample_id}.err"
    conda:
        "../envs/fastp.yml"
    threads:
        max(1, int(workflow.cores * 0.1))
    wildcard_constraints:
        rnaseq_sample_id = raw_pattern(rna_samples)
    shell:
        "fastp \
            --in1 {input.rnaseq_1:q} \
            --in2 {input.rnaseq_2:q} \
            --out1 {output.rnaseq_1} \
            --out2 {output.rnaseq_2} \
            --html {output.html} \
            --json {output.json} \
            --thread {threads} > {log.out} 2> {log.err}"

rule download_orthodb_proteins:
    output:
        f"results/downloads/orthodb/{config['orthodb_lineage']}.fa"
    log:
        out = "logs/download_orthodb_proteins.out",
        err = "logs/download_orthodb_proteins.err"
    conda:
        "../envs/pybase.yml"
    params:
        url = f"https://bioinf.uni-greifswald.de/bioinf/partitioned_odb{config['orthodb_version']}/{config['orthodb_lineage']}.fa.gz",
        md5sum = config['orthodb_md5sum']
    shell:
        """
        (
            wget -O {output}.gz {params.url}
            actual_md5=$(md5sum {output}.gz | cut -d' ' -f1)
            if [ "$actual_md5" != "{params.md5sum}" ]; then
                echo "MD5 checksum mismatch for {output}.gz"
                echo "Expected: {params.md5sum}, but got: $actual_md5"
                echo "Please check the download URL or the MD5 checksum."
                echo "Exiting with error code 1."
                exit 1
            else
                echo "MD5 checksum verified for {output}.gz"
            fi
            gunzip {output}.gz
        ) > {log.out} 2> {log.err}
        """

rule download_braker4:
    input:
        script = os.path.join(workflow.basedir, "scripts/download_braker4.py")
    output:
        archive = f"{BRAKER4_DOWNLOAD_DIR}/source.tar.gz",
        source = directory(f"{BRAKER4_DOWNLOAD_DIR}/source"),
        manifest = f"{BRAKER4_DOWNLOAD_DIR}/manifest.json"
    log:
        out = "logs/download_braker4.out",
        err = "logs/download_braker4.err"
    conda:
        "../envs/pybase.yml"
    params:
        url = f"https://codeload.github.com/Gaius-Augustus/BRAKER4/tar.gz/refs/tags/{BRAKER4_VERSION}",
        sha256 = BRAKER4_ARCHIVE_SHA256,
        version = BRAKER4_VERSION,
        commit = BRAKER4_COMMIT
    shell:
        """
        python3 {input.script:q} \
            --url {params.url:q} --sha256 {params.sha256:q} \
            --version {params.version:q} --commit {params.commit:q} \
            --archive {output.archive:q} --source {output.source:q} \
            --manifest {output.manifest:q} > {log.out:q} 2> {log.err:q}
        """


rule braker4:
    input:
        assembly = "results/repeatmasker/{selected_assembly}/{assembly_name}.fa.masked",
        rnaseq = braker4_rnaseq_inputs,
        protein_dataset = f"results/downloads/orthodb/{config['orthodb_lineage']}.fa",
        source = f"{BRAKER4_DOWNLOAD_DIR}/source",
        source_manifest = f"{BRAKER4_DOWNLOAD_DIR}/manifest.json",
        busco_database = "results/downloads/busco_downloads",
        template = os.path.join(workflow.basedir, "config/braker4.ini"),
        script = os.path.join(workflow.basedir, "scripts/run_braker4.py"),
        validation_script = os.path.join(workflow.basedir, "scripts/filter_gff_by_fasta_ids.py"),
        compleasm_script = os.path.join(workflow.basedir, "scripts/braker4_compleasm.py")
    output:
        gff3 = "results/braker4/{selected_assembly}/{assembly_name}/braker.gff3",
        gtf = "results/braker4/{selected_assembly}/{assembly_name}/braker.gtf",
        cds = "results/braker4/{selected_assembly}/{assembly_name}/braker.codingseq",
        aa = "results/braker4/{selected_assembly}/{assembly_name}/braker.aa",
        manifest = "results/braker4/{selected_assembly}/{assembly_name}/run.json"
    log:
        out = "logs/braker4_{selected_assembly}_{assembly_name}.out",
        err = "logs/braker4_{selected_assembly}_{assembly_name}.err"
    # The controller runs on the host; the child workflow launches Apptainer.
    # Explicitly opt out of the entrypoint's global containerized image.
    container:
        None
    conda:
        "../envs/braker4.yml"
    threads:
        48
    resources:
        mem_mb = 120000
    params:
        rnaseq_r1 = lambda wildcards, input: list(input.rnaseq)[::2],
        rnaseq_r2 = lambda wildcards, input: list(input.rnaseq)[1::2],
        rnaseq_source = braker4_rnaseq_config["source"],
        varus_genus = braker4_rnaseq_config["genus"],
        varus_species = braker4_rnaseq_config["species"],
        sample = "{assembly_name}_{selected_assembly}",
        outdir = "results/braker4/{selected_assembly}/{assembly_name}",
        lineage = config["busco_lineage_dataset"],
        container_cache = "results/downloads/braker4/containers"
    shell:
        """
        python3 {input.script:q} \
            --source {input.source:q} --source-manifest {input.source_manifest:q} \
            --template {input.template:q} --sample {params.sample:q} \
            --genome {input.assembly:q} --proteins {input.protein_dataset:q} \
            --rnaseq-source {params.rnaseq_source:q} \
            --varus-genus '{params.varus_genus}' --varus-species '{params.varus_species}' \
            --rnaseq-r1 {params.rnaseq_r1:q} --rnaseq-r2 {params.rnaseq_r2:q} \
            --busco-downloads {input.busco_database:q} --lineage {params.lineage:q} \
            --threads {threads} --mem-mb {resources.mem_mb} \
            --container-cache {params.container_cache:q} --output-dir {params.outdir:q} \
            > {log.out:q} 2> {log.err:q}
        """

rule copy_isoforms:
    input:
        cds = "results/braker4/{selected_assembly}/{assembly_name}/braker.codingseq",
        aa = "results/braker4/{selected_assembly}/{assembly_name}/braker.aa"
    output:
        cds = "results/isoforms/{selected_assembly}/{assembly_name}_cds.fa",
        aa = "results/isoforms/{selected_assembly}/{assembly_name}_aa.fa"
    log:
        out = "logs/copy_isoforms_{selected_assembly}_{assembly_name}.out",
        err = "logs/copy_isoforms_{selected_assembly}_{assembly_name}.err"
    conda:
        "../envs/cdskit.yml"
    shell:
        """
        (
            cp {input.cds} {output.cds}
            cp {input.aa} {output.aa}
        ) > {log.out} 2> {log.err}
        """

rule extract_transcript:
    input:
        gff3 = "results/braker4/{selected_assembly}/{assembly_name}/braker.gff3",
        assembly = "results/repeatmasker/{selected_assembly}/{assembly_name}.fa.masked"
    output:
        "results/isoforms/{selected_assembly}/{assembly_name}_transcript.fa"
    log:
        out = "logs/extract_transcript_{selected_assembly}_{assembly_name}.out",
        err = "logs/extract_transcript_{selected_assembly}_{assembly_name}.err"
    conda:
        "../envs/gffread.yml"
    shell:
        """
        (
            gffread \
                {input.gff3} \
                -g {input.assembly} \
                -w {output}
        ) > {log.out} 2> {log.err}
        """

rule extract_longest_cds:
    input:
        cds = "results/braker4/{selected_assembly}/{assembly_name}/braker.codingseq",
        gff3 = "results/braker4/{selected_assembly}/{assembly_name}/braker.gff3",
        script = os.path.join(workflow.basedir, "scripts/select_longest_cds.py")
    output:
        "results/longest_cds/{selected_assembly}/{assembly_name}_cds.fa"
    log:
        out = "logs/extract_longest_cds_{selected_assembly}_{assembly_name}.out",
        err = "logs/extract_longest_cds_{selected_assembly}_{assembly_name}.err"
    conda:
        "../envs/pybase.yml"
    shell:
        """
        python3 {input.script:q} \
            --cds {input.cds:q} --gff3 {input.gff3:q} --output {output:q} \
            > {log.out:q} 2> {log.err:q}
        """

rule extract_longest_cds_aa:
    input:
        cds = "results/longest_cds/{selected_assembly}/{assembly_name}_cds.fa",
        aa = "results/isoforms/{selected_assembly}/{assembly_name}_aa.fa"
    output:
        "results/longest_cds/{selected_assembly}/{assembly_name}_aa.fa"
    log:
        out = "logs/extract_longest_cds_aa_{selected_assembly}_{assembly_name}.out",
        err = "logs/extract_longest_cds_aa_{selected_assembly}_{assembly_name}.err"
    conda:
        "../envs/cdskit.yml"
    threads:
        4
    shell:
        """
        (
            cdskit intersection --seqfile {input.cds} --seqfile2 {input.aa} --outfile {input.cds}.aa.tmp --outfile2 {output}
            rm {input.cds}.aa.tmp
        ) > {log.out} 2> {log.err}
        """

rule extract_longest_cds_transcript:
    input:
        cds = "results/longest_cds/{selected_assembly}/{assembly_name}_cds.fa",
        transcript = "results/isoforms/{selected_assembly}/{assembly_name}_transcript.fa"
    output:
        "results/longest_cds/{selected_assembly}/{assembly_name}_transcript.fa"
    log:
        out = "logs/extract_longest_cds_transcript_{selected_assembly}_{assembly_name}.out",
        err = "logs/extract_longest_cds_transcript_{selected_assembly}_{assembly_name}.err"
    conda:
        "../envs/cdskit.yml"
    threads:
        4
    shell:
        """
        (
            cdskit intersection --seqfile {input.cds} --seqfile2 {input.transcript} --outfile {input.cds}.tmp --outfile2 {output}
            rm {input.cds}.tmp
        ) > {log.out} 2> {log.err}
        """

rule filter_longest_cds_gff3:
    input:
        script = os.path.join(workflow.basedir, "scripts/filter_gff_by_fasta_ids.py"),
        fasta = "results/longest_cds/{selected_assembly}/{assembly_name}_cds.fa",
        gff3 = "results/braker4/{selected_assembly}/{assembly_name}/braker.gff3"
    output:
        "results/longest_cds/{selected_assembly}/{assembly_name}.gff3"
    log:
        out = "logs/filter_longest_cds_gff3_{selected_assembly}_{assembly_name}.out",
        err = "logs/filter_longest_cds_gff3_{selected_assembly}_{assembly_name}.err"
    conda:
        "../envs/pybase.yml"
    shell:
        """
        (
            python3 {input.script:q} \
                --fasta {input.fasta} \
                --gff3 {input.gff3} \
                --output {output}
        ) > {log.out} 2> {log.err}
        """

rule seqkit_stats_proteins:
    input:
        "results/{gene}/{selected_assembly}/{assembly_name}_aa.fa"
    output:
        txt = "results/{gene}/seqkit/{selected_assembly}/{assembly_name}_seqkit_stats.txt",
        tsv = "results/{gene}/seqkit/{selected_assembly}/{assembly_name}_seqkit_stats.tsv"
    log:
        out = "logs/seqkit_stats_proteins_{gene}_{selected_assembly}_{assembly_name}.out",
        err = "logs/seqkit_stats_proteins_{gene}_{selected_assembly}_{assembly_name}.err"
    conda:
        "../envs/seqkit.yml"
    wildcard_constraints:
        gene = "(isoforms|longest_cds)",
        selected_assembly = selected_assembly_pattern
    shell:
        """
        (
            seqkit stats --all {input} > {output.txt}
            seqkit stats --all --tabular {input} > {output.tsv}
        ) > {log.out} 2> {log.err}
        """

rule busco_proteins_mode:
    input:
        aa = "results/{gene}/{selected_assembly}/{assembly_name}_aa.fa",
        database = "results/downloads/busco_downloads"
    output:
        directory("results/{gene}/busco_proteins/{selected_assembly}/BUSCO_{assembly_name}_aa.fa")
    log:
        out = "logs/busco_proteins_mode_{gene}_{selected_assembly}_{assembly_name}.out",
        err = "logs/busco_proteins_mode_{gene}_{selected_assembly}_{assembly_name}.err"
    conda:
        "../envs/busco.yml"
    threads:
        max(1, int(workflow.cores * 0.95))
    params:
        lineage_dataset = config["busco_lineage_dataset"]
    wildcard_constraints:
        gene = "(isoforms|longest_cds)",
        selected_assembly = selected_assembly_pattern
    shell:
        "busco \
            --in {input.aa} \
            --out_path $(dirname {output}) \
            --mode proteins \
            --cpu {threads} \
            --lineage_dataset {params.lineage_dataset} \
            --download_path {input.database} \
            --offline > {log.out} 2> {log.err}"

oma_release = config.get("oma_release", "May2026")
if not isinstance(oma_release, str) or not re.fullmatch(r"[A-Za-z]+[0-9]{4}", oma_release):
    raise ValueError("Set oma_release to an OMA release such as May2026.")
oma_database = f"results/downloads/omamer/{oma_release}/LUCA.h5"


rule download_omamer_database:
    output:
        oma_database
    log:
        out = "logs/download_omamer_database.out",
        err = "logs/download_omamer_database.err"
    conda:
        "../envs/omamer.yml"
    params:
        url = f"https://omabrowser.org/All.{oma_release}/LUCA.h5"
    shell:
        "wget {params.url} -O {output} > {log.out} 2> {log.err}"

rule omamer_search:
    input:
        aa = "results/longest_cds/{selected_assembly}/{assembly_name}_aa.fa",
        database = oma_database
    output:
        "results/longest_cds/omark/{selected_assembly}/{assembly_name}.omamer"
    log:
        out = "logs/omamer_search_{selected_assembly}_{assembly_name}.out",
        err = "logs/omamer_search_{selected_assembly}_{assembly_name}.err"
    conda:
        "../envs/omamer.yml"
    threads:
        max(1, int(workflow.cores * 0.95))
    shell:
        "omamer search \
            --db {input.database} \
            --query {input.aa} \
            --out {output} \
            --nthreads {threads} > {log.out} 2> {log.err}"

rule omark:
    input:
        database = oma_database,
        omamer_search = "results/longest_cds/omark/{selected_assembly}/{assembly_name}.omamer"
    output:
        directory("results/longest_cds/omark/{selected_assembly}/{assembly_name}_omark")
    log:
        out = "logs/omark_{selected_assembly}_{assembly_name}.out",
        err = "logs/omark_{selected_assembly}_{assembly_name}.err"
    conda:
        "../envs/omark.yml"
    shell:
        "omark \
            --file {input.omamer_search} \
            --database {input.database} \
            --outputFolder {output} > {log.out} 2> {log.err}"

NUCLEAR_PREFIX = f"results/release/{genome_version}/nuclear/{{selected_assembly}}/{{assembly_name}}_{genome_version}_{{selected_assembly}}"


rule format_for_submission:
    input:
        assembly = "results/repeatmasker/{selected_assembly}/{assembly_name}.fa.masked",
        isoform_cds = "results/isoforms/{selected_assembly}/{assembly_name}_cds.fa",
        isoform_gff3 = "results/braker4/{selected_assembly}/{assembly_name}/braker.gff3",
        longest_cds = "results/longest_cds/{selected_assembly}/{assembly_name}_cds.fa",
        longest_gff3 = "results/longest_cds/{selected_assembly}/{assembly_name}.gff3",
        isoform_aa = "results/isoforms/{selected_assembly}/{assembly_name}_aa.fa",
        longest_aa = "results/longest_cds/{selected_assembly}/{assembly_name}_aa.fa",
        isoform_rna = "results/isoforms/{selected_assembly}/{assembly_name}_transcript.fa",
        longest_rna = "results/longest_cds/{selected_assembly}/{assembly_name}_transcript.fa",
        rename = os.path.join(workflow.basedir, "scripts/rename_submission_gene_models.py"),
        readme = os.path.join(workflow.basedir, "scripts/write_submission_readme.py")
    output:
        assembly = f"{NUCLEAR_PREFIX}.fa.gz",
        isoform_cds = f"{NUCLEAR_PREFIX}_isoforms.cds.fa.gz",
        isoform_gff3 = f"{NUCLEAR_PREFIX}_isoforms.gff3.gz",
        longest_cds = f"{NUCLEAR_PREFIX}_representative.cds.fa.gz",
        longest_gff3 = f"{NUCLEAR_PREFIX}_representative.gff3.gz",
        isoform_aa = f"{NUCLEAR_PREFIX}_isoforms.aa.fa.gz",
        longest_aa = f"{NUCLEAR_PREFIX}_representative.aa.fa.gz",
        isoform_rna = f"{NUCLEAR_PREFIX}_isoforms.transcript.fa.gz",
        longest_rna = f"{NUCLEAR_PREFIX}_representative.transcript.fa.gz",
        mapping = f"{NUCLEAR_PREFIX}_gene_ids.tsv",
        readme = f"{NUCLEAR_PREFIX}_README.md"
    log:
        out = "logs/format_for_submission_{selected_assembly}_{assembly_name}.out",
        err = "logs/format_for_submission_{selected_assembly}_{assembly_name}.err"
    conda:
        "../envs/pybase.yml"
    wildcard_constraints:
        selected_assembly = selected_assembly_pattern
    params:
        species = release_organism_name,
        genome_version = genome_version
    shell:
        """
        (
            gzip -nc {input.assembly:q} > {output.assembly:q}
            python3 {input.rename:q} \
                --id-map {output.mapping:q} \
                --isoform-fasta {input.isoform_aa:q} {output.isoform_aa:q} \
                --isoform-fasta {input.isoform_rna:q} {output.isoform_rna:q} \
                --representative-fasta {input.longest_aa:q} {output.longest_aa:q} \
                --representative-fasta {input.longest_rna:q} {output.longest_rna:q} \
                --species-name {params.species:q} \
                --isoform-cds {input.isoform_cds} \
                --isoform-gff3 {input.isoform_gff3} \
                --longest-cds {input.longest_cds} \
                --longest-gff3 {input.longest_gff3} \
                --output-isoform-cds {output.isoform_cds} \
                --output-isoform-gff3 {output.isoform_gff3} \
                --output-longest-cds {output.longest_cds} \
                --output-longest-gff3 {output.longest_gff3}
            python3 {input.readme:q} \
                --assembly-name "{wildcards.assembly_name}" \
                --genome-version "{params.genome_version}" \
                --input-assembly {input.assembly} \
                --input-isoform-cds {input.isoform_cds} \
                --input-isoform-gff3 {input.isoform_gff3} \
                --input-longest-cds {input.longest_cds} \
                --input-longest-gff3 {input.longest_gff3} \
                --output-assembly {output.assembly} \
                --output-isoform-cds {output.isoform_cds} \
                --output-isoform-gff3 {output.isoform_gff3} \
                --output-longest-cds {output.longest_cds} \
                --output-longest-gff3 {output.longest_gff3} \
                --output-readme {output.readme}
        ) > {log.out} 2> {log.err}
        """


if globals().get("enable_organelle_submission", True) and configured_oatk_organelles_with_annotation():
    rule format_organelle_with_annotation_for_submission:
        input:
            genome = lambda wildcards: organelle_submission_input_paths_with_annotation(
                wildcards.assembly_name,
                wildcards.organelle,
            )["genome"],
            annotation = lambda wildcards: organelle_submission_input_paths_with_annotation(
                wildcards.assembly_name,
                wildcards.organelle,
            )["annotation"],
            validation = lambda wildcards: organelle_annotation_output_paths(
                wildcards.assembly_name, wildcards.organelle
            )["validation"]
        output:
            genome = f"results/release/{genome_version}/organelle/{{organelle}}/{{assembly_name}}_{genome_version}_{{organelle}}.fa.gz",
            annotation = f"results/release/{genome_version}/organelle/{{organelle}}/{{assembly_name}}_{genome_version}_{{organelle}}.gbk.gz",
            readme = f"results/release/{genome_version}/organelle/{{organelle}}/{{assembly_name}}_{genome_version}_{{organelle}}_README.md"
        log:
            out = "logs/format_organelle_for_submission_{organelle}_{assembly_name}.out",
            err = "logs/format_organelle_for_submission_{organelle}_{assembly_name}.err"
        conda:
            "../envs/pybase.yml"
        wildcard_constraints:
            organelle = "|".join(configured_oatk_organelles_with_annotation())
        params:
            genome_version = genome_version,
            annotation_tool = lambda w: (
                "manual curation" if curated_annotations.get(w.organelle)
                else configured_organelle_annotation_tool(w.organelle)
            )
        shell:
            """
            (
                python3 workflow/scripts/validate_organelle_annotation.py \
                    --check-report {input.validation:q}
                python3 workflow/scripts/copy_submission_file_to_gzip.py \
                    --input {input.genome:q} \
                    --output {output.genome:q}
                python3 workflow/scripts/add_organelle_locus_tags_to_genbank.py \
                    --input {input.annotation:q} \
                    --output {output.annotation:q} \
                    --species-name {wildcards.assembly_name:q} \
                    --organelle {wildcards.organelle:q}
                python3 workflow/scripts/write_organelle_submission_readme.py \
                    --organelle {wildcards.organelle:q} \
                    --annotation-tool {params.annotation_tool:q} \
                    --assembly-name {wildcards.assembly_name:q} \
                    --genome-version {params.genome_version:q} \
                    --input-genome {input.genome:q} \
                    --input-annotation {input.annotation:q} \
                    --output-genome {output.genome:q} \
                    --output-annotation {output.annotation:q} \
                    --output-readme {output.readme:q}
            ) > {log.out} 2> {log.err}
            """

if globals().get("enable_organelle_submission", True) and configured_oatk_organelles_without_annotation():
    rule format_organelle_without_annotation_for_submission:
        input:
            genome = lambda wildcards: organelle_submission_input_paths_without_annotation(
                wildcards.assembly_name,
                wildcards.organelle,
            )["genome"]
        output:
            genome = f"results/release/{genome_version}/organelle/{{organelle}}/{{assembly_name}}_{genome_version}_{{organelle}}.fa.gz",
            readme = f"results/release/{genome_version}/organelle/{{organelle}}/{{assembly_name}}_{genome_version}_{{organelle}}_README.md"
        log:
            out = "logs/format_organelle_without_annotation_for_submission_{organelle}_{assembly_name}.out",
            err = "logs/format_organelle_without_annotation_for_submission_{organelle}_{assembly_name}.err"
        conda:
            "../envs/pybase.yml"
        wildcard_constraints:
            organelle = "|".join(configured_oatk_organelles_without_annotation())
        params:
            genome_version = genome_version
        shell:
            """
            (
                python3 workflow/scripts/copy_submission_file_to_gzip.py \
                    --input {input.genome:q} \
                    --output {output.genome:q}
                python3 workflow/scripts/write_organelle_submission_readme.py \
                    --organelle {wildcards.organelle:q} \
                    --assembly-name {wildcards.assembly_name:q} \
                    --genome-version {params.genome_version:q} \
                    --input-genome {input.genome:q} \
                    --output-genome {output.genome:q} \
                    --output-readme {output.readme:q}
            ) > {log.out} 2> {log.err}
            """
