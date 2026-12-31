# Configuration Guide

This document explains:

1. **Required input files** to be placed in the `raw_data` directory.  
2. **Configuration parameters** to set in `config/config.yml`.

---

## 1. Input Files (`raw_data/`)

The full assembly workflow requires **PacBio HiFi reads**. With `external_assembly` set, the main workflow instead starts from that FASTA and skips read-based assembly/QC and organelle processing. Nuclear gene prediction uses **local paired-end RNA-seq reads** by default. With `braker4_rnaseq_source: "varus"`, BRAKER4 samples public SRA RNA-seq instead, so local reads are optional for nuclear annotation targets. Organelle RNA-editing curation still requires local paired-end RNA-seq, including in the full `all` target when organelle annotation is enabled.

Place your raw sequencing files in the `raw_data` directory with the following naming conventions:

| File Type                  | Naming Pattern               | Example                                    |
| -------------------------- | ---------------------------- | ------------------------------------------ |
| PacBio HiFi reads          | `*.hifi_reads.bam` | `SAMPLE1.hifi_reads.bam`                    |
| Index for HiFi reads  | `*.hifi_reads.bam.pbi` | `SAMPLE1.hifi_reads.bam.pbi`                    |
| External assembly FASTA (optional starting point) | Any path set in `external_assembly` | `raw_data/GCA_054852875.1_ASM5485287v1_genomic.fna` |
| Ultra-long ONT reads (optional) | Any FASTQ path in config (`.fastq.gz`, `.fq.gz`, `.fastq`, `.fq`) | `raw_data/ont_reads.fastq.gz`              |
| Hi-C reads R1 (optional) | One or more FASTQ paths in `hic_reads_r1` (`.fastq.gz`, `.fq.gz`, `.fastq`, `.fq`) | `raw_data/hic_R1.fastq.gz` |
| Hi-C reads R2 (optional) | One or more FASTQ paths in `hic_reads_r2` (`.fastq.gz`, `.fq.gz`, `.fastq`, `.fq`) | `raw_data/hic_R2.fastq.gz` |
| Paired-end RNA-seq (R1)    | `*_1.fastq.gz`, `*_1.fq.gz`, `*_1.fastq`, or `*_1.fq`        | `RNASEQ1_1.fastq.gz`                       |
| Paired-end RNA-seq (R2)    | `*_2.fastq.gz`, `*_2.fq.gz`, `*_2.fastq`, or `*_2.fq`        | `RNASEQ1_2.fastq.gz`                       |

**Notes:**

- By default, only files in `raw_data/` are discovered. Configured Hi-C and ONT reads are excluded from RNA-seq.
- To select samples explicitly, set `sample_sheet` to a TSV with columns `type`, `sample`, `read1`, `read2`. Use `hifi` (BAM, leave `read2` empty) or `rnaseq` (paired FASTQ). To reuse filtered reads, use `hifi_curated` (gzipped FASTQ) or `rnaseq_curated` (paired FASTQ). Paths are relative to the working directory or absolute.
- PacBio HiFi reads are not required when `external_assembly` is set. For plotting from existing annotations, set `external_gff3` and `external_repeatmasker`, then run `plots_all`; RNA-seq is unnecessary when gene prediction is not requested.
- RNA-seq raw FASTQ inputs can be gzipped or plain text. The pipeline normalizes them during preprocessing, so downstream rules keep using the same internal filenames.
- Keep only one raw RNA-seq file per sample and read pair. For example, do not place both `SAMPLE_1.fastq.gz` and `SAMPLE_1.fq` in `raw_data/`.
- Ultra-long ONT reads are optional and can improve assembly quality when integrated with HiFi reads. See the [hifiasm documentation](https://github.com/chhylp123/hifiasm?tab=readme-ov-file#ultra-long-ont-integration) for details.
- Hi-C reads are optional and should be provided as matching R1/R2 paths in `hic_reads_r1` and `hic_reads_r2`. Multiple lanes can be listed in matching order. If Hi-C reads are configured, the pipeline uses them for hifiasm phasing, runs YaHS scaffolding on each assembly listed in `selected_assemblies`, and prepares Juicebox-ready contact maps. See the [hifiasm documentation](https://github.com/chhylp123/hifiasm?tab=readme-ov-file#hi-c-integration) and the [YaHS documentation](https://github.com/c-zhou/yahs) for details.
- LongStitch is enabled by default. It uses the curated HiFi reads produced by this workflow.

---

## 2. Configuration File (`config/config.yml`)

Edit `config/config.yml` to match your dataset and analysis requirements.  
The sections below follow the order of `config/config.yml`.

### Runtime

| Parameter | Description | Example |
| --- | --- | --- |
| `pipeline_version` | Container image tag used by the entrypoint Snakefiles. The workflow builds the full image URI as `docker://aurelia01/genome_assembly_pipeline:<pipeline_version>`. | `"v0.12.0"` |
| `organism_name` | Use `Genus_species` for annotation and release. Legacy `assembly_name` is accepted. | `"Dioncophyllum_thollonii"` |
| `genome_version` | Filesystem-safe version label for this genome release. Used for release directories and output file names; legacy `assembly_version` is still accepted as a fallback. | `"v1.0"` |
| `plots_only` | Limit `all` to Circos/linear plots and required repeat analysis; disable read-based assembly and gene prediction. Use for replotting staged inputs without the original sequencing reads. | `false` |
| `external_assembly` | Optional starting FASTA for the main workflow. When set and `plots_only` is false, `all` runs nuclear annotation, QC, release, synteny, and plots without HiFi assembly/QC or organelle processing. Requires exactly one `selected_assemblies` label. Plain/gzipped FASTA is staged into `results/external/assembly/` with IDs preserved. | `"raw_data/GCA_054852875.1_ASM5485287v1_genomic.fna"` |
| `external_gff3` | Optional plain GFF3 for the gene plot track. Defaults to the pipeline BRAKER4 GFF3. Affects plotting only; requires exactly one selected assembly. | `"raw_data/genes.gff3"` |
| `external_repeatmasker` | Optional plain cross_match-format `.out.xm` for repeat plot tracks. Defaults to pipeline repeat analysis, which runs if needed. Affects plotting only; requires exactly one selected assembly. | `"raw_data/genome.fa.out.xm"` |

Use `plots_all` to request just Circos/linear plots and the dependencies of enabled tracks. External annotation coordinates and sequence IDs must match the downstream FASTA. The older `circos_plot_all` target still includes cumulative annotation, QC, and release dependencies.

### Hifiasm Genome Assembly

| Parameter | Description | Example |
| --- | --- | --- |
| `selected_assemblies`   | One or more assemblies to process after hifiasm. Allowed values: `{"primary", "hap1", "hap2"}`. Downstream outputs are written under assembly-specific subdirectories such as `results/fcs/assembly/<selected_assembly>/...` or `results/release/<genome_version>/nuclear/<selected_assembly>/...`. Release outputs are produced for every selected assembly. When Hi-C integration is enabled, these correspond to hifiasm `hic.p_ctg`, `hic.hap1.p_ctg`, and `hic.hap2.p_ctg` outputs, which are then scaffolded with YaHS and exported as Juicebox-ready contact-map files. After the configured scaffolding steps, each selected assembly is sorted by decreasing sequence length and renamed under `results/renamed/assembly/<selected_assembly>/...`; this renamed assembly is used by RepeatModeler, RepeatMasker, annotation, and release generation. Organelle release assets are staged separately under `results/release/<genome_version>/organelle/...` according to `oatk_organelle` and `organelle_annotation`. | `["primary", "hap1", "hap2"]` |
| `hifiasm_dual_scaf`    | Optional: Enable hifiasm self-scaffolding by adding `--dual-scaf`. `{true, false}` | `false` |
| `ont_reads`             | Optional: Path to ultra-long ONT reads in FASTQ format (`.fastq.gz`, `.fq.gz`, `.fastq`, or `.fq`). Set to `null` to disable ONT integration. [See hifiasm docs](https://github.com/chhylp123/hifiasm?tab=readme-ov-file#ultra-long-ont-integration) | `null` |
| `hic_reads_r1`          | Optional: Hi-C read 1 input for hifiasm phasing, YaHS scaffolding, and Juicebox-ready contact maps. Set to `null` to disable Hi-C integration, or provide one or more FASTQ paths as a YAML list. Must be paired with `hic_reads_r2`. [See hifiasm docs](https://github.com/chhylp123/hifiasm?tab=readme-ov-file#hi-c-integration) | `["raw_data/hic_R1.fastq.gz"]` |
| `hic_reads_r2`          | Optional: Hi-C read 2 input for hifiasm phasing, YaHS scaffolding, and Juicebox-ready contact maps. Must match `hic_reads_r1` in length and order. | `["raw_data/hic_R2.fastq.gz"]` |

### Oatk Organelle Assembly

| Parameter | Description | Example |
| --- | --- | --- |
| `oatk_lineage`          | Lineage of the Oatk HMM profile database. [Lineage list](https://github.com/c-zhou/OatkDB/blob/main/v20230921/TAXID) | `"magnoliopsida"` |
| `oatk_organelle`        | One or more organelles to assemble, specified as a YAML list: `["mitochondrion"]`, `["chloroplast"]`, or `["mitochondrion", "chloroplast"]`. Order does not matter; empty lists, duplicate organelles, strings, and aliases are rejected. Defaults to both organelles if omitted. | `["mitochondrion", "chloroplast"]` |
| `oatk_minimum_kmer_coverage`| Minimum kmer coverage used for Oatk. Use `"auto"` to estimate the value as 7 times the nuclear HiFi read coverage inferred from total HiFi read bases and the first selected hifiasm assembly length, or set a positive integer to override. The resolved value and metadata are written under `results/oatk/auto/`. [Instructions](https://github.com/c-zhou/oatk)  | `"auto"` |

### Contamination Screening

| Parameter | Description | Example |
| --- | --- | --- |
| `taxid`          | NCBI Taxonomy ID for the target organism. Used by FCS-GX screening and organelle GenBank source `db_xref`. Legacy `fcs_gx_taxid` is still accepted as a fallback. [NCBI Taxonomy Tree](https://www.ncbi.nlm.nih.gov/datasets/taxonomy/tree/) | `"122299"` for *Dioncophyllum thollonii* |

### Optional Haplotig Removal with purge_dups

[purge_dups](https://github.com/dfguan/purge_dups) removes residual haplotigs after FCS cleanup and before LongStitch and YaHS. Each entry in `selected_assemblies` is processed independently.

| Parameter | Description | Example |
| --- | --- | --- |
| `purge_dups_enabled` | Optional: Enable haplotig removal before LongStitch and YaHS. Disabled by default. `{true, false}` | `false` |
| `purge_dups_cutoffs` | Use `"auto"` to infer depth cutoffs with `calcuts` for each assembly, or set `[low, mid, high]` integers with `0 <= low < mid < high <= 499`. Manual values apply to all selected assemblies. | `"auto"` |

With `purge_dups_enabled: true`, `purge_dups_all` runs haplotig removal and QC before LongStitch and YaHS. Compare the QC results in `results/fcs/` and `results/purge_dups/` to assess the effect of purging. When disabled, this target runs through FCS cleanup and its associated QC, and subsequent assembly steps start from the FCS-cleaned assembly.

### LongStitch Misassembly Correction and Scaffolding

| Parameter | Description | Example |
| --- | --- | --- |
| `longstitch_enabled` | Run LongStitch after FCS cleanup and optional purge_dups, before YaHS and downstream analysis. LongStitch uses the curated HiFi reads. The genome size passed as `G` comes from the actual input assembly's SeqKit `sum_len`. Set to `false` to skip. `{true, false}` | `true` |

### YaHS Scaffolding

| Parameter | Description | Example |
| --- | --- | --- |
| `yahs_restriction_enzymes` | Optional: Restriction enzyme motif(s) passed to YaHS with `-e` during Hi-C scaffolding after FCS cleanup, optional purge_dups, and optional LongStitch correction. Set to `null` to use YaHS defaults. This parameter is used only when both `hic_reads_r1` and `hic_reads_r2` are set. [See YaHS docs](https://github.com/c-zhou/yahs) | `"GATC"` |

### Quality Assessment

The workflow retains QC results for the pre-rename assembly stages. It also runs SeqKit statistics, sequence-length and GC-content plots, BUSCO, Merqury, a self-dotplot, TIDK, and a fresh HiFi read-depth analysis on the length-sorted assembly under `results/renamed/`. HiFi reads are mapped again so the depth table uses the renamed sequence IDs.

| Parameter | Description | Example |
| --- | --- | --- |
| `oma_release` | OMA Browser release for the OMAmer LUCA database. Each release has a separate cache. | [May2026](https://doi.org/10.5281/zenodo.20814376) |
| `busco_lineage_dataset` | BUSCO lineage dataset for genome completeness assessment. [Lineage list](https://busco-data.ezlab.org/v5/data/lineages/) | `"embryophyta_odb12"`                      |
| `tidk_clade`            | Clade for [tidk find](https://github.com/tolkit/telomeric-identifier). [Lineage list](https://github.com/tolkit/telomeric-identifier?tab=readme-ov-file#find) | `"Caryophyllales"`|
| `tidk_telomeric_repeat_unit` | A telomeric repeat unit for [tidk search](https://github.com/tolkit/telomeric-identifier). [A Telomeric Repeat Database](https://github.com/tolkit/a-telomeric-repeat-database) | `"AAACCCT"`|

### Softmasking

| Parameter | Description | Example |
| --- | --- | --- |
| `dfam_version`          | Supported Dfam release for the FamDB 3 consensus layout. | `"4.0"` |
| `dfam_lineage_name`     | Name of the Dfam lineage to use.                             | `"Viridiplantae"`                          |

Repeat analysis uses `dfam/tetools:2.00`, which includes RepeatModeler 2.0.9, RepeatMasker 4.2.4, FamDB 3.0.0, and RMBlast 2.17.1. Allocate at least four cores for masking; each RepeatMasker RMBlast batch uses four threads. See the [TE Tools release](https://github.com/Dfam-consortium/TETools).

The workflow downloads the Dfam 4.0 root and all curated and uncurated consensus components, verifies their MD5 checksums, and exports sequences for `dfam_lineage_name` and its ancestors and descendants. Allow approximately 4 GB for compressed downloads, plus space for the unpacked database and exported FASTA. See the [Dfam 4.0 FamDB README](https://www.dfam.org/releases/Dfam_4.0/families/FamDB/README.txt).

When updating an existing analysis, remove the unused `dfam_partitions` setting and rerun the repeat-analysis targets to download Dfam 4.0 and rebuild the RepeatModeler database. Dfam 3.9 files are not reused. Regenerate downstream annotations to use the updated masking.

### Gene Prediction

BRAKER4 v1.1.1 runs in ETP mode with the RepeatMasker soft-masked genome, RNA-seq evidence (fastp-filtered local libraries or VARUS sampling), and OrthoDB proteins. Set `busco_lineage_dataset` to an **odb12** lineage, which is also used by compleasm.

The runner prepares a private Compleasm cache for the selected fixed lineage
and verifies it against the BUSCO dataset. When Compleasm candidate comparison
is enabled, gene model export requires BRAKER4's successful rescue status, all
three candidate comparisons and the final protein assessment.

When upgrading from a beta release, rerun `gene_prediction_all` with the default
rerun triggers. The corrected RNA-seq hints require fresh ETP predictions.

| Parameter | Description | Example |
| --- | --- | --- |
| `braker4_rnaseq_source` | Nuclear annotation RNA-seq source: `local` (default) uses the local fastp-filtered pairs; `varus` samples public SRA RNA-seq. VARUS requires a binomial scientific name in `organism_name` (e.g. `Arabidopsis_thaliana`, without cultivar or accession suffixes), network access on the compute node, and suitable public reads. No automatic fallback between modes. | `"varus"` |
| `orthodb_version`       | Version of the OrthoDB database (used by BRAKER4). [ProtHint instructions](https://github.com/gatech-genemark/ProtHint#protein-database-preparation) | `"12"`                                     |
| `orthodb_lineage`       | OrthoDB lineage dataset to use. [Lineage list](https://bioinf.uni-greifswald.de/bioinf/partitioned_odb12/) | `"Viridiplantae"`                          |
| `orthodb_md5sum`        | MD5 checksum of the OrthoDB database. [Checksums](https://bioinf.uni-greifswald.de/bioinf/partitioned_odb12/) | `"34c1f027a1a7b10f225b69fbd5500587"`       |

BRAKER4 requires Conda and Apptainer on the host; enable both with `--sdm conda apptainer`. Input and working paths must not contain spaces or shell metacharacters. Use an `organism_name` that starts with a letter and contains only letters, digits, and underscores.

CPU and memory requirements are set in `rule braker4` in [`workflow/rules/gene_prediction.smk`](../workflow/rules/gene_prediction.smk): `threads: 48` and `resources: mem_mb=120000`. Snakemake caps threads to the allocated cores. For concurrent assemblies, pass a total `--resources mem_mb=...` budget to the workflow. Advanced annotation settings are in [`workflow/config/braker4.ini`](../workflow/config/braker4.ini).

When migrating from BRAKER3, archive previous QC and release files if needed; downstream output paths are shared. Existing `results/braker3/` files are not reused. Check `gene_prediction_all` with `--dry-run` and the default rerun triggers so changes to inputs and code are detected. Use a new `genome_version` for a new release.

### Visualization

| Parameter | Description | Example |
| --- | --- | --- |
| `min_long_contig_length` | Minimum contig length (bp) included in Circos, DNA self-dotplots, and gene-synteny plots (display only). | `1_000_000` |
| `self_dotplot_min_alignment_length` | Minimum span on each sequence (bp) for the main DNA self-dotplot. | `50_000` |
| `self_dotplot_additional_alignment_lengths` | Minimum spans on each sequence (bp) for additional DNA-only PDFs. Set to `[]` to generate only the main cutoff. | `[10_000, 25_000]` |
| `circos_plot_tracks`        | Track configuration for the Circos plot | `{id: "gene", label: "Gene model", color: "#4C72B0", window_size: 500_000}`       |
| `circos_plot_x_major_tick_interval` | Major tick interval (in bp) for the x-axis in Circos plots. Major ticks are labeled. | `10_000_000` |
| `circos_plot_x_minor_tick_interval` | Minor tick interval (in bp) for the x-axis in Circos plots. Minor ticks are unlabeled. | `5_000_000` |

Self-dotplots show matching regions within and between contigs, ordered by contig length. Dark gray lines show matches and their slope indicates orientation when resolved at the plotted scale. Dotted lines mark contig boundaries. The light gray solid diagonal marks identical coordinates. The individual PDFs show all contig names on both axes at 7 pt with leaders to their midpoints. Crowded labels move in order and can use two rows or columns. The canvas starts at 180 mm and expands if the labels need more space.

Self-alignments use minimap2 `-DP -k19 -w19 -m200`. Matches are filtered by their span on each sequence. [minimap2 self-homology recipe](https://github.com/lh3/minimap2/blob/v2.30/cookbook.md#hom-map)

By default, `self_dotplot_all` puts the 10, 25, and 50 kb DNA-only plots in one row in a 7.2-inch-wide `_self_dotplot_comparison.pdf` for each selected assembly. Multiple cutoffs use the same axes and run from shortest to longest. Individual PDFs are also available. The 10 and 25 kb plots end in `_self_dotplot_10000bp.pdf` and `_self_dotplot_25000bp.pdf`. The 50 kb plot uses `_self_dotplot.pdf`. Each individual PDF has a matching summary JSON. All PDFs use one minimap2 alignment and one contig-coordinate table.

To redraw the configured DNA plots using an existing FASTA and PAF (replace the example output path):

```bash
snakemake -s workflow/Snakefile --cores 8 \
  --allowed-rules plot_self_dotplot \
  --forcerun plot_self_dotplot \
  -- results/renamed/dotplot/primary/ASSEMBLY_self_dotplot_comparison.pdf
```

Linear plot count labels show each track's input window size. Coverage tracks use the largest window in the input, and telomeric-repeat tracks use the TIDK interval; terminal windows may be shorter.

### Annotation-based Self-synteny

`gene_synteny_all` uses the longest-CDS representative proteins and GFF3 immediately after gene prediction. It does not wait for BUSCO, OMArk, or release formatting. The main workflow includes it in `all` and `annotation_all`; `circos_plot_all` remains independent. Each selected assembly is compared only with itself.

```bash
snakemake --sdm conda apptainer --cores 16 gene_synteny_all
# For an external assembly, set external_assembly in config/config.yml.
```

DIAMOND 2.2.6 (`--ultra-sensitive`, all targets, one HSP per pair) searches all representative proteins. Exact self-gene hits are removed before keeping the best nonself hits per query; the reciprocal union is passed to MCScanX 1.0.0. Identical proteins from different genes are retained. Neither reciprocal-best-hit filtering nor an assumed copy number is imposed. These rules use a pinned host Conda environment, including when the rest of the workflow runs in Apptainer; no separate BLAST+ or JCVI installation is used.

The stage uses internal settings: DIAMOND E-value <= 1e-10, minimum HSP coordinate span / protein length of 30% on both proteins, and the best 20 nonself targets per query before reciprocal union. These settings are not exposed in config; their values are recorded in `diamond/search.json` and `blocks/summary.json`.

MCScanX uses its native defaults: minimum anchor setting 5, maximum gaps 25, block E-value 1e-5, and overlap window 5. These are not exposed in config. The nonself top-N filter limits large gene-family hit sets before block detection; MCScanX documentation recommends restricting homology candidates. The pipeline retains 20 per query to keep a broader set of possible duplicated counterparts, but this is not a ploidy setting.

The two PDFs show the same unique anchor pairs twice, mirrored across the diagonal. All anchor points are black, with no legend; block orientation remains available in the normalized TSV files. Gene-order axes give all representative genes equal spacing; Mb axes use gene midpoints and actual contig lengths. Both order contigs by decreasing DNA length and preserve their names with the existing label layout. A contig with no representative genes occupies one empty slot in gene-order coordinates. `min_long_contig_length` filters only the displayed contigs; `self_dotplot_min_alignment_length` does not apply. No detected blocks is a valid result with an explanatory plot. Block coverage is not nucleotide alignment coverage or an automatic ploidy estimate.

Outputs are under `results/gene_synteny/<selected_assembly>/<assembly_name>/`: original DIAMOND hits, MCScanX input and `.collinearity`, normalized `genes.tsv`, `anchors.tsv`, `blocks.tsv`, standard 10-column `anchors.bedpe`, summary/provenance JSON, and `plots/gene_order.pdf` plus `plots/mb.pdf`. Normalized coordinates are zero-based, half-open; original MCScanX coordinates are one-based, inclusive. BEDPE strand columns describe individual gene strands; block orientation is in the normalized TSV. The summary counts blocks, unique anchor pairs, and genes participating in blocks. Safe internal tool IDs map back to original gene/protein/contig IDs in `prepared/genes.tsv`.

With both haplotypes selected, run `haplotype_comparison` separately for a hap2-to-hap1 PAF and cross-haplotype synteny tables in `results/haplotype_comparison/`. Sequence pairs are ranked by anchor count.

### Organelle Annotation

| Parameter | Description | Example |
| --- | --- | --- |
| `curated_annotations` | Optional GenBank overrides outside `results/` for validation, QC, maps and release. Keep the original sequence and IDs. | `{chloroplast: "curated/chloroplast.gbk"}` |
| `organelle_annotation` | Annotation tools for Oatk-assembled organelle genomes. Mitochondrion: `{"pmga", null}`. Chloroplast: `{"pga_v2", null}`. Omitted keys, per-organelle `null`, or top-level `organelle_annotation: null` skip annotation. Legacy keys `mito` and `pltd` are still accepted. Oatk organelle FASTA record IDs are prefixed before annotation/submission (`mt_` for mitochondrion, `cp_` for chloroplast) so GenBank LOCUS names and submission FASTA headers stay unique and consistent. For PMGA/PGA, circular single-record inputs are first annotated once to choose an internal feature-free origin, then rotated before final annotation so origin-spanning genes are less likely to be missed; the rotated annotation FASTA is used for RNA-editing evidence mapping and submission. PMGA/PGA GenBank outputs are then post-curated with RNA-seq and HiFi evidence to add CDS `/translation` and accepted `/exception="RNA editing"` qualifiers. Normal RNA-editing calls use accept thresholds of RNA depth >= 10, edited reads >= 3, edit fraction >= 0.10, base quality >= 30, mapping quality >= 30, DNA/HiFi depth >= 10, and DNA/HiFi alternate fraction <= 0.10; CDS-essential rescue sites that restore a valid start codon, terminal stop codon, or premature-stop rescue may use a separate one-read rescue threshold with DNA/HiFi alternate fraction <= 0.10. Sites with DNA/HiFi alternate support above the threshold are retained as `likely_genomic_variant` evidence and summarized for genome sequence or variant review. PMGA and PGA v2.0 are downloaded automatically only when selected. | `{mitochondrion: "pmga", chloroplast: "pga_v2"}` |
| `organelle_reference_cds_qc` | Optional reference CDS/protein QC for PMGA/PGA annotations. Set an organelle `reference_dir` to `null` to skip reference QC, reference product fill, and reference-inferred RNA-editing rescue for that organelle. When `reference_dir` is set, the pipeline emits pre/post RNA-editing QC tables, fills empty CDS `/product` qualifiers from high-confidence same-gene reference CDS/protein matches, and conservatively tries closely related reference CDS/protein evidence for residual invalid CDS after RNA-seq curation. Reference-inferred rescue is applied only when a C-to-U site directly rescues complete-CDS validation and the edited protein matches the best same-gene/product reference; it does not require HiFi/DNA support. `fix_hifi_frameshifts: true` is allowed only for chloroplast/PGA and may correct well-supported HiFi read-supported frameshift indels before rerunning PGA. `fix_feature_boundaries: true` is also chloroplast/PGA-only and may correct conservative reference-guided CDS/exon feature boundaries for strongly short PGA v2 CDS annotations without changing the chloroplast sequence; it defaults to `true` for chloroplast/PGA and candidate JSON is emitted even when automatic application is disabled. Chloroplast/PGA requires a reference directory because PGA v2 itself is reference-based. | `{chloroplast: {reference_dir: "plastid_reference", fix_hifi_frameshifts: false, fix_feature_boundaries: true}, mitochondrion: {reference_dir: null}}` |

For PMGA/mitochondrion, CDS `/translation` qualifiers are regenerated with the
pipeline's final translation table. If residual validation failures are limited
to an undetermined terminal start and/or stop, the curation step marks the CDS
location with `<` and/or `>`, refreshes the corresponding note, and emits
`/translation`; other residual validation failures remain untranslated for
manual review.

#### Choosing Organelle Reference CDS QC References

When `organelle_annotation.chloroplast` is set to `pga_v2`, place one or a few plastid GenBank files (`.gb`, `.gbk`, or `.gbff`) in `organelle_reference_cds_qc.chloroplast.reference_dir`. PGA v2 uses these annotated references to transfer chloroplast/plastid gene annotations, so the reference choice can affect annotation completeness and naming. The same references are also used for chloroplast CDS/protein QC and reference-inferred RNA-editing rescue.

For PMGA/mitochondrion, `organelle_reference_cds_qc.mitochondrion.reference_dir` is optional. If provided, place one or a few mitochondrial GenBank files (`.gb`, `.gbk`, or `.gbff`) in that directory. Those references are used for mitochondrial CDS/protein QC and reference-inferred RNA-editing rescue. Applied reference-inferred sites are recorded separately from RNA-seq-supported calls in the RNA-editing evidence sidecars and GenBank `/inference` qualifiers.

Useful NCBI Nucleotide searches for chloroplast/plastid references:

```text
"<Species name>"[Organism] AND chloroplast[Title] AND "complete genome"[Title]
<Genus name>[Organism] AND chloroplast[Title] AND "complete genome"[Title]
<Family name>[Organism] AND chloroplast[Title] AND "complete genome"[Title]
```

Useful NCBI Nucleotide searches for mitochondrial references:

```text
"<Species name>"[Organism] AND mitochondrion[Title] AND "complete genome"[Title]
<Genus name>[Organism] AND mitochondrion[Title] AND "complete genome"[Title]
<Family name>[Organism] AND mitochondrion[Title] AND "complete genome"[Title]
```

Prefer complete organelle GenBank records from the same species, genus, or family when available.

NCBI GenBank download examples:

```bash
mkdir -p plastid_reference
mkdir -p mitochondrial_reference

PLASTID_ACCESSION="NC_041245.1"
MITOCHONDRION_ACCESSION="<mitochondrion accession>"

curl -L "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=${PLASTID_ACCESSION}&rettype=gb&retmode=text" \
  -o "plastid_reference/${PLASTID_ACCESSION}.gbk"

curl -L "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=${MITOCHONDRION_ACCESSION}&rettype=gb&retmode=text" \
  -o "mitochondrial_reference/${MITOCHONDRION_ACCESSION}.gbk"
```
