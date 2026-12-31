# Output Directory Structure

This page describes the directory structure of `results/` produced by the workflow.

The exact set of directories depends on the target you run and on the configuration in `config/config.yml`.

## Conventions

| Placeholder | Meaning |
| --- | --- |
| `{selected_assembly}` | One of the assemblies listed in `selected_assemblies` in `config/config.yml`: `primary`, `hap1`, or `hap2`. |
| `{organism_name}` | The value of `organism_name` in `config/config.yml`. |
| `{genome_version}` | The value of `genome_version` in `config/config.yml`, such as `v1.0`. |
| `{organelle}` | One of the organelle types selected by `oatk_organelle`: `mitochondrion` or `chloroplast`. |

- `results/release/{genome_version}/nuclear/{selected_assembly}/` is created for assemblies listed in `selected_assemblies`.
- `results/release/{genome_version}/organelle/` depends on `oatk_organelle` and `organelle_annotation`; genome FASTA files are populated from Oatk outputs, and annotation files are populated only for organelles with configured annotation tools.
- `results/ont_reads/` is created only when `ont_reads` is set.
- `results/hic_reads/`, `results/yahs/`, and `results/juicebox/` are created only when both `hic_reads_r1` and `hic_reads_r2` are set.
- Organellar outputs in `results/oatk/` depend on `oatk_organelle` (`["mitochondrion"]`, `["chloroplast"]`, or `["mitochondrion", "chloroplast"]`). Raw Oatk files still use Oatk's native `mito` and `pltd` suffixes.
- Track-specific subdirectories in `results/circos_plot/` depend on `circos_plot_tracks`.

## Downstream Assembly Used by Later Steps

RepeatModeler, RepeatMasker, BRAKER4, release formatting, and Circos/linear plots use the following assembly for each entry in `selected_assemblies`:

- The full workflow stages the final assembly in `results/renamed/assembly/{selected_assembly}/{organism_name}.fa` after sorting and renaming sequences by length.
- Its source is YaHS when Hi-C reads are configured, otherwise LongStitch when enabled, otherwise the purge_dups assembly when purging is enabled, otherwise FCS.
- With `external_assembly` set in the main workflow (or the compatibility `workflow/Snakefile.annotation`), the downstream assembly is the staged external input at `results/external/assembly/{selected_assembly}/{organism_name}.fa`.

## `results/braker4/`

BRAKER4 working directories for the RepeatMasker soft-masked downstream assemblies.

- `{selected_assembly}/{organism_name}/`
  Tracked outputs are the validated, decompressed `braker.gff3`, `braker.gtf`, `braker.codingseq`, `braker.aa`, and provenance record `run.json`.
- `{selected_assembly}/{organism_name}/work/{run_id}/`
  Persistent child Snakemake working directory, including `samples.csv`, `config.ini`, `inputs.json`, `.snakemake/`, `augustus_config/`, logs, and benchmarks. Identical inputs and settings reuse this directory after a failure; changed inputs or annotation settings create another run ID.
- `{selected_assembly}/{organism_name}/work/{run_id}/output/{sample_name}/results/`
  Native BRAKER4 compressed gene models, UTR GTF, evidence support, software versions, compleasm assessments, and `braker_report.html` with tool citations when generated. In VARUS mode, this also contains `varus_runlist.tsv` and `varus_stats.txt`. See `run.json` for the RNA-seq source or query and the `results` path. The internal sample name includes the selected assembly label.
- `{selected_assembly}/{organism_name}/work/{run_id}/output/{sample_name}/varus/`
  In VARUS mode, pyVARUS retains the sorted BAM, CSI index, sampling statistics and provenance files.

Rerun the workflow after a failure to reuse completed steps. Keep the working directories, including VARUS data when used, to preserve restart state. Logs are written to `logs/braker4_*.out` and `logs/braker4_*.err`.

## `results/circos_plot/`

Files used to build the final Circos and linear plots from long contigs of the downstream assembly. The `plots_all` target requests only these plots and their track dependencies; external GFF3/RepeatMasker inputs can be supplied without copying them into `results/`.

- `results/circos_plot/{selected_assembly}/`
  Final plot PDFs and the long-contig length table.
- `results/circos_plot/gene/{selected_assembly}/`
  BED files and window-based gene coverage tables.
  Created when the `gene` track is enabled.
- `results/circos_plot/repeatmasker_repeat/{selected_assembly}/{repeat_class}/`
  BED files and window-based repeat coverage tables for enabled repeat classes such as `LTR`, `Copia`, `Gypsy`, `LINE`, `SINE`, `DNA_transposon`, and `satellite`.
- `results/circos_plot/tidk_repeat/{selected_assembly}/`
  Window-based telomeric repeat counts from `tidk search`.
  Created when the `tidk` track is enabled.

## `results/downloads/`

Downloaded reference datasets, wrapper scripts, and helper files.

- `braker4/v1.1.1/`
  SHA256-verified source archive, extracted `source/`, and source `manifest.json`.
- `braker4/containers/`
  Shared Apptainer image cache for the child annotation workflows.
- `busco_downloads/`
  BUSCO lineage datasets used for genome and protein assessments.
- `dfam/4.0/`
  Compressed Dfam root and consensus components with their MD5 checksums, unpacked into `results/repeatmasker/dfam/4.0/famdb/`.
- `fcs/`
  NCBI FCS wrapper scripts, Singularity images, the FCS-GX database (`gxdb/`), and the `.gxdb_checked/` validation directory.
- `oatkdb/`
  Oatk HMM profile database files for the configured lineage and organelle type(s).
- `omamer/{oma_release}/`
  The OMAmer database (`LUCA.h5`) used by OMArk.
- `orthodb/`
  OrthoDB protein dataset used by BRAKER4.
- `pmga/`
  Pinned PMGA Figshare archive, extracted PMGA bundle, and download manifest when PMGA is selected for mitochondrial annotation.
- `pga_v2/`
  Pinned PGA v2.0 script downloaded from the configured PlastidHub commit, plus a checksum manifest.
- `tidk/`
  The `tidk` database CSV.

## `results/fcs/`

Assemblies after NCBI FCS processing, plus associated QC outputs.

- `assembly/{selected_assembly}/`
  Final FCS-cleaned assembly copied from `fcs_gx_clean/*.clean.fa`.
- `assembly_long_contigs/{selected_assembly}/`
  Long contigs extracted from the FCS-cleaned assembly.
  Used for stage-specific QC before optional purge_dups, LongStitch, YaHS, and final renaming.
- `busco_genome/{selected_assembly}/`
  BUSCO results for the FCS-cleaned assembly.
- `dotplot/{selected_assembly}/`
  Self-dotplot PDF, mapping PAF, contig-coordinate TSV, and filtering summary JSON. See [plot settings](../config/README.md#visualization).
- `depth/{selected_assembly}/`
  Per-contig depth plots and tables.
  Depth is derived from HiFi read mappings to the Hifiasm assembly and then restricted to contigs present in the FCS-cleaned assembly.
- `fcs_adaptor_screen/{selected_assembly}/`
  FCS-adaptor screening outputs, including reports, logs, JSONL files, YAML arguments, and `cleaned_sequences/`.
- `fcs_adaptor_clean/{selected_assembly}/`
  Assemblies split into cleaned and contaminant FASTA files after adaptor/vector cleaning.
- `fcs_gx_screen/{selected_assembly}/`
  FCS-GX screening reports and taxonomy reports.
- `fcs_gx_clean/{selected_assembly}/`
  Assemblies split into cleaned and contaminant FASTA files after FCS-GX cleaning.
- `gc_content/{selected_assembly}/`
  GC-content tables and plots.
- `length/{selected_assembly}/`
  Contig-length tables and plots.
- `merqury/{selected_assembly}/`
  Merqury QV results.
- `seqkit/{selected_assembly}/`
  SeqKit statistics and exported contig-name lists.
- `tidk/{selected_assembly}/`
  `tidk find`, `tidk explore`, and `tidk search` outputs and plots.

## `results/longstitch/`

Created when `longstitch_enabled` is `true`, which is the default.

- `assembly/{selected_assembly}/`
  Assembly corrected and scaffolded by LongStitch.
- `assembly_long_contigs/{selected_assembly}/`
  Long contigs extracted from the LongStitch assemblies.
- `dotplot/{selected_assembly}/`
  Self-dotplot PDF, mapping PAF, contig-coordinate TSV, and filtering summary JSON. See [plot settings](../config/README.md#visualization).
- `run/{selected_assembly}/`
  LongStitch working directories containing symlinks to the FCS-cleaned or purge_dups assembly and curated HiFi reads, plus LongStitch intermediate outputs.

## `results/external/`

Created when `external_assembly` is set.

- `assembly/{selected_assembly}/`
  External input assembly copied from `external_assembly` in `config/config.yml`.
- `assembly_long_contigs/{selected_assembly}/`
  Long contigs extracted from the staged external assembly for Circos and linear plots.

## `results/hic_reads/`

Created only when Hi-C reads are configured.

- `merged/`
  Merged Hi-C FASTQ files for read 1 and read 2.

## `results/hifi_reads/`

HiFi read preprocessing, k-mer analyses, meryl database construction, and read mapping back to the Hifiasm assemblies.

- `raw_reads/`
  FASTQ files converted from the input HiFi BAM files.
- `fastplong/`
  Filtered HiFi reads and per-sample fastplong reports.
- `merged/`
  The merged HiFi FASTQ used in downstream analyses.
- `smudgeplot/`
  FastK outputs and Smudgeplot results.
- `genomescope2/`
  Jellyfish count/histogram files and GenomeScope 2.0 reports and plots.
- `meryl/`
  Meryl databases used by Merqury.
- `map_to_assembly/{selected_assembly}/`
  BAM, BAI, and coverage summary TSV files from mapping merged HiFi reads to Hifiasm assemblies.

## `results/hifiasm/`

Raw Hifiasm outputs, selected assemblies, organelle-screening results, and QC summaries.

- `hifiasm/`
  Raw Hifiasm GFA outputs.
  Without Hi-C input, the primary files are named like `*.asm.bp.*`.
  With Hi-C input, the primary files are named like `*.asm.hic.*`.
- `assembly/{selected_assembly}/`
  FASTA files converted from the selected Hifiasm GFA outputs.
- `assembly_long_contigs/{selected_assembly}/`
  Long contigs extracted from the selected Hifiasm assemblies.
- `busco_genome/{selected_assembly}/`
  BUSCO results for the selected Hifiasm assemblies.
- `dotplot/{selected_assembly}/`
  Self-dotplot PDF, mapping PAF, contig-coordinate TSV, and filtering summary JSON. See [plot settings](../config/README.md#visualization).
- `depth/{selected_assembly}/`
  Per-contig depth plots and tables.
- `gc_content/{selected_assembly}/`
  GC-content tables and plots.
- `length/{selected_assembly}/`
  Contig-length tables and plots.
- `map_to_organelle/minimap2/{selected_assembly}/`
  PAF alignments of Hifiasm contigs against organelle concatemer references.
- `map_to_organelle/{selected_assembly}/`
  Detected organelle-contig lists, summary tables, and diagnostic plots.
- `map_to_organelle/organelle_contig_depth/{selected_assembly}/`
  Depth plots and tables restricted to the detected organelle contigs.
- `merqury/{selected_assembly}/`
  Merqury QV results.
- `seqkit/{selected_assembly}/`
  SeqKit statistics and exported contig-name lists.
- `tidk/{selected_assembly}/`
  `tidk find`, `tidk explore`, and `tidk search` outputs and plots.

## `results/isoforms/`

Sequence sets copied from BRAKER4 predictions, plus their summary metrics.

- `{selected_assembly}/`
  FASTA files for all predicted CDS, proteins, and transcripts.
- `busco_proteins/{selected_assembly}/`
  BUSCO results for the predicted protein set.
- `seqkit/{selected_assembly}/`
  SeqKit statistics for the predicted protein set.

## `results/juicebox/`

Created only when Hi-C reads are configured.

- `{selected_assembly}/`
  Juicebox-ready files generated from the YaHS scaffolding outputs, including the Hi-C contact map (`*.hic`), assembly annotation file (`*.assembly`), liftover AGP (`*.liftover.agp`), helper AGP (`*.assembly.agp`), link table (`*.txt`), chromosome-size file (`*.chrom.sizes`), and the `juicer pre` log (`*.juicer_pre.log`).
  If the total scaffolded assembly size exceeds 2 Gb, the `*.juicer_pre.log` file also records the Juicebox scale factor that should be set in `Assembly > Set Scale`.

## `results/longest_cds/`

Representative gene models derived from the longest CDS per locus, plus their QC outputs.

CDS records are grouped by their mRNA-to-gene `Parent` relationship in GFF3.
Equal-length isoforms are resolved by their order in the CDS FASTA.

- `{selected_assembly}/`
  FASTA files for representative CDS, proteins, and transcripts, plus the filtered representative GFF3 file.
- `busco_proteins/{selected_assembly}/`
  BUSCO results for the representative protein set.
- `omark/{selected_assembly}/`
  OMAmer search output (`*.omamer`) and the OMArk result directory (`*_omark/`).
- `seqkit/{selected_assembly}/`
  SeqKit statistics for the representative protein set.

## `results/gene_synteny/`

Annotation-based self-synteny, separately for each `{selected_assembly}/{assembly_name}/`.

- `prepared/`: representative `proteins.fa`, normalized `genes.tsv` with original IDs and zero-based half-open gene coordinates, MCScanX `data.gff`, and input/contig metadata.
- `diamond/`: raw 14-column `hits.tsv` (BLAST m8 fields plus query/subject lengths) and search command/version metadata.
- `blocks/`: filtered `data.blast`, original `data.gff`/`data.collinearity`, normalized `anchors.tsv`/`blocks.tsv`, 10-column `anchors.bedpe` (gene strands), and `summary.json` with parameters and analysis counts.
- `plots/`: `gene_order.pdf` and `mb.pdf` show the same anchors in gene-rank and physical coordinates; `contigs.tsv` and `plot.json` record display filtering and plotted counts.

No-block results retain headers and explanatory PDFs. Contig-length filtering affects only plots; analysis uses all representative genes.

## DNA self-dotplots

For the final native assembly or a staged external assembly, see `results/{renamed|external}/dotplot/{selected_assembly}/`.

- `{assembly_name}_self_dotplot_comparison.pdf` shows the 10, 25, and 50 kb cutoffs side by side by default.
- `{assembly_name}_self_dotplot_{10000bp|25000bp}.pdf` and `{assembly_name}_self_dotplot.pdf` show the individual cutoffs.
- The PAF and contig-coordinate table are shared by the plots. Each individual PDF has a matching summary JSON.

## `results/oatk/`

Organelle assembly outputs generated from HiFi reads.

- `oatk/`
  Raw Oatk outputs.
  Depending on `oatk_organelle`, this directory can include mitochondrial and/or chloroplast/plastid GFA files, BED files, and contig FASTA files. Oatk writes these raw files with its native `mito` and `pltd` suffixes. Oatk annotation files are not used directly by the release path.
- `auto/`
  Resolved `oatk_minimum_kmer_coverage` values and JSON metadata. When `oatk_minimum_kmer_coverage` is set to `"auto"`, the metadata records the inferred nuclear HiFi read coverage and fixed multiplier used to choose the Oatk `-c` value.
- `concatemer/`
  Concatenated organelle references.
  `*.concatemer.all.fa` is always produced; organelle-specific `*.concatemer.mitochondrion.fa` and/or `*.concatemer.chloroplast.fa` are produced when applicable.
- `seqkit/`
  Organelle-specific SeqKit statistics for mitochondrial and/or plastid contig FASTA files.

## `results/organelle_annotation/`

Annotations and visualizations generated for Oatk-assembled organelle genomes. These directories are created only for organelles with a non-null tool in `organelle_annotation`. `organelle_annotation_all` produces the GenBank, manifest, supported-tool `post_curation.md`, pyCirclize PDF, gbdraw PDF, and release-staged organelle files. After manually curating the GenBank files, rerun `organelle_annotation_all` with `--rerun-triggers mtime` to refresh downstream maps and release files from the edited annotations.

Each annotated organelle also has `*.feature_inventory.tsv`, `*.duplicate_features.tsv`,
and `*.feature_inventory.json`, recalculated from the final GenBank after manual edits.
The inventory counts CDS/tRNA/rRNA loci, including annotated pseudogenes, without counting
parent genes or exon rows again. Exact duplicate features are reported separately and do not
inflate copy counts; copies at different locations or on different contigs remain distinct.
Shared exons of trans-spliced genes are not duplicates. Reference files come from
`organelle_reference_cds_qc.<organelle>.reference_dir`; each file represents one genome,
combining its contigs. Missing candidates include genes present in any reference, with the
number of supporting references recorded. Copy differences are flagged outside the observed
reference count range. Target-only genes are informational. Without references, presence/copy
comparisons are marked unevaluated and duplicate checks still run. Reports never edit GenBank
or turn biological review candidates into workflow failures.

`*.validation.json` summarizes FASTA/GenBank sequence and record-ID consistency, feature
location bounds, and reconstructed CDS translations; `*.validation.tsv` lists issues.
Translation checks use `codon_start`, `transl_table`, partial ends, `transl_except`, and
matching accepted RNA-editing decisions (record/gene/location, independent of feature index).
RNA-editing summaries distinguish `accepted_sites` from `applied_sites`; `unapplied_sites`
and per-site `applied` flags retain accepted candidates whose CDS translation was not
updated. These candidates generate review warnings and no new editing-site features.
Pseudogene CDS translations are skipped. Exceptions without reconstructable evidence are
marked for review rather than passed. Reports are read-only and refresh after GenBank edits.
Release staging rejects validation errors or reports whose inputs have changed; review
warnings remain visible without blocking curation. These checks do not assess gene completeness
or flag contigs based on annotation counts.

- `mitochondrion/pmga/{organism_name}/`
  PMGA annotation outputs for mitochondrial genomes, including the raw PMGA output directory, the FASTA actually used for final annotation (`*.mitochondrion.ctg.annotation.fasta`), a canonical GenBank file (`*.mitochondrion.gbk`), pyCirclize and gbdraw circular maps (`*.mitochondrion.pycirclize.pdf`, `*.mitochondrion.gbdraw.pdf`), a JSON manifest (`*.mitochondrion.manifest.json`), and a regenerated `post_curation.md` template that records automatic source/taxon/LOCUS metadata post-curation and provides space for user-written manual curation notes after the workflow run. Circular records are preliminarily annotated once to choose a non-origin internal feature-free gap and are rotated before final annotation when a suitable gap is found. When the mitochondrial input FASTA contains multiple records, PMGA is run separately for each record to avoid PMGA's built-in contig concatenation behavior; the curated record-level GenBank outputs are then concatenated into the canonical multi-record `*.mitochondrion.gbk`. The manifest records the per-record PMGA output directories. The canonical GenBank file is trimmed to `LOCUS`, `FEATURES`, and `ORIGIN` sections. GenBank `LOCUS` topology is corrected from the input FASTA `circular=true/false` flag after PMGA finishes. PMGA-derived `/exception="trans-splicing"` CDS qualifiers are normalized to DDBJ-style `/trans_splicing` qualifiers and recorded in `post_curation.md`.

  For multi-record GenBank inputs, gbdraw writes the first record to the canonical `*.gbdraw.pdf` and additional records to sibling files named like `*.gbdraw.record02_<record>.pdf`.
  Each PMGA invocation retains `pmga.execution.log` in its raw output directory.
  Internal Python exceptions, invalid GenBank record structure, or ID/sequence
  mismatches stop annotation before the selected output is copied for curation.
- `chloroplast/pga_v2/{organism_name}/`
  PGA v2.0 annotation outputs for chloroplast genomes, including the raw PGA work directory, the FASTA actually used for final annotation (`*.chloroplast.ctg.annotation.fasta`), a canonical GenBank file (`*.chloroplast.gbk`), pyCirclize and gbdraw circular maps (`*.chloroplast.pycirclize.pdf`, `*.chloroplast.gbdraw.pdf`), a JSON manifest (`*.chloroplast.manifest.json`), and a regenerated `post_curation.md` template that records automatic source/taxon/LOCUS metadata post-curation and provides space for user-written manual curation notes after the workflow run. Circular single-record inputs are preliminarily annotated once to choose a non-origin internal feature-free gap and are rotated before final annotation when a suitable gap is found. The canonical GenBank file is trimmed to `LOCUS`, `FEATURES`, and `ORIGIN` sections. GenBank `LOCUS` topology is corrected from the input FASTA `circular=true/false` flag after PGA v2.0 finishes.

## `results/ont_reads/`

Created only when `ont_reads` is set.

- `fastplong/`
  Filtered ONT reads and fastplong reports.

## `results/organelle_removal/`

Assemblies after removing organelle contigs from the selected Hifiasm assemblies, plus associated QC outputs.

- `assembly/{selected_assembly}/`
  Assemblies after organelle-contig removal.
- `assembly_long_contigs/{selected_assembly}/`
  Long contigs extracted from the organelle-removed assemblies.
- `busco_genome/{selected_assembly}/`
  BUSCO results.
- `dotplot/{selected_assembly}/`
  Self-dotplot PDF, mapping PAF, contig-coordinate TSV, and filtering summary JSON. See [plot settings](../config/README.md#visualization).
- `depth/{selected_assembly}/`
  Per-contig depth plots and tables.
- `gc_content/{selected_assembly}/`
  GC-content tables and plots.
- `length/{selected_assembly}/`
  Contig-length tables and plots.
- `merqury/{selected_assembly}/`
  Merqury QV results.
- `seqkit/{selected_assembly}/`
  SeqKit statistics and exported contig-name lists.
- `tidk/{selected_assembly}/`
  `tidk find`, `tidk explore`, and `tidk search` outputs and plots.

## `results/purge_dups/`

Assemblies after haplotig removal, plus associated QC outputs. Created when `purge_dups_enabled` is `true`.

- `assembly/{selected_assembly}/`
  Purged FASTA used by subsequent assembly steps.
- `assembly_long_contigs/{selected_assembly}/`
  Long contigs extracted from the purged assembly for self-alignment dot plots.
- `bed/{selected_assembly}/`
  Raw classifications (`*.raw.bed`) and filtered `HAPLOTIG`/`OVLP` calls (`*.haplotypic.bed`) used for sequence extraction. These calls do not give the exact removed coordinates because internal overlaps are retained.
- `coverage/{selected_assembly}/{organism_name}/`
  HiFi read alignments, `PB.stat`, and `PB.base.cov` used for purging.
- `cutoffs/{selected_assembly}/`
  Six resolved depth cutoffs and JSON metadata recording automatic or manual mode and inference warnings.
- `removed/{selected_assembly}/`
  Excluded sequences in FASTA format. The file is empty when no sequences are removed.
- `self_alignment/{selected_assembly}/`
  Split FASTA and compressed self-alignment PAF for all contigs.
- `busco_genome/{selected_assembly}/`, `dotplot/{selected_assembly}/`, `gc_content/{selected_assembly}/`, `length/{selected_assembly}/`, `merqury/{selected_assembly}/`, `seqkit/{selected_assembly}/`
  QC outputs for the purged assembly, including Merqury spectra-cn plots. Self-alignment dot plots use `min_long_contig_length`.

## `results/repeatmasker/`

RepeatMasker inputs and outputs for the downstream assemblies.

- `dfam/4.0/famdb/`
  Unpacked Dfam root and all curated/uncurated consensus components (four `.h5` files).
- `dfam/4.0/`
  `dfam_info.txt` and the lineage-specific repeat FASTA exported from Dfam.
- `library/{selected_assembly}/`
  Merged repeat library combining RepeatModeler and Dfam sequences.
- `{selected_assembly}/`
  Main tracked outputs are the soft-masked FASTA (`*.fa.masked`) and the cross_match-format annotation table (`*.fa.out.xm`).
  Additional RepeatMasker-generated side files may also appear in this working directory.

## `results/repeatmodeler/`

RepeatModeler database files and de novo repeat-family outputs for the downstream assemblies.

- `database/{selected_assembly}/{organism_name}/`
  BuildDatabase indexes for single-volume or split BLAST databases.
- `{selected_assembly}/`
  RepeatModeler outputs such as `*-families.fa`, `*-families.stk`, and `*-rmod.log`.
  Additional RepeatModeler-generated working files such as `RM_*` directories may also appear here.

## `results/rnaseq_reads/`

RNA-seq preprocessing outputs.

- `fastp/`
  Filtered paired-end RNA-seq FASTQ files and the corresponding fastp HTML/JSON reports.

## `results/provenance/` and `results/qc/`

`input_files.tsv` lists selected files. `run.json` records configuration, image and Git revision when available.

`qc_summary` writes `assembly_summary.tsv` with changes from the preceding stage (`NA` if unmeasured). TIDK counts sequences with hits in one or both end windows, excluding single-window sequences. For read-based assemblies, `busco_by_id.tsv` compares S/D/F/M calls by stage and assembly.

### Citation reports

Successful runs with hooks enabled replace two files in `results/provenance/`. Both cover the selected targets and their dependencies, including reused results.

- `citations.md` lists suggested [tool citations](../CITATIONS.md).
- `software_versions.tsv` groups sources and rules by tool and version. The source distinguishes installed versions, environment pins, container records and configured releases.

The `v0.12.0` image and local Conda environments use the updated pins. The `v0.11.7` image retains its original environments. SRA runs are identified by accession in `varus_runlist.tsv`.

Dry runs, input checks, failed runs and runs with no work leave both files unchanged.

## `results/release/{genome_version}/`

`release_all` and `all` include QC tables, `CITATIONS.md` and `software_versions.tsv` in `SHA256SUMS`. Later plot-only runs leave these files unchanged.

- `nuclear/{selected_assembly}/`
  Genome FASTA, isoform and representative GFF3, CDS, protein and transcript FASTAs, ID mappings and README.
- `organelle/{organelle}/`
  Organelle-specific release files. Each organelle subdirectory contains a gzipped genome FASTA and a generated README describing file provenance. A gzipped GenBank annotation file is included only when `organelle_annotation` configures a non-null annotation tool for that organelle.

## `results/renamed/`

The assembly selected after FCS cleanup, optional purge_dups, and optional LongStitch/YaHS scaffolding is sorted by decreasing sequence length and renamed for downstream analysis. Records are named `scaffold1`, `scaffold2`, and so on when any scaffolding mode was used, or `contig1`, `contig2`, and so on when no scaffolding was used.

- `assembly/{selected_assembly}/`
  Length-sorted, renamed FASTA used by RepeatModeler, RepeatMasker, BRAKER4, plotting, and nuclear release generation.
- `mapping/{selected_assembly}/`
  TSV mapping of original record IDs and headers to renamed sequence IDs, including sequence length, rank, and source assembly stage.
- `read_mapping/{selected_assembly}/`
  BAM, BAI, and `samtools coverage` TSV files from mapping curated HiFi reads directly to the renamed assembly.
- `busco_genome/{selected_assembly}/`, `depth/{selected_assembly}/`, `dotplot/{selected_assembly}/`, `gc_content/{selected_assembly}/`, `length/{selected_assembly}/`, `merqury/{selected_assembly}/`, `seqkit/{selected_assembly}/`, `tidk/{selected_assembly}/`
  QC outputs calculated from the renamed assembly.

## `results/yahs/`

Created only when Hi-C reads are configured.

- `input/{selected_assembly}/`
  Input assemblies from LongStitch when enabled, otherwise purge_dups when enabled, otherwise FCS, together with `samtools faidx` and `bwa-mem2` index files used for scaffolding.
- `alignment/{selected_assembly}/`
  Deduplicated Hi-C BAM files and BAM indices.
- `assembly/{selected_assembly}/`
  Final scaffolded assemblies produced by YaHS.
  These native YaHS assemblies and their original sequence IDs are retained for consistency with AGP and Juicebox outputs, then used as input to the `results/renamed/` stage.
- `assembly_long_contigs/{selected_assembly}/`
  Long contigs extracted from the YaHS assemblies for downstream plotting.
- `agp/{selected_assembly}/`
  YaHS AGP files.
- `dotplot/{selected_assembly}/`
  Self-dotplot PDF, mapping PAF, contig-coordinate TSV, and filtering summary JSON. See [plot settings](../config/README.md#visualization).
- `bin/{selected_assembly}/`
  YaHS binary output files.
- `run/{selected_assembly}/{organism_name}/`
  YaHS working directory containing raw run outputs copied into the tracked result locations above.
