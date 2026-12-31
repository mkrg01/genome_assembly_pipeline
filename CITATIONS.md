# Tool citations

For your run, see `results/provenance/citations.md` or `CITATIONS.md` in the release directory.
Please cite the tools and data you used, including external sources.

## Read preparation and genome profiling

| Tool or resource | Use | References |
| --- | --- | --- |
| pbtk | PacBio BAM to FASTQ conversion with bam2fastq | [Pacific Biosciences software](https://github.com/PacificBiosciences/pbtk) |
| fastplong | HiFi or ONT read preprocessing | [Chen et al. (2018)](https://doi.org/10.1093/bioinformatics/bty560)<br>[Chen (2023)](https://doi.org/10.1002/imt2.107)<br>[fastplong citation guidance](https://github.com/OpenGene/fastplong#citations) |
| fastp | Local RNA-seq preprocessing | [Chen et al. (2018)](https://doi.org/10.1093/bioinformatics/bty560)<br>[Chen (2023)](https://doi.org/10.1002/imt2.107)<br>[Chen (2025)](https://doi.org/10.1002/imt2.70078) |
| FastK | K-mer counts for Smudgeplot | [Myers (software)](https://github.com/thegenemyers/FASTK) |
| Jellyfish | K-mer counts and histograms | [Marçais & Kingsford (2011)](https://doi.org/10.1093/bioinformatics/btr011) |
| GenomeScope 2.0 | Genome profiling from k-mers | [Ranallo-Benavidez et al. (2020)](https://doi.org/10.1038/s41467-020-14998-3) |
| Smudgeplot | Ploidy estimation from k-mer pairs | [Ranallo-Benavidez et al. (2020)](https://doi.org/10.1038/s41467-020-14998-3) |

## Assembly and refinement

| Tool or resource | Use | References |
| --- | --- | --- |
| hifiasm | Nuclear genome assembly | [Cheng et al. (2021)](https://doi.org/10.1038/s41592-020-01056-5)<br>[Cheng et al. (2022)](https://doi.org/10.1038/s41587-022-01261-x)<br>[Cheng et al. (2024)](https://doi.org/10.1038/s41592-024-02269-8) |
| Oatk | Organelle assembly, including references for contig filtering | [Zhou et al. (2025)](https://doi.org/10.1186/s13059-025-03676-6) |
| FCS-adaptor | Adaptor screening and removal | [NCBI Foreign Contamination Screen](https://github.com/ncbi/fcs) |
| FCS-GX | Cross-species contamination screening and removal | [Astashyn et al. (2024)](https://doi.org/10.1186/s13059-024-03198-7) |
| purge_dups | Haplotig detection and removal | [Guan et al. (2020)](https://doi.org/10.1093/bioinformatics/btaa025) |
| LongStitch | Assembly correction and scaffolding with Tigmint-long and ntLink | [Coombe et al. (2021)](https://doi.org/10.1186/s12859-021-04451-7) |
| YaHS | Hi-C scaffolding or Juicebox input preparation | [Zhou et al. (2023)](https://doi.org/10.1093/bioinformatics/btac808) |

## Repeat and gene annotation

| Tool or resource | Use | References |
| --- | --- | --- |
| RepeatModeler | Repeat database preparation and de novo discovery | [Flynn et al. (2020)](https://doi.org/10.1073/pnas.1921046117) |
| RepeatMasker | Repeat soft-masking | [Smit & Hubley (software)](https://github.com/Dfam-consortium/RepeatMasker/blob/master/CITATION.cff) |
| RMBlast | Repeat searches in RepeatMasker | [RMBlast software](https://repeatmasker.org/rmblast/) |
| BRAKER4 | Nuclear gene prediction. See `braker_report.html` for tool citations. | [BRAKER4 citation guidance](https://github.com/Gaius-Augustus/BRAKER4#citing-braker-and-software-called-by-braker) |
| pyVARUS | Public RNA-seq sampling. Check pyVARUS `CITATIONS.md` if available. | [pyVARUS citations](https://github.com/Gaius-Augustus/pyVARUS/tree/v2.3.0#citation)<br>[Stanke et al. (2019), VARUS](https://doi.org/10.1186/s12859-019-3182-x) |
| PMGA | Mitochondrial annotation | [Li et al. (2025)](https://doi.org/10.1016/j.xplc.2024.101191) |
| PGA v2 | Plastid annotation with PlastidHub | [Qu et al. (2019), PGA](https://doi.org/10.1186/s13007-019-0435-7)<br>[Zhang et al. (2025), PlastidHub](https://doi.org/10.1016/j.pld.2025.05.005) |
| BLAST+ | Reference searches in PGA v2 | [Camacho et al. (2009)](https://doi.org/10.1186/1471-2105-10-421) |

## Quality assessment

| Tool or resource | Use | References |
| --- | --- | --- |
| BUSCO | Assembly or protein set completeness (BUSCO 6) | [Tegenfeldt et al. (2025)](https://doi.org/10.1093/nar/gkae987)<br>[BUSCO citation guidance](https://busco.ezlab.org/) |
| miniprot | Protein mapping in BUSCO 6 eukaryotic genome mode | [Li (2023)](https://doi.org/10.1093/bioinformatics/btad014) |
| HMMER | Profile searches in BUSCO, compleasm or Oatk | [Eddy (2011)](https://doi.org/10.1371/journal.pcbi.1002195) |
| compleasm | Gene model assessment in BRAKER4 | [Huang & Li (2023)](https://doi.org/10.1093/bioinformatics/btad595) |
| Merqury | K-mer estimates of assembly quality and completeness | [Rhie et al. (2020)](https://doi.org/10.1186/s13059-020-02134-9) |
| Meryl | K-mer counts for Merqury | [Rhie et al. (2020)](https://doi.org/10.1186/s13059-020-02134-9) |
| tidk | Telomeric repeat analysis | [Brown et al. (2025)](https://doi.org/10.1093/bioinformatics/btaf049) |
| OMAmer | Protein assignment to orthologous groups | [Rossier et al. (2021)](https://doi.org/10.1093/bioinformatics/btab219) |
| OMArk | Gene repertoire assessment | [Nevers et al. (2025)](https://doi.org/10.1038/s41587-024-02147-w) |

## Alignment and sequence processing

| Tool or resource | Use | References |
| --- | --- | --- |
| minimap2 | Read mapping, assembly alignment and self-dotplots | [Li (2018)](https://doi.org/10.1093/bioinformatics/bty191)<br>[Li (2021)](https://doi.org/10.1093/bioinformatics/btab705) |
| BWA-MEM2 | Indexing and Hi-C read alignment | [Vasimuddin et al. (2019)](https://doi.org/10.1109/IPDPS.2019.00041)<br>[Li (2013), BWA-MEM](https://arxiv.org/abs/1303.3997) |
| SAMtools | Alignment processing, indexing and coverage | [Danecek et al. (2021)](https://doi.org/10.1093/gigascience/giab008) |
| pysam | Alignment parsing for organelle RNA editing | [pysam software](https://github.com/pysam-developers/pysam)<br>[Bonfield et al. (2021), HTSlib](https://doi.org/10.1093/gigascience/giab007) |
| SeqKit | Sequence concatenation, filtering and statistics | [Shen et al. (2024)](https://doi.org/10.1002/imt2.191) |
| BEDTools | Gene or repeat coverage per window | [Quinlan & Hall (2010)](https://doi.org/10.1093/bioinformatics/btq033) |
| GffRead | Transcript extraction | [Pertea & Pertea (2020)](https://doi.org/10.12688/f1000research.23297.2) |
| CDskit | Matching CDS, protein and transcript identifiers | [CDskit software](https://github.com/kfuku52/cdskit) |

## Synteny and visualization

| Tool or resource | Use | References |
| --- | --- | --- |
| DIAMOND | Protein homology searches for synteny | [Buchfink et al. (2021)](https://doi.org/10.1038/s41592-021-01101-x) |
| MCScanX | Collinearity analysis when protein pairs qualify | [Wang et al. (2012)](https://doi.org/10.1093/nar/gkr1293) |
| Juicer Tools | Juicebox contact maps (`.hic`) | [Durand et al. (2016)](https://doi.org/10.1016/j.cels.2016.07.002) |
| pyCirclize | Circular genome and organelle maps | [Shimoyama (2022)](https://github.com/moshi4/pyCirclize/blob/main/CITATION.cff) |
| gbdraw | Organelle maps | [Kawato (2026), preprint](https://doi.org/10.64898/2026.04.07.716863) |

## Databases and reference resources

| Tool or resource | Use | References |
| --- | --- | --- |
| SRA | Public RNA-seq for pyVARUS. Report accessions from `varus_runlist.tsv`. | [Katz et al. (2022)](https://doi.org/10.1093/nar/gkab1053) |
| OatkDB | Organelle profiles for Oatk | [OatkDB profiles](https://github.com/c-zhou/OatkDB) |
| Dfam | Repeat consensus sequences for masking | [Storer et al. (2021)](https://doi.org/10.1186/s13100-020-00230-y) |
| FamDB | Dfam inspection and sequence export | [FamDB software](https://github.com/Dfam-consortium/FamDB) |
| OrthoDB | Protein evidence for BRAKER4. Please cite the release used. | [Tegenfeldt et al. (2025), v12](https://doi.org/10.1093/nar/gkae987)<br>[Kuznetsov et al. (2023), v11](https://doi.org/10.1093/nar/gkac998)<br>[Kriventseva et al. (2019), v10](https://doi.org/10.1093/nar/gky1053)<br>[OrthoDB releases](https://www.orthodb.org/) |
| BUSCO lineage | Report the lineage used by BUSCO or compleasm. | [Tegenfeldt et al. (2025), odb12](https://doi.org/10.1093/nar/gkae987)<br>[Manni et al. (2021), odb10](https://doi.org/10.1093/molbev/msab199)<br>[BUSCO datasets](https://busco.ezlab.org/) |
| OMA | LUCA database for OMAmer and OMArk. Check the release. | [Altenhoff et al. (2024)](https://doi.org/10.1093/nar/gkad1020) |

## Libraries and execution environment

| Tool or resource | Use | References |
| --- | --- | --- |
| Biopython | Organelle annotation processing and plotting | [Cock et al. (2009)](https://doi.org/10.1093/bioinformatics/btp163) |
| NumPy | Contig statistics | [Harris et al. (2020)](https://doi.org/10.1038/s41586-020-2649-2) |
| pandas | Tabular data processing | [McKinney (2010)](https://doi.org/10.25080/Majora-92bf1922-00a)<br>[pandas developers](https://doi.org/10.5281/zenodo.3509134) |
| Matplotlib | Assembly, synteny and genome plots | [Hunter (2007)](https://doi.org/10.1109/MCSE.2007.55) |
| Snakemake | Workflow execution | [Mölder et al. (2021)](https://doi.org/10.12688/f1000research.29032.1) |
