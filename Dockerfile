FROM condaforge/miniforge3:26.1.1-3
LABEL io.github.snakemake.containerized="true"
LABEL io.github.snakemake.conda_env_hash="96b06bf3dac555b8f48f600b8bae6a79a8cad95e047c10234f8099c104166e61"

# Step 2: Retrieve conda environments

# Conda environment:
#   source: workflow/envs/bam2fastq.yml
#   prefix: /conda-envs/a7401219cb36035d7c6438fc301a8525
#   name: bam2fastq
#   channels:
#     - conda-forge
#   dependencies:
#     - bioconda::pbtk=3.5.0
RUN mkdir -p /conda-envs/a7401219cb36035d7c6438fc301a8525
COPY workflow/envs/bam2fastq.yml /conda-envs/a7401219cb36035d7c6438fc301a8525/environment.yaml

# Conda environment:
#   source: workflow/envs/bedtools.yml
#   prefix: /conda-envs/358865313c58e8136880640ff9d908f5
#   name: bedtools
#   channels:
#     - conda-forge
#   dependencies:
#     - bioconda::bedtools=2.31.1
RUN mkdir -p /conda-envs/358865313c58e8136880640ff9d908f5
COPY workflow/envs/bedtools.yml /conda-envs/358865313c58e8136880640ff9d908f5/environment.yaml

# Conda environment:
#   source: workflow/envs/braker4.yml
#   prefix: /conda-envs/4be7528d878e9cf217f9cc55aa6a835b
#   name: braker4
#   channels:
#     - conda-forge
#     - bioconda
#   dependencies:
#     - python=3.12
#     - snakemake-minimal=9.8.0
#     - pandas=2.2.3
RUN mkdir -p /conda-envs/4be7528d878e9cf217f9cc55aa6a835b
COPY workflow/envs/braker4.yml /conda-envs/4be7528d878e9cf217f9cc55aa6a835b/environment.yaml

# Conda environment:
#   source: workflow/envs/busco.yml
#   prefix: /conda-envs/934d6f6fe29f5b2a0bf2d840935f3cae
#   name: busco
#   channels:
#     - conda-forge
#   dependencies:
#     - bioconda::busco=6.0.0
#     - bioconda::hmmer=3.4
#     - bioconda::miniprot=0.18
#     - matplotlib-base=3.10.6
#     - pandas=2.2.3
#     - biopython=1.87
RUN mkdir -p /conda-envs/934d6f6fe29f5b2a0bf2d840935f3cae
COPY workflow/envs/busco.yml /conda-envs/934d6f6fe29f5b2a0bf2d840935f3cae/environment.yaml

# Conda environment:
#   source: workflow/envs/cdskit.yml
#   prefix: /conda-envs/65fea589a2ccad9a63878419fbead5fb
#   name: cdskit
#   channels:
#     - conda-forge
#   dependencies:
#     - bioconda::cdskit=0.14.4
#     - bioconda::seqkit=2.10.0
#     - conda-forge::python=3.13.9
#     - biopython=1.87
RUN mkdir -p /conda-envs/65fea589a2ccad9a63878419fbead5fb
COPY workflow/envs/cdskit.yml /conda-envs/65fea589a2ccad9a63878419fbead5fb/environment.yaml

# Conda environment:
#   source: workflow/envs/fastp.yml
#   prefix: /conda-envs/6f277ab7b19cb3d303e76a43f5b601ac
#   name: fastp
#   channels:
#     - conda-forge
#   dependencies:
#     - bioconda::fastp=1.0.1
RUN mkdir -p /conda-envs/6f277ab7b19cb3d303e76a43f5b601ac
COPY workflow/envs/fastp.yml /conda-envs/6f277ab7b19cb3d303e76a43f5b601ac/environment.yaml

# Conda environment:
#   source: workflow/envs/fastplong.yml
#   prefix: /conda-envs/3b2cd99f0beba959d7ba47922f256189
#   name: fastplong
#   channels:
#     - conda-forge
#   dependencies:
#     - bioconda::fastplong=0.3.0
RUN mkdir -p /conda-envs/3b2cd99f0beba959d7ba47922f256189
COPY workflow/envs/fastplong.yml /conda-envs/3b2cd99f0beba959d7ba47922f256189/environment.yaml

# Conda environment:
#   source: workflow/envs/fcs.yml
#   prefix: /conda-envs/9f3c34adf9daf46d5f50639c53e09fbc
#   name: fcs
#   channels:
#     - conda-forge
#   dependencies:
#     - python=3.13.7
#     - wget
RUN mkdir -p /conda-envs/9f3c34adf9daf46d5f50639c53e09fbc
COPY workflow/envs/fcs.yml /conda-envs/9f3c34adf9daf46d5f50639c53e09fbc/environment.yaml

# Conda environment:
#   source: workflow/envs/gbdraw.yml
#   prefix: /conda-envs/bf2be72e16472d981ba70810b159f012
#   name: gbdraw
#   channels:
#     - conda-forge
#   dependencies:
#     - bioconda::gbdraw=0.11.0
#     - conda-forge::biopython=1.87
#     - pandas=2.2.3
RUN mkdir -p /conda-envs/bf2be72e16472d981ba70810b159f012
COPY workflow/envs/gbdraw.yml /conda-envs/bf2be72e16472d981ba70810b159f012/environment.yaml

# Conda environment:
#   source: workflow/envs/gene_synteny.yml
#   prefix: /conda-envs/49a700c417cb783adffc09effcb2b7b6
#   name: gene_synteny
#   channels:
#     - conda-forge
#     - bioconda
#   dependencies:
#     - python=3.12
#     - diamond=2.2.6
#     - mcscanx=1.0.0
#     - matplotlib-base=3.10.6
RUN mkdir -p /conda-envs/49a700c417cb783adffc09effcb2b7b6
COPY workflow/envs/gene_synteny.yml /conda-envs/49a700c417cb783adffc09effcb2b7b6/environment.yaml

# Conda environment:
#   source: workflow/envs/genomescope2.yml
#   prefix: /conda-envs/4862331702f5c049997163f0eecce518
#   name: genomescope2
#   channels:
#     - conda-forge
#   dependencies:
#     - bioconda::genomescope2=2.0.1
RUN mkdir -p /conda-envs/4862331702f5c049997163f0eecce518
COPY workflow/envs/genomescope2.yml /conda-envs/4862331702f5c049997163f0eecce518/environment.yaml

# Conda environment:
#   source: workflow/envs/gffread.yml
#   prefix: /conda-envs/12d8afcd573a7d227f3036f560fac5db
#   name: gffread
#   channels:
#     - conda-forge
#   dependencies:
#     - bioconda::gffread=0.12.7
RUN mkdir -p /conda-envs/12d8afcd573a7d227f3036f560fac5db
COPY workflow/envs/gffread.yml /conda-envs/12d8afcd573a7d227f3036f560fac5db/environment.yaml

# Conda environment:
#   source: workflow/envs/hifiasm.yml
#   prefix: /conda-envs/0b12060b07954552849bc096ff5185bc
#   name: hifiasm
#   channels:
#     - conda-forge
#   dependencies:
#     - bioconda::hifiasm=0.25.0
RUN mkdir -p /conda-envs/0b12060b07954552849bc096ff5185bc
COPY workflow/envs/hifiasm.yml /conda-envs/0b12060b07954552849bc096ff5185bc/environment.yaml

# Conda environment:
#   source: workflow/envs/jellyfish.yml
#   prefix: /conda-envs/e543a641f50fbe22ca4cab969e00243c
#   name: jellyfish
#   channels:
#     - conda-forge
#   dependencies:
#     - bioconda::kmer-jellyfish=2.3.1
RUN mkdir -p /conda-envs/e543a641f50fbe22ca4cab969e00243c
COPY workflow/envs/jellyfish.yml /conda-envs/e543a641f50fbe22ca4cab969e00243c/environment.yaml

# Conda environment:
#   source: workflow/envs/juicebox.yml
#   prefix: /conda-envs/82a8204a81b8c6e0bea63c90bb16042e
#   name: juicebox
#   channels:
#     - conda-forge
#   dependencies:
#     - bioconda::yahs=1.2.2
#     - bioconda::juicertools=2.20.00
#     - openjdk
RUN mkdir -p /conda-envs/82a8204a81b8c6e0bea63c90bb16042e
COPY workflow/envs/juicebox.yml /conda-envs/82a8204a81b8c6e0bea63c90bb16042e/environment.yaml

# Conda environment:
#   source: workflow/envs/longstitch.yml
#   prefix: /conda-envs/040908e3c100580785546fe7d5b74b3d
#   name: longstitch
#   channels:
#     - conda-forge
#   dependencies:
#     - bioconda::longstitch=1.0.5
RUN mkdir -p /conda-envs/040908e3c100580785546fe7d5b74b3d
COPY workflow/envs/longstitch.yml /conda-envs/040908e3c100580785546fe7d5b74b3d/environment.yaml

# Conda environment:
#   source: workflow/envs/merqury.yml
#   prefix: /conda-envs/ca04cb646370752d68533350d2a9028c
#   name: merqury
#   channels:
#     - conda-forge
#   dependencies:
#     - bioconda::merqury=1.3
#     - bioconda::meryl=1.4.1
RUN mkdir -p /conda-envs/ca04cb646370752d68533350d2a9028c
COPY workflow/envs/merqury.yml /conda-envs/ca04cb646370752d68533350d2a9028c/environment.yaml

# Conda environment:
#   source: workflow/envs/minimap2.yml
#   prefix: /conda-envs/0c4eae56bd3b26e475eeab66e81c9083
#   name: minimap2
#   channels:
#     - conda-forge
#   dependencies:
#     - bioconda::minimap2=2.31
#     - bioconda::samtools=1.22.1
RUN mkdir -p /conda-envs/0c4eae56bd3b26e475eeab66e81c9083
COPY workflow/envs/minimap2.yml /conda-envs/0c4eae56bd3b26e475eeab66e81c9083/environment.yaml

# Conda environment:
#   source: workflow/envs/oatk.yml
#   prefix: /conda-envs/1ae95f9c7ea833f35067982bc2f4711b
#   name: oatk
#   channels:
#     - conda-forge
#   dependencies:
#     - bioconda::oatk=1.0
#     - bioconda::hmmer=3.4
RUN mkdir -p /conda-envs/1ae95f9c7ea833f35067982bc2f4711b
COPY workflow/envs/oatk.yml /conda-envs/1ae95f9c7ea833f35067982bc2f4711b/environment.yaml

# Conda environment:
#   source: workflow/envs/omamer.yml
#   prefix: /conda-envs/4a77aab71c0c028b24b7309b365a91e2
#   name: omamer
#   channels:
#     - conda-forge
#   dependencies:
#     - bioconda::omamer=2.1.0
#     - biopython=1.87
#     - pandas=2.2.3
RUN mkdir -p /conda-envs/4a77aab71c0c028b24b7309b365a91e2
COPY workflow/envs/omamer.yml /conda-envs/4a77aab71c0c028b24b7309b365a91e2/environment.yaml

# Conda environment:
#   source: workflow/envs/omark.yml
#   prefix: /conda-envs/39bfa77dbe74478945775968b402071b
#   name: omark
#   channels:
#     - conda-forge
#   dependencies:
#     - bioconda::omark=0.3.1
#     - matplotlib-base=3.10.6
#     - biopython=1.87
#     - pandas=2.2.3
#     - bioconda::omamer=2.1.0
RUN mkdir -p /conda-envs/39bfa77dbe74478945775968b402071b
COPY workflow/envs/omark.yml /conda-envs/39bfa77dbe74478945775968b402071b/environment.yaml

# Conda environment:
#   source: workflow/envs/organelle_rna_editing.yml
#   prefix: /conda-envs/17cae5260da75d1ff012b29bd521e6ce
#   name: organelle_rna_editing
#   channels:
#     - conda-forge
#   dependencies:
#     - python=3.12
#     - biopython=1.87
#     - bioconda::minimap2=2.31
#     - bioconda::samtools=1.22.1
#     - bioconda::pysam=0.23.3
RUN mkdir -p /conda-envs/17cae5260da75d1ff012b29bd521e6ce
COPY workflow/envs/organelle_rna_editing.yml /conda-envs/17cae5260da75d1ff012b29bd521e6ce/environment.yaml

# Conda environment:
#   source: workflow/envs/pga_v2.yml
#   prefix: /conda-envs/f9f9fdf90e2eb7ef9f05f7adc5286b42
#   name: pga_v2
#   channels:
#     - conda-forge
#   dependencies:
#     - python=3.13.7
#     - perl=5.32.1
#     - biopython=1.87
#     - bioconda::blast=2.16.0
#     - bioconda::minimap2=2.31
RUN mkdir -p /conda-envs/f9f9fdf90e2eb7ef9f05f7adc5286b42
COPY workflow/envs/pga_v2.yml /conda-envs/f9f9fdf90e2eb7ef9f05f7adc5286b42/environment.yaml

# Conda environment:
#   source: workflow/envs/purge_dups.yml
#   prefix: /conda-envs/8e9b609c763f3ad36738c7000968f9c0
#   name: purge_dups
#   channels:
#     - conda-forge
#     - bioconda
#   dependencies:
#     - purge_dups=1.2.6
#     - minimap2=2.31
#     - python=3.12
#     - matplotlib-base=3.10.6
RUN mkdir -p /conda-envs/8e9b609c763f3ad36738c7000968f9c0
COPY workflow/envs/purge_dups.yml /conda-envs/8e9b609c763f3ad36738c7000968f9c0/environment.yaml

# Conda environment:
#   source: workflow/envs/pybase.yml
#   prefix: /conda-envs/c48213978d6b303358e6775011b2b663
#   name: pybase
#   channels:
#     - conda-forge
#   dependencies:
#     - python=3.13.7
#     - pandas=2.2.3
#     - matplotlib=3.10.6
#     - numpy=2.2.6
#     - biopython=1.87
RUN mkdir -p /conda-envs/c48213978d6b303358e6775011b2b663
COPY workflow/envs/pybase.yml /conda-envs/c48213978d6b303358e6775011b2b663/environment.yaml

# Conda environment:
#   source: workflow/envs/pycirclize.yml
#   prefix: /conda-envs/0a3c8ecf21f2ee9a9af54629215babeb
#   name: pycirclize
#   channels:
#     - conda-forge
#   dependencies:
#     - conda-forge::pycirclize=1.10.1
#     - conda-forge::biopython=1.87
#     - matplotlib-base=3.10.6
#     - pandas=2.2.3
RUN mkdir -p /conda-envs/0a3c8ecf21f2ee9a9af54629215babeb
COPY workflow/envs/pycirclize.yml /conda-envs/0a3c8ecf21f2ee9a9af54629215babeb/environment.yaml

# Conda environment:
#   source: workflow/envs/seqkit.yml
#   prefix: /conda-envs/2eace2598424741072f07c109da9f230
#   name: seqkit
#   channels:
#     - conda-forge
#   dependencies:
#     - bioconda::seqkit=2.10.0
RUN mkdir -p /conda-envs/2eace2598424741072f07c109da9f230
COPY workflow/envs/seqkit.yml /conda-envs/2eace2598424741072f07c109da9f230/environment.yaml

# Conda environment:
#   source: workflow/envs/smudgeplot.yml
#   prefix: /conda-envs/97ce3bc96d9faf28aa2f0468453a6269
#   name: smudgeplot
#   channels:
#     - conda-forge
#   dependencies:
#     - bioconda::fastk=1.1.0
#     - bioconda::smudgeplot=0.4.0
#     - pandas=2.2.3
RUN mkdir -p /conda-envs/97ce3bc96d9faf28aa2f0468453a6269
COPY workflow/envs/smudgeplot.yml /conda-envs/97ce3bc96d9faf28aa2f0468453a6269/environment.yaml

# Conda environment:
#   source: workflow/envs/tidk.yml
#   prefix: /conda-envs/2e2d95d2893efc5ad203d140f0a56688
#   name: tidk
#   channels:
#     - conda-forge
#   dependencies:
#     - bioconda::tidk=0.2.65
RUN mkdir -p /conda-envs/2e2d95d2893efc5ad203d140f0a56688
COPY workflow/envs/tidk.yml /conda-envs/2e2d95d2893efc5ad203d140f0a56688/environment.yaml

# Conda environment:
#   source: workflow/envs/yahs.yml
#   prefix: /conda-envs/af3e750d99b0b143fcc59dc10a2e21a7
#   name: yahs
#   channels:
#     - conda-forge
#   dependencies:
#     - bioconda::yahs=1.2.2
#     - bioconda::bwa-mem2=2.3
#     - bioconda::samtools=1.22.1
RUN mkdir -p /conda-envs/af3e750d99b0b143fcc59dc10a2e21a7
COPY workflow/envs/yahs.yml /conda-envs/af3e750d99b0b143fcc59dc10a2e21a7/environment.yaml

# Step 3: Generate conda environments

RUN conda env create --prefix /conda-envs/a7401219cb36035d7c6438fc301a8525 --file /conda-envs/a7401219cb36035d7c6438fc301a8525/environment.yaml && \
    conda env create --prefix /conda-envs/358865313c58e8136880640ff9d908f5 --file /conda-envs/358865313c58e8136880640ff9d908f5/environment.yaml && \
    conda env create --prefix /conda-envs/4be7528d878e9cf217f9cc55aa6a835b --file /conda-envs/4be7528d878e9cf217f9cc55aa6a835b/environment.yaml && \
    conda env create --prefix /conda-envs/934d6f6fe29f5b2a0bf2d840935f3cae --file /conda-envs/934d6f6fe29f5b2a0bf2d840935f3cae/environment.yaml && \
    conda env create --prefix /conda-envs/65fea589a2ccad9a63878419fbead5fb --file /conda-envs/65fea589a2ccad9a63878419fbead5fb/environment.yaml && \
    conda env create --prefix /conda-envs/6f277ab7b19cb3d303e76a43f5b601ac --file /conda-envs/6f277ab7b19cb3d303e76a43f5b601ac/environment.yaml && \
    conda env create --prefix /conda-envs/3b2cd99f0beba959d7ba47922f256189 --file /conda-envs/3b2cd99f0beba959d7ba47922f256189/environment.yaml && \
    conda env create --prefix /conda-envs/9f3c34adf9daf46d5f50639c53e09fbc --file /conda-envs/9f3c34adf9daf46d5f50639c53e09fbc/environment.yaml && \
    conda env create --prefix /conda-envs/bf2be72e16472d981ba70810b159f012 --file /conda-envs/bf2be72e16472d981ba70810b159f012/environment.yaml && \
    conda env create --prefix /conda-envs/49a700c417cb783adffc09effcb2b7b6 --file /conda-envs/49a700c417cb783adffc09effcb2b7b6/environment.yaml && \
    conda env create --prefix /conda-envs/4862331702f5c049997163f0eecce518 --file /conda-envs/4862331702f5c049997163f0eecce518/environment.yaml && \
    conda env create --prefix /conda-envs/12d8afcd573a7d227f3036f560fac5db --file /conda-envs/12d8afcd573a7d227f3036f560fac5db/environment.yaml && \
    conda env create --prefix /conda-envs/0b12060b07954552849bc096ff5185bc --file /conda-envs/0b12060b07954552849bc096ff5185bc/environment.yaml && \
    conda env create --prefix /conda-envs/e543a641f50fbe22ca4cab969e00243c --file /conda-envs/e543a641f50fbe22ca4cab969e00243c/environment.yaml && \
    conda env create --prefix /conda-envs/82a8204a81b8c6e0bea63c90bb16042e --file /conda-envs/82a8204a81b8c6e0bea63c90bb16042e/environment.yaml && \
    conda env create --prefix /conda-envs/040908e3c100580785546fe7d5b74b3d --file /conda-envs/040908e3c100580785546fe7d5b74b3d/environment.yaml && \
    conda env create --prefix /conda-envs/ca04cb646370752d68533350d2a9028c --file /conda-envs/ca04cb646370752d68533350d2a9028c/environment.yaml && \
    conda env create --prefix /conda-envs/0c4eae56bd3b26e475eeab66e81c9083 --file /conda-envs/0c4eae56bd3b26e475eeab66e81c9083/environment.yaml && \
    conda env create --prefix /conda-envs/1ae95f9c7ea833f35067982bc2f4711b --file /conda-envs/1ae95f9c7ea833f35067982bc2f4711b/environment.yaml && \
    conda env create --prefix /conda-envs/4a77aab71c0c028b24b7309b365a91e2 --file /conda-envs/4a77aab71c0c028b24b7309b365a91e2/environment.yaml && \
    conda env create --prefix /conda-envs/39bfa77dbe74478945775968b402071b --file /conda-envs/39bfa77dbe74478945775968b402071b/environment.yaml && \
    conda env create --prefix /conda-envs/17cae5260da75d1ff012b29bd521e6ce --file /conda-envs/17cae5260da75d1ff012b29bd521e6ce/environment.yaml && \
    conda env create --prefix /conda-envs/f9f9fdf90e2eb7ef9f05f7adc5286b42 --file /conda-envs/f9f9fdf90e2eb7ef9f05f7adc5286b42/environment.yaml && \
    conda env create --prefix /conda-envs/8e9b609c763f3ad36738c7000968f9c0 --file /conda-envs/8e9b609c763f3ad36738c7000968f9c0/environment.yaml && \
    conda env create --prefix /conda-envs/c48213978d6b303358e6775011b2b663 --file /conda-envs/c48213978d6b303358e6775011b2b663/environment.yaml && \
    conda env create --prefix /conda-envs/0a3c8ecf21f2ee9a9af54629215babeb --file /conda-envs/0a3c8ecf21f2ee9a9af54629215babeb/environment.yaml && \
    conda env create --prefix /conda-envs/2eace2598424741072f07c109da9f230 --file /conda-envs/2eace2598424741072f07c109da9f230/environment.yaml && \
    conda env create --prefix /conda-envs/97ce3bc96d9faf28aa2f0468453a6269 --file /conda-envs/97ce3bc96d9faf28aa2f0468453a6269/environment.yaml && \
    conda env create --prefix /conda-envs/2e2d95d2893efc5ad203d140f0a56688 --file /conda-envs/2e2d95d2893efc5ad203d140f0a56688/environment.yaml && \
    conda env create --prefix /conda-envs/af3e750d99b0b143fcc59dc10a2e21a7 --file /conda-envs/af3e750d99b0b143fcc59dc10a2e21a7/environment.yaml && \
    conda clean --all -y
