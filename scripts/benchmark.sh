#!/bin/bash

# Benchmarking comparing bowtie2 based pipeline vs pgMAP.
# Requires bowtie2 hyperfine (a CLI benchmarking tool).
# Should be run from root pgMAP directory.

# Make bowtie indexes
bowtie-build example-data/pgPEN-library/pgPEN_R1.fa pgPEN_gRNA1_index
bowtie-build example-data/pgPEN-library/pgPEN_R2.fa pgPEN_gRNA2_index

# Run pgMAP with default error tolerances.
# Run bowtie (not bowtie2) with trimming out the read, allow 1 mismatch, search entire reference library, 8 threads
hyperfine --warmup 1 \
'pgmap --fastq \
example-data/three-read-strategy/HeLa/PP_pgRNA_HeLa_S1_R1_001_Sampled10k.fastq.gz \
example-data/three-read-strategy/HeLa/PP_pgRNA_HeLa_S1_I1_001_Sampled10k.fastq.gz \
example-data/three-read-strategy/HeLa/PP_pgRNA_HeLa_S1_I2_001_Sampled10k.fastq.gz \
--library example-data/pgPEN-library/paralog_pgRNA_annotations.txt \
--barcodes example-data/three-read-strategy/HeLa/screen_barcodes.txt \
--trim-strategy three-read' \
'bowtie --trim3 6 -q -v 1 --best --strata --all --sam -p 8 pgPEN_gRNA1_index example-data/three-read-strategy/HeLa/PP_pgRNA_HeLa_S1_R1_001_Sampled10k.fastq.gz \
| samtools view -b -o gRNA1_alignment.bam && \
bowtie --trim5 1 --trim3 5 -q -v 1 --best --strata --all --sam -p 8 pgPEN_gRNA2_index example-data/three-read-strategy/HeLa/PP_pgRNA_HeLa_S1_I1_001_Sampled10k.fastq.gz \
| samtools view -b -o gRNA2_alignment.bam'

# Make bowtie indexes
# TODO should we also benchmark aligning gRNA2?
# bowtie2-build example-data/pgPEN-library/pgPEN_R1.fa pgPEN_gRNA1_index 

# TODO use this over bowtie1?
# Run bowtie2 with custom match function (subtract 1 for each mismatch, don't allow gaps in alignments (penalty of 20 for length of gap),
# minimum score should be -1 (or allowing only 1 mismatch), ignore quality, trim 6 from end of read, 8 threads, search all
# bowtie2 -x pgPEN_gRNA1_index -U example-data/three-read-strategy/HeLa/PP_pgRNA_HeLa_S1_R1_001_Sampled10k.fastq --mp 1,1 --rdg 0,20 --rfg 0,20 --score-min L,-20,-20 --ignore-quals -3 6 -p 8 -a
