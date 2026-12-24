#!/bin/bash
# Researchers will need to load their own environment code
# Always purge modules to ensure consistent environments
module purge
# Load required modules for job's environment
module load star/2.7.9a
##

STAR --genomeDir yourassembledgenomehere/ \
--readFilesIn read1.fastq.gz read2.fastq.gz  \
--readFilesCommand zcat \
--outFileNamePrefix mito_data2/ \
--soloType CB_UMI_Complex \
--soloAdapterSequence  GTGGCCGATGTTTCGCATCGGCGTACGACT \
--soloCBposition 2_-8_2_-1 3_1_3_8 3_31_3_38 \
--soloUMIposition 2_-18_2_-9 \
--soloCBwhitelist Round3_barcodes_new4.txt Round2_barcodes_new4.txt Round1_barcodes_new5.txt \
--soloCBmatchWLtype 1MM \
--soloMultiMappers Uniform \
--runThreadN 16 \
--soloFeatures GeneFull \
--limitOutSJcollapsed 5000000 \
#--outFilterScoreMinOverLread 0 \
#--outFilterMatchNminOverLread 0
#--readFilesCommand zcat \