ospC_AC_DADA2_methods - code to infer ASVs from raw paired-end sequencing files for ospC amplicon 

######################################################################

ospC_AC_methodComparison - code used to take raw paired-end sequencing files for ospC amplicon and identify ospC major allele groups using depth of coverage methods. 

######################################################################

ospC_ASV_anlyses - code used for analysis in manuscript. This .r file requires the following files:

BLAST_ASV_FILE -> ASV_ospC_blast_results_1neg50.tsv

This file corresponds to the ${ASV_OPSC_BLAST_RESULTS} file created in the d_blast_asvs.slurm script within the "ospC_AC_DADA2_pipeline" html/rmd file. It contains the results from a local BLAST alignment of the ASV sequence fasta file to a custom ospC reference file (ospC_reference_Di_E3.fasta). 

Columns are: qseqid (query sequence ID), sseqid (subject, database hit, sequence ID), pident (percent identical matches), length (alignment length), mismatch (number of mismatches between query and subject sequence), gapopen (number of gap openings between query and subject sequence), qstart (start of alignment in query sequence), qend (end of alignment in query sequence), sstart (start of alignment in subkect sequence), send (end of alignment in subject sequence), evalue (expect value; i.e., E-value), bitscore 





SAMPLE_READS_DADA2 -> dada2_pipeline_read_tracker.txt

Corresponds to the file containing the number of sequence reads for each sample throughout the DADA2 pipeline. This file was created in c_dada2.r within the "ospC_AC_DADA2_pipeline" html/rmd file

File will be used to get the final number of sequence reads per sample 




SAMPLE_ASV_HEADERS -> asv_sequenceIDs.txt

File listing sample level ASV sequence IDs; this file was created in the d_blast_asvs.slurm script within the "ospC_AC_DADA2_pipeline" html/rmd file
