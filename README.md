# Viral-Read-Detection
This repository contains the code for detecting viral reads from single-cell RNA sequencing (scRNA-seq) data using an adapted INVADEseq pipeline, as described in: [Detection of hepatitis B virus mRNA from single cell RNA sequencing data without prior knowledge](https://doi.org/10.1371/journal.pone.0314060)

This is ideal if you are working with poly-A capture based systems and want to screen for viral mRNA with poly-A. All non poly-A RNA will depend on aspecific capture, and detection will be poor.  

Van Renne & Vanwolleghem, *PLOS ONE* (2025), 20(2), e0314060.
<img width="559" height="639" alt="image" src="https://github.com/user-attachments/assets/61a928b3-3de4-4133-98d8-addc4f64692c" />

 


### run_cellranger.pbs
code to obtain cellranger output files for a sample starting from the .fastq sequencing files

### pathseq_process.pbs or pathseq_process_new.sh: 
This will process subfolders of the raw_data_folder where cellranger output should be located. Output will take the names of these subfolders.
This script was adapted from Visium_pipeline.sh and uses INVADEseq.py.

These files were retrieved from the INVADEseq GitHub: https://github.com/FredHutch/Galeano-Nino-Bullman-Intratumoral-Microbiota_2022/


The pathseq reference database can be found on https://console.cloud.google.com/storage/browser/gatk-best-practices/pathseq/resources

### INVADEseq.py
this code is used when running pathseq_process.pbs

### scRNAseq_pipeline_SeuratV4_Narmada2024_PATHSEQ.R
Code to reproduce the seurat object. The processed seurat object can be downloaded from https://zenodo.org/records/13643041


# Reference
When using this code, please cite Van Renne et al. 2025 PLoS One [PMID: 39932940] and the INVADEseq authors: Galeano-Niño et al., 2022 Nature. 

