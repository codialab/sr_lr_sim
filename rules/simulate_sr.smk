include: "common.smk"

import sys, os
import scReadSim.Utility as Utility
import scReadSim.GenerateSyntheticCount as GenerateSyntheticCount
import scReadSim.scRNA_GenerateBAM as scRNA_GenerateBAM
import pkg_resources
import pandas as pd

rule createFeatureSets:
    input: 
        bamfile = f'{DATA_DIR}/{{sample}}/processed.bam',
        genome_annotation = ANNOT,
        genome_size_file = CHROM_SIZES,
    output:
        gene = f'{SHORT_READS}/{{sample}}/scReadSim.Gene.bed',
        intergene = f'{SHORT_READS}/{{sample}}/scReadSim.InterGene.bed',
    run:
        Utility.scRNA_CreateFeatureSets(INPUT_bamfile=input.bamfile, samtools_directory=SAMTOOLS_DIR, bedtools_directory=BEDTOOLS_DIR, outdirectory=os.path.dirname(output.gene), genome_annotation=input.genome_annotation, genome_size_file=input.genome_size_file)
        
rule createRealCountMat:
    input:
        barcode_file = f'{DATA_DIR}/{{sample}}/barcodes.tsv',
        gene_bedfile = rules.createFeatureSets.output.gene,
        intergene_bedfile = rules.createFeatureSets.output.intergene,
        bamfile = f'{DATA_DIR}/{{sample}}/processed.bam',
    output:
        gene_count = f'{SHORT_READS}/{{sample}}/gene.countmatrix.txt',
        intergene_count = f'{SHORT_READS}/{{sample}}/intergene.countmatrix.txt',
    run:
        UMI_gene_count_mat_filename = os.path.splitext(os.path.basename(output.gene_count))[0]
        UMI_intergene_count_mat_filename = os.path.splitext(os.path.basename(output.intergene_count))[0]
        outdirectory = os.path.dirname(output.gene_count)
        Utility.scRNA_bam2countmat_paral(cells_barcode_file=input.barcode_file, bed_file=input.gene_bedfile, INPUT_bamfile=input.bamfile, outdirectory=outdirectory, count_mat_filename=UMI_gene_count_mat_filename, UMI_modeling=True, UMI_tag = "UB:Z", n_cores=4)
        Utility.scRNA_bam2countmat_paral(cells_barcode_file=input.barcode_file, bed_file=input.intergene_bedfile, INPUT_bamfile=input.bamfile, outdirectory=outdirectory, count_mat_filename=UMI_intergene_count_mat_filename, UMI_modeling=True, UMI_tag = "UB:Z", n_cores=4)
        
        # Import module
        # import scReadSim.DoubletDetection as DoubletDetection
        # Detect doublets
        # DoubletDetection.detectDoublet(count_mat_filename=UMI_gene_count_mat_filename, directory=DATA_DIR, outdirectory=SHORT_READS, omic_choice= "RNA")
    
rule createSyntheticCountMat:
    input:
        gene_count = rules.createRealCountMat.output.gene_count,
        intergene_count = rules.createRealCountMat.output.intergene_count,
    output:
        louvain = f'{SHORT_READS}/{{sample}}/gene.countmatrix.LouvainClusterResults.txt',
        synthetic_countmat_gene = f'{SHORT_READS}/{{sample}}/gene.countmatrix.scDesign2Simulated.txt',
        synthetic_countmat_intergene = f'{SHORT_READS}/{{sample}}/intergene.countmatrix.scDesign2Simulated.txt',
        synthetic_cell_label_file = f'{SHORT_READS}/{{sample}}/gene.countmatrix.scDesign2Simulated.CellTypeLabel.txt',
    script:
        f'{SCRIPT_DIR}/createSyntheticCountMat.py'
        
rule createSyntheticBed:
    input:
        gene_bedfile = rules.createFeatureSets.output.gene,
        intergene_bedfile = rules.createFeatureSets.output.intergene,
        bamfile = f'{DATA_DIR}/{{sample}}/processed.bam',
        synthetic_countmat_gene = rules.createSyntheticCountMat.output.synthetic_countmat_gene,
        synthetic_countmat_intergene = rules.createSyntheticCountMat.output.synthetic_countmat_intergene,
        synthetic_cell_label_file = f'{SHORT_READS}/{{sample}}/gene.countmatrix.scDesign2Simulated.CellTypeLabel.txt',
    output:
        synthetic_gene_bedfile = f'{SHORT_READS}/{{sample}}/syntheticBAM.gene.read.bed',
        synthetic_intergene_bedfile = f'{SHORT_READS}/{{sample}}/syntheticBAM.intergene.read.bed',
        combined = f'{SHORT_READS}/{{sample}}/syntheticBAM.combined.read.bed',
        barcodes = f'{SHORT_READS}/{{sample}}/synthetic_cell_barcode.txt',
    run:
        # Specify the base name of bed files containing synthetic reads
        OUTPUT_cells_barcode_file = os.path.basename(output.barcodes)
        gene_read_bedfile_prename = "syntheticBAM.gene"
        intergene_read_bedfile_prename = "syntheticBAM.intergene"
        BED_filename_combined_pre = "syntheticBAM.combined"
        outdirectory = os.path.dirname(output.combined)

        # Create synthetic read coordinates for genes
        scRNA_GenerateBAM.scRNA_GenerateBAMCoord(
                bed_file=input.gene_bedfile, UMI_count_mat_file=input.synthetic_countmat_gene, synthetic_cell_label_file=input.synthetic_cell_label_file, read_bedfile_prename=gene_read_bedfile_prename, INPUT_bamfile=input.bamfile, outdirectory=outdirectory, OUTPUT_cells_barcode_file=OUTPUT_cells_barcode_file, jitter_size=5, read_len=90)
        # Create synthetic read coordinates for intergenes
        scRNA_GenerateBAM.scRNA_GenerateBAMCoord(
                bed_file=input.intergene_bedfile, UMI_count_mat_file=input.synthetic_countmat_intergene, synthetic_cell_label_file=input.synthetic_cell_label_file, read_bedfile_prename=intergene_read_bedfile_prename, INPUT_bamfile=input.bamfile, outdirectory=outdirectory, OUTPUT_cells_barcode_file=OUTPUT_cells_barcode_file, jitter_size=5, read_len=90)

        # Combine bed files
        scRNA_GenerateBAM.scRNA_CombineBED(outdirectory=outdirectory, gene_read_bedfile_prename=gene_read_bedfile_prename, intergene_read_bedfile_prename=intergene_read_bedfile_prename, BED_filename_combined_pre=BED_filename_combined_pre)
        
rule bam2fastq:
    input:
        rules.createSyntheticBed.output.synthetic_gene_bedfile,
        rules.createSyntheticBed.output.synthetic_intergene_bedfile,
        rules.createSyntheticBed.output.combined,
        reference = REFERENCE
    output:
        combined_read1 = f'{SHORT_READS}/{{sample}}/syntheticBAM.combined.read1.bed2fa.fq',
        combined_read2 = f'{SHORT_READS}/{{sample}}/syntheticBAM.combined.read2.bed2fa.fq',
    run:
        referenceGenome_file = input.reference
        synthetic_fastq_prename = "syntheticBAM.combined" 
        outdirectory = os.path.dirname(output.combined_read1)

        # Convert combined bed file into FASTQ files
        scRNA_GenerateBAM.scRNA_BED2FASTQ(bedtools_directory=BEDTOOLS_DIR, seqtk_directory=SEQTK_DIR, referenceGenome_file=referenceGenome_file, outdirectory=outdirectory, BED_filename_combined=synthetic_fastq_prename, synthetic_fastq_prename=synthetic_fastq_prename)
        
rule fastqWithErrors:
    input:
        bamfile = f'{DATA_DIR}/{{sample}}/processed.bam',
        combined1 = rules.bam2fastq.output.combined_read1,
        combined2 = rules.bam2fastq.output.combined_read2,
        reference = REFERENCE,
        reference_dict = f'{REFERENCE_DIR}/{REFERENCE_NAME}.dict'
    output:
        combined_read2 = f'{SHORT_READS}/{{sample}}/syntheticBAM.combined.ErrorIncluded.read2.bed2fa.sorted.fq',
        combined_read1 = f'{SHORT_READS}/{{sample}}/syntheticBAM.combined.ErrorIncluded.read1.bed2fa.sorted.fq',
    run:
        synthetic_fastq_prename = "syntheticBAM.combined" 
        outdirectory = os.path.dirname(output.combined_read1)
        # Generate reads with errors in FASTQs
        scRNA_GenerateBAM.scRNA_ErrorBase(fgbio_jarfile=FGBIO_JARFILE, INPUT_bamfile=input.bamfile, referenceGenome_file=input.reference, outdirectory=outdirectory, synthetic_fastq_prename=synthetic_fastq_prename)
