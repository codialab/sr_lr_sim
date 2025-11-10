configfile: "config.yaml"
include: "rules/common.smk"
include: "rules/simulate_sr.smk"
include: "rules/simulate_lr.smk"
include: "rules/process.smk"
include: "rules/map_reads.smk"

rule all:
    input:
        expand(f'{DATA_DIR}/{{sample}}/processed.bam', sample=SAMPLES),
        expand(f'{DATA_DIR}/{{sample}}/sorted.bam', sample=SAMPLES),
        expand(f'{DATA_DIR}/{{sample}}/barcodes.tsv', sample=SAMPLES),
        expand(f'{SHORT_READS}/{{sample}}/scReadSim.Gene.bed', sample=SAMPLES),
        expand(f'{SHORT_READS}/{{sample}}/gene.countmatrix.txt', sample=SAMPLES),
        expand(f'{SHORT_READS}/{{sample}}/gene.countmatrix.scDesign2Simulated.txt', sample=SAMPLES),
        expand(f'{SHORT_READS}/{{sample}}/syntheticBAM.combined.read.bed', sample=SAMPLES),
        expand(f'{SHORT_READS}/{{sample}}/syntheticBAM.combined.read2.bed2fa.fq', sample=SAMPLES),
        expand(f'{SHORT_READS}/{{sample}}/syntheticBAM.combined.ErrorIncluded.read2.bed2fa.sorted.fq', sample=SAMPLES),
        expand(f'{DATA_DIR}/{{sample}}/stringtie.gtf', sample=SAMPLES),
        expand(f'{DATA_DIR}/{{sample}}/transcripts.fa', sample=SAMPLES),
        expand(f'{DATA_DIR}/{{sample}}/counttable.tsv', sample=SAMPLES),
        expand(f'{LONG_READS}/{{sample}}/{METHOD}_simulated_lr.fq.gz',sample=SAMPLES),
        expand(f'{LONG_READS}/{{sample}}/mapped_star.bam', sample=SAMPLES),
        expand(f'{SHORT_READS}/{{sample}}/mapped_star.bam', sample=SAMPLES),
