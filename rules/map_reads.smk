rule map_sr:
    input:
        read1 = f'{DATA_DIR}/{{sample}}/counttable.tsv',
        read2 = f'{DATA_DIR}/{{sample}}/counttable.tsv',
        genome = f'{DATA_DIR}/{{sample}}/srGenome/SA',
    output:
        f'{SHORT_READS}/{{sample}}/mapped_star.bam
    shell:
        """
        STAR --genomeDir {DATA_DIR}/{wildcards.sample}/srGenome --readFilesIn {input.read1} {input.read2} --runThreadN 8 --outFileNamePrefix {SHORT_READS}/{wildcards.sample}/mapped_star --soloType CB_UMI_Simple --soloCBwhitelist {input.whitelist} --soloCBstart 1 --soloCBlen 16 --soloUMIstart 17 --soloUMIlen 10 --soloBarcodeReadLength 0 --soloFeatures Gene --outSAMtype BAM SortedByCoordinate --outSAMstrandField intronMotif --outSAMattributes NH HI nM AS CR UR CB UB GX GN sS sQ sM XS
        """

rule sr_genome:
    input: 
        reference = REFERENCE,
        gtf = ANNOT
    output:
        f'{DATA_DIR}/{{sample}}/srGenome/SA'
    shell:
        """
        STAR --runThreadN 8 --runMode genomeGenerate --genomeDir STAR_human --genomeFastaFiles {reference} --sjdbGTFfile {ANNOT} --sjdbOverhang 99
        """

rule map_lr:
    input:
        reads = f'{LONG_READS}/{{sample}}/{METHOD}_simulated_lr.fq.gz',
        genome = f'{DATA_DIR}/{{sample}}/srGenome',
    output:
        f'{LONG_READS}/{{sample}}/mapped_star.bam
    shell:
        """
        STARlong --runThreadN 8 --genomeDir {DATA_DIR}/{wildcards.sample}/lrGenome --readFilesIn {input.reads} --readFilesCommand zcat --outSAMtype BAM SortedByCoordinate --outSAMstrandField intronMotif --outSAMattributes NH HI nM AS XS --outFilterScoreMinOverLread 0.30 --outFilterMatchNminOverLread 0.30 --chimSegmentMin 20 --seedSearchStartLmax 50 --seedPerReadNmax 100000 --alignTranscriptsPerReadNmax 100000 --outFileNamePrefix {LONG_READS}/{wildcards.sample}/mapped_star
        """
        
rule lr_genome:
    input:
        reference = REFERENCE,
        gtf = ANNOT
    output:
        f'{DATA_DIR}/{{sample}}/lrGenome/SA'
    shell:
        """
            STARlong --runMode genomeGenerate --genomeDir {DATA_DIR}/{wildcards.sample}/lrGenome --genomeFastaFiles {reference} --sjdbGTFfile {gtf} --sjdbOverhang 1000
        """


