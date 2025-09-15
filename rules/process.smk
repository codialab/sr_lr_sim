include: "common.smk"

rule clean_bam:
    input:
        bam = f'{REAL_DATA}/{{sample}}.bam',
        fai = f'{REFERENCE_DIR}/{REFERENCE_NAME}.fa.fai',
    output:
        clean = f'{DATA_DIR}/{{sample}}/clean.bam'
    shell:
        """
        # Step 1: remove unmapped, secondary, supplementary reads
        samtools view -b -F 0x904 {input.bam} > {input.bam}.step1.bam

        # Step 2: filter out reads that extend past contig ends
        python scripts/filter_out_of_bounds.py {input.bam}.step1.bam {output.clean} {input.fai}

        rm {input.bam}.step1.bam
        """

rule process_bam:
    input: 
        bam = f'{DATA_DIR}/{{sample}}/clean.bam'
    output:
        proc = f'{DATA_DIR}/{{sample}}/processed.bam',
        tmp = temp(f'{DATA_DIR}/tmp/{{sample}}/unprocess.header.sam'),
    shell:
        """
        samtools view {input.bam} -H > {output.tmp}
        time (
            cat <(cat {output.tmp}) \
                <(samtools view {input.bam} | \
                    awk '{{for (i=12; i<=NF; ++i) {{ if ($i ~ "^CB:Z:"){{ td[substr($i,1,2)] = substr($i,6,length($i)-5); }} }}; \
                        printf "%s:%s\\n", td["CB"], $0 }}' ) \
            | samtools view -bS - > {output.proc}
        )
        samtools index {output.proc}
        """
        
rule sort_bam:
    input:
        bam = f'{DATA_DIR}/{{sample}}/clean.bam'
    output:
        sorted = f'{DATA_DIR}/{{sample}}/sorted.bam',
    shell:
        """
        samtools sort -@ 8 -o {output.sorted} {input.bam}
        """
        
rule extract_barcodes:
    input:
        bam = f'{DATA_DIR}/{{sample}}/clean.bam'
    output:
        barcodes = f'{DATA_DIR}/{{sample}}/barcodes.tsv'
    shell:
        """
        samtools view {input} | \
        awk '{{for (i = 12; i <= NF; ++i) {{ if ($i ~ /^CB:Z:/) {{ split($i, a, ":"); print a[3]; }} }} }}' | \
        sort | uniq > {output.barcodes}
        """
        
rule prepare_reference:
    input:
        reference = REFERENCE
    output:
        fai = f'{REFERENCE_DIR}/{REFERENCE_NAME}.fa.fai',
        dict = f'{REFERENCE_DIR}/{REFERENCE_NAME}.dict'
    shell:
        """
        samtools faidx {input.reference}
        
        picard CreateSequenceDictionary R={input.reference} O={output.dict}
        """
