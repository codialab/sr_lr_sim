include: "common.smk"

rule stringtie:
    input:
        sorted = f'{DATA_DIR}/{{sample}}/sorted.bam'
    output:
        gtf = f'{DATA_DIR}/{{sample}}/stringtie.gtf'
    shell:
        """
        stringtie {input.sorted} -p 4 -o {output.gtf}
        """
        
rule transcripts:
    input:
        gtf = f'{DATA_DIR}/{{sample}}/stringtie.gtf',
        reference=REFERENCE
    output:
        transcripts = f'{DATA_DIR}/{{sample}}/transcripts.fa'
    shell:
        """
        gffread {input.gtf} -g {input.reference} -w {output.transcripts}
        """
        
rule counttable:
    input:
        gtf = f'{DATA_DIR}/{{sample}}/stringtie.gtf',
        transcripts = f'{DATA_DIR}/{{sample}}/transcripts.fa'
    output:
        counttable = f'{DATA_DIR}/{{sample}}/counttable.tsv'
    params:
        script = f'{SCRIPT_DIR}/stringtie2pbsim.py'
    shell:
        """
        python {params.script} {input.gtf} {input.transcripts} {output.counttable}
        """

rule pbsim3:
    input:
        counttable = f'{DATA_DIR}/{{sample}}/counttable.tsv'
    output:
        f'{LONG_READS}/{{sample}}/{METHOD}_simulated_lr.fq.gz',
        f'{LONG_READS}/{{sample}}/{METHOD}_simulated_lr.maf.gz'
    params:
        model = MODEL,
        method = METHOD
    shell:
        """
        pbsim --strategy trans --transcript {input.counttable} --prefix simulated_lr --method {params.method} --{params.method} {params.model} 
        """
