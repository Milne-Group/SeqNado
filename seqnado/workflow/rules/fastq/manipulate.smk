rule deduplicate_fastq_raw:
    input:
        fq1=OUTPUT_DIR + "/trimmed/{sample}_1.fastq.gz",
        fq2=OUTPUT_DIR + "/trimmed/{sample}_2.fastq.gz",
    output:
        fq1=temp(OUTPUT_DIR + "/deduplicated/{sample}/{sample}_1.fastq.gz"),
        fq2=temp(OUTPUT_DIR + "/deduplicated/{sample}/{sample}_2.fastq.gz"),
    threads: 1
    resources:
        mem="1GB",
    container:  CONTAINERS.MCCNADO
    log: OUTPUT_DIR + "/logs/deduplication/{sample}.log",
    benchmark: OUTPUT_DIR + "/.benchmark/deduplication/{sample}.tsv",
    message: "Deduplicating reads for sample {wildcards.sample}",
    shell:
        """
        mccnado deduplicate-fastq \
        {input.fq1} {output.fq1} \
        --fastq2 {input.fq2} \
        --output2 {output.fq2}
        2> {log}
        """


rule flash:
    input:
        fq1=OUTPUT_DIR + "/deduplicated/{sample}/{sample}_1.fastq.gz",
        fq2=OUTPUT_DIR + "/deduplicated/{sample}/{sample}_2.fastq.gz",
    output:
        flashed=temp(OUTPUT_DIR + "/flashed/{sample}/{sample}.extendedFrags.fastq.gz"),
        pe1=temp(OUTPUT_DIR + "/flashed/{sample}/{sample}.notCombined_1.fastq.gz"),
        pe2=temp(OUTPUT_DIR + "/flashed/{sample}/{sample}.notCombined_2.fastq.gz"),
        hist=temp(
            OUTPUT_DIR + "/flashed/{sample}/{sample}.hist"
        ),
        histogram=temp(
            OUTPUT_DIR + "/flashed/{sample}/{sample}.histogram"
        ),
    params:
        outdir=OUTPUT_DIR + "/flashed/{sample}/{sample}",
    threads: 16
    resources:
        mem="1GB",
    container:  CONTAINERS.SEQNADO_CORE
    log: OUTPUT_DIR + "/logs/flash/{sample}.log",
    benchmark: OUTPUT_DIR + "/.benchmark/flash/{sample}.tsv",
    message: "Merging overlapping paired-end reads for sample {wildcards.sample} using FLASH2",
    shell:
        # FLASH2 differs from FLASH 1.2.11 by default, so two options restore
        # the old behaviour: -D keeps low-quality pairs (FLASH2 discards them)
        # and a -e longer than any read stops outie pairs being merged (FLASH2
        # always tries outies; its -O option does nothing).
        """
        flash2 {input.fq1} {input.fq2} -o {params.outdir} -t {threads} -z -D -e 100000 > {log} 2>&1
        """
