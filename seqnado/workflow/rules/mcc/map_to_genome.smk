from seqnado.workflow.helpers.common import define_samtools_sort_memory_requested, format_samtools_sort_options



rule split_reads_aligned_to_viewpoints:
    input:
        bam=OUTPUT_DIR + "/aligned/to_viewpoints/{sample}.bam",
        bai=OUTPUT_DIR + "/aligned/to_viewpoints/{sample}.bam.bai",
    output:
        fq=temp(OUTPUT_DIR + "/mcc/replicates/{sample}/{sample}.sliced.fastq.gz"),
    threads: 1
    resources:
        mem="1GB",
    container: CONTAINERS.MCCNADO
    log: OUTPUT_DIR + "/logs/split_reads/{sample}.log",
    benchmark: OUTPUT_DIR + "/.benchmark/split_reads/{sample}.tsv",
    message: "Splitting reads aligned to viewpoints for sample {wildcards.sample}",
    shell: """
    mkdir -p $(dirname {output.fq}) &&
    mccnado split-viewpoint-reads {input.bam} {output.fq} > {log} 2>&1
    """


rule align_mcc_reads_to_genome:
    input:
        fq1=OUTPUT_DIR + "/mcc/replicates/{sample}/{sample}.sliced.fastq.gz",
    output:
        bam=temp(OUTPUT_DIR + "/aligned/to_genome/{sample}.bam"),
    params:
        index=CONFIG.genome.index.prefix,
        options=str(CONFIG.third_party_tools.bowtie2.align.command_line_arguments),
        rg="--rg-id {sample} --rg SM:{sample}",
    threads: CONFIG.third_party_tools.bowtie2.align.threads,
    resources:
        runtime=lambda wildcards, attempt: define_time_requested(initial_value=4, attempts=attempt, scale=SCALE_RESOURCES),
        mem=lambda wildcards, attempt: define_memory_requested(initial_value=4, attempts=attempt, scale=SCALE_RESOURCES),
    container: CONTAINERS.SEQNADO_PIPELINE
    log: OUTPUT_DIR + "/logs/aligned/to_genome/{sample}.log",
    benchmark: OUTPUT_DIR + "/.benchmark/aligned/to_genome/{sample}.tsv",
    message: "Aligning MCC reads to genome for sample {wildcards.sample}",
    shell: """
    bowtie2 \
        -p {threads} \
        -x {params.index:q} \
        -U {input.fq1} \
        {params.rg} \
        {params.options} \
        2> {log} \
    | samtools view -bS - > {output.bam}
    """


rule align_unmapped_reads_to_genome:
    input:
        bam=rules.align_mcc_reads_to_genome.output.bam,
    output:
        bam=temp(OUTPUT_DIR + "/aligned/unmapped_to_genome/{sample}.bam"),
        bai=temp(OUTPUT_DIR + "/aligned/unmapped_to_genome/{sample}.bam.bai"),
    params:
        sort_options=format_samtools_sort_options(CONFIG.third_party_tools.samtools.sort.command_line_arguments),
        index=CONFIG.genome.index.prefix,
        options=str(CONFIG.third_party_tools.bowtie2.align.command_line_arguments),
    threads: CONFIG.third_party_tools.bowtie2.align.threads,
    resources:
        mem=lambda wildcards, threads, attempt: define_samtools_sort_memory_requested(CONFIG.third_party_tools.samtools.sort.command_line_arguments, threads=threads, initial_value=4, attempts=attempt, scale=SCALE_RESOURCES),
        runtime=lambda wildcards, attempt: define_time_requested(initial_value=2, attempts=attempt, scale=SCALE_RESOURCES),
    log: OUTPUT_DIR + "/logs/aligned/unmapped_to_genome/{sample}.log",
    benchmark: OUTPUT_DIR + "/.benchmark/aligned/unmapped_to_genome/{sample}.tsv",
    message: "Aligning unmapped MCC reads to genome for sample {wildcards.sample}",
    shell: """
    samtools view -b -f 4 {input.bam} | bowtie2 -p {threads} -x {params.index:q} -b - --very-sensitive-local 2>> {log} |
    samtools view -bS - > {output.bam} &&
    samtools sort -@ {threads} {params.sort_options} -o {output.bam}_sorted {output.bam} &&
    mv {output.bam}_sorted {output.bam} &&
    samtools index {output.bam}
    """


rule combine_genome_mapped_reads:
    input:
        bam1=rules.align_mcc_reads_to_genome.output.bam,
        bam2=rules.align_unmapped_reads_to_genome.output.bam,
    output:
        bam=temp(OUTPUT_DIR + "/aligned/raw/{sample}.bam"),
    params:
        sort_options=format_samtools_sort_options(CONFIG.third_party_tools.samtools.sort.command_line_arguments),
    threads: CONFIG.third_party_tools.bowtie2.align.threads,
    resources:
        mem=lambda wildcards, threads, attempt: define_samtools_sort_memory_requested(CONFIG.third_party_tools.samtools.sort.command_line_arguments, threads=threads, initial_value=6, attempts=attempt, scale=SCALE_RESOURCES),
        runtime=lambda wildcards, attempt: define_time_requested(initial_value=1, attempts=attempt, scale=SCALE_RESOURCES),
    log: OUTPUT_DIR + "/logs/aligned/combine_aligned/{sample}.log",
    benchmark: OUTPUT_DIR + "/.benchmark/aligned/combine_aligned/{sample}.tsv",
    message: "Combining genome-mapped reads for sample {wildcards.sample}",
    shell: """
    samtools merge -@ {threads} {output.bam} {input.bam1} {input.bam2} &&
    samtools view -F 4 -b {output.bam} > {output.bam}.tmp &&
    mv {output.bam}.tmp {output.bam} &&
    samtools sort -n -@ {threads} {params.sort_options} -o {output.bam}_sorted {output.bam} &&
    mv {output.bam}_sorted {output.bam}
    """