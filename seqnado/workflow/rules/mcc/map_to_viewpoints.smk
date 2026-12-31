from seqnado.workflow.helpers.common import define_samtools_sort_memory_requested, format_samtools_sort_options



rule viewpoints_to_fasta:
    input:
        bed=str(CONFIG.assay_config.mcc.viewpoints),
        genome=str(CONFIG.genome.fasta),
    output:
        fasta=OUTPUT_DIR + "/resources/viewpoints.fa",
    log: OUTPUT_DIR + "/logs/bed_to_fasta/viewpoints.log",
    benchmark: OUTPUT_DIR + "/.benchmark/bed_to_fasta/viewpoints.tsv",
    message: "Converting viewpoints BED to FASTA",
    shell: """
    bedtools getfasta -fi {input.genome:q} -bed {input.bed:q} -fo {output.fasta} -name 2> {log} &&
    cat {output.fasta} | sed -E 's/:+/-/g' > {output.fasta}.tmp &&
    mv {output.fasta}.tmp {output.fasta}
    """


rule fasta_index:
    input:
        fasta=OUTPUT_DIR + "/resources/viewpoints.fa",
    output:
        index=OUTPUT_DIR + "/resources/viewpoints.fa.fai",
    log: OUTPUT_DIR + "/logs/bed_to_fasta/index.log",
    benchmark: OUTPUT_DIR + "/.benchmark/bed_to_fasta/index.tsv",
    message: "Indexing viewpoints FASTA",
    shell: """
    samtools faidx {input.fasta} -o {output.index}
    """


rule exclusion_regions:
    input:
        bed=str(CONFIG.assay_config.mcc.viewpoints),
    output:
        bed=OUTPUT_DIR + "/resources/exclusion_regions.bed"
    params:
        genome=CONFIG.genome.chromosome_sizes,
        exclusion_zone=CONFIG.assay_config.mcc.exclusion_zone
    log: OUTPUT_DIR + "/logs/exclusion_regions.log"
    benchmark: OUTPUT_DIR + "/.benchmark/exclusion_regions.tsv",
    message: "Creating exclusion regions BED file",
    shell: """
    bedtools slop -i {input.bed:q} -g {params.genome:q}  -b {params.exclusion_zone} > {output.bed}
    """


rule minimap2_to_viewpoints:
    input:
        fq=OUTPUT_DIR + "/flashed/{sample}/{sample}.extendedFrags.fastq.gz",
        viewpoints=OUTPUT_DIR + "/resources/viewpoints.fa",
    output:
        bam=temp(OUTPUT_DIR + "/aligned/to_viewpoints/{sample}.bam"),
        bai=temp(OUTPUT_DIR + "/aligned/to_viewpoints/{sample}.bam.bai"),
    params:
        sort_options=format_samtools_sort_options(CONFIG.third_party_tools.samtools.sort.command_line_arguments),
    threads: 4
    resources:
        mem=lambda wildcards, threads, attempt: define_samtools_sort_memory_requested(CONFIG.third_party_tools.samtools.sort.command_line_arguments, threads=threads, initial_value=4, attempts=attempt, scale=SCALE_RESOURCES),
    container: CONTAINERS.SEQNADO_PIPELINE
    log: OUTPUT_DIR + "/logs/aligned/to_viewpoints/{sample}.log",
    benchmark: OUTPUT_DIR + "/.benchmark/aligned/to_viewpoints/{sample}.tsv",
    message: "Aligning reads to viewpoints for sample {wildcards.sample}",
    shell: """
    minimap2 -x sr -a -k 8 -w 1 --cs=long {input.viewpoints} {input.fq} 2> {log} |
    samtools view -h -b -o {output.bam} 2>> {log} &&
    samtools sort -@ {threads} {params.sort_options} -o {output.bam}.sorted {output.bam} 2>> {log} &&
    mv {output.bam}.sorted {output.bam} &&
    samtools index {output.bam}
    """ 
