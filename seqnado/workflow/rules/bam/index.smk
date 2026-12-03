from seqnado.workflow.helpers.common import define_samtools_sort_memory_requested, format_samtools_sort_options
from seqnado.workflow.helpers.common import define_time_requested, define_memory_requested, get_read_count_flags


rule bam_sort:
    input:
        bam=OUTPUT_DIR + "/aligned/raw/{sample}.bam",
    output:
        bam=temp(OUTPUT_DIR + "/aligned/sorted/{sample}.bam"),
    resources:
        mem=lambda wildcards, threads, attempt: define_samtools_sort_memory_requested(CONFIG.third_party_tools.samtools.sort.command_line_arguments, threads=threads, initial_value=16, attempts=attempt, scale=SCALE_RESOURCES),
        runtime=lambda wildcards, attempt: define_time_requested(initial_value=1, attempts=attempt, scale=SCALE_RESOURCES),
    container: CONTAINERS.SEQNADO_PIPELINE
    params:
        sort_options=format_samtools_sort_options(CONFIG.third_party_tools.samtools.sort.command_line_arguments),
    threads: CONFIG.third_party_tools.samtools.sort.threads
    log: OUTPUT_DIR + "/logs/alignment_post_process/{sample}_sort.log",
    benchmark: OUTPUT_DIR + "/.benchmark/alignment_post_process/{sample}_sort.tsv",
    message: "Sorting aligned BAM for sample {wildcards.sample} using samtools",
    shell: f"""
    samtools sort {{input.bam}} -@ {{threads}} {{params.sort_options}} -o {{output.bam}} >> {{log}} 2>&1 
    """

rule bam_sort_by_qname:
    input:
        bam=OUTPUT_DIR + "/aligned/sorted/{sample}.bam",
    output:
        bam=temp(OUTPUT_DIR + "/aligned/sorted_by_qname/{sample}.bam"),
    resources:
        mem=lambda wildcards, threads, attempt: define_samtools_sort_memory_requested(CONFIG.third_party_tools.samtools.sort.command_line_arguments, threads=threads, initial_value=4, attempts=attempt, scale=SCALE_RESOURCES),
        runtime=lambda wildcards, attempt: define_time_requested(initial_value=2, attempts=attempt, scale=SCALE_RESOURCES),
    params:
        sort_options=format_samtools_sort_options(CONFIG.third_party_tools.samtools.sort.command_line_arguments),
    threads: CONFIG.third_party_tools.samtools.sort.threads
    container: CONTAINERS.SEQNADO_PIPELINE
    log: OUTPUT_DIR + "/logs/alignment_post_process/{sample}_filter_qname.log",
    benchmark: OUTPUT_DIR + "/.benchmark/alignment_post_process/{sample}_filter_qname.tsv",
    message: "Sorting aligned BAM by QNAME for sample {wildcards.sample} using samtools",
    shell: f"""
    samtools sort -n {{input.bam}} -@ {{threads}} {{params.sort_options}} -o {{output.bam}} >> {{log}} 2>&1 
    """


rule bam_index:
    input:
        bam=OUTPUT_DIR + "/aligned/sorted/{sample}.bam",
    output:
        bai=temp(OUTPUT_DIR + "/aligned/sorted/{sample}.bam.bai"),
    threads: 1
    resources:
        mem=lambda wildcards, attempt: define_memory_requested(initial_value=2, attempts=attempt, scale=SCALE_RESOURCES),
        runtime=lambda wildcards, attempt: define_time_requested(initial_value=2, attempts=attempt, scale=SCALE_RESOURCES),
    container: CONTAINERS.SEQNADO_PIPELINE
    log: OUTPUT_DIR + "/logs/alignment_post_process/{sample}_index.log",
    benchmark: OUTPUT_DIR + "/.benchmark/alignment_post_process/{sample}_index.tsv",
    message: "Indexing aligned BAM for sample {wildcards.sample} using samtools",
    shell: f"""
    samtools index -@ {{threads}} -b {{input.bam}} >> {{log}} 2>&1
    """

rule bam_move_to_final_location:
    input:
        bam=lambda wildcards: OUTPUT_DIR + f"/mcc/replicates/{wildcards.sample}/{wildcards.sample}.bam" if ASSAY == Assay.MCC else OUTPUT_DIR + f"/aligned/filtered/{wildcards.sample}.bam",
        bai=lambda wildcards: OUTPUT_DIR + f"/mcc/replicates/{wildcards.sample}/{wildcards.sample}.bam.bai" if ASSAY == Assay.MCC else OUTPUT_DIR + f"/aligned/filtered/{wildcards.sample}.bam.bai",
    output:
        bam=OUTPUT_DIR + "/aligned/{sample,[A-Za-z\\d\\-_]+}.bam",
        bai=OUTPUT_DIR + "/aligned/{sample,[A-Za-z\\d\\-_]+}.bam.bai",
    params:
        read_log=read_log_shared_path(OUTPUT_DIR, "{sample}"),
        log_entity="{sample}",
        count_flags=lambda wildcards: get_read_count_flags(wildcards, INPUT_FILES),
    resources:
        mem=lambda wildcards, attempt: define_memory_requested(initial_value=1, attempts=attempt, scale=SCALE_RESOURCES),
        runtime=lambda wildcards, attempt: define_time_requested(initial_value=1, attempts=attempt, scale=SCALE_RESOURCES),
    container: CONTAINERS.SEQNADO_PIPELINE
    log: OUTPUT_DIR + "/logs/alignment_post_process/{sample}_final.log",
    benchmark: OUTPUT_DIR + "/.benchmark/alignment_post_process/{sample}_final.tsv",
    message: "Moving final BAM for sample {wildcards.sample} to final location",
    shell: f"""
    before=$(samtools view -c {{params.count_flags}} {{input.bam}}) &&
    cp {{input.bam}} {{output.bam}} >> {{log}} 2>&1 &&
    cp {{input.bai}} {{output.bai}} >> {{log}} 2>&1 &&
    after=$(samtools view -c {{params.count_flags}} {{output.bam}}) &&
    {emit_read_logs("Finalise", "{params.log_entity}", "{params.read_log}")}
    """
