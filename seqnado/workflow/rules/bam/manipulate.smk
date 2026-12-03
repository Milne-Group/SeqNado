from seqnado.workflow.helpers.common import define_samtools_sort_memory_requested, format_samtools_sort_options
from seqnado.workflow.helpers.common import define_time_requested, define_memory_requested, get_read_count_flags

if CONFIG.shift_for_tn5_insertion:
    rule bam_shift_atac_alignments:
        input:
            bam=OUTPUT_DIR + "/aligned/duplicates_removed/{sample}.bam",
            bai=OUTPUT_DIR + "/aligned/duplicates_removed/{sample}.bam.bai",
        output:
            tmp=temp(OUTPUT_DIR + "/aligned/shifted_for_tn5_insertion/{sample}.bam.tmp"),
        params:
            read_log=read_log_shared_path(OUTPUT_DIR, "{sample}"),
            count_flags=lambda wildcards: get_read_count_flags(wildcards, INPUT_FILES),
        resources:
            mem=lambda wildcards, attempt: define_memory_requested(initial_value=3, attempts=attempt, scale=SCALE_RESOURCES),
            runtime=lambda wildcards, attempt: define_time_requested(initial_value=2, attempts=attempt, scale=SCALE_RESOURCES),
        threads: 1
        container: CONTAINERS.BAMNADO
        log: OUTPUT_DIR + "/logs/alignment_post_process/{sample}_atac_shift.log",
        benchmark: OUTPUT_DIR + "/.benchmark/alignment_post_process/{sample}_atac_shift_modify.tsv",
        message: "Shifting ATAC-seq alignments for sample {wildcards.sample} using bamnado",
        shell: """
        echo "Shifting ATAC-seq alignments with bamnado" > {log} 2>&1 &&
        mkdir -p $(dirname {log}) &&
        mkdir -p $(dirname {output.tmp}) &&
        bamnado modify --input {input.bam} --output {output.tmp} --tn5-shift >> {log} 2>&1
        """

    rule bam_sort_and_index_shifted:
        input:
            tmp=OUTPUT_DIR + "/aligned/shifted_for_tn5_insertion/{sample}.bam.tmp",
            bam_before=OUTPUT_DIR + "/aligned/duplicates_removed/{sample}.bam",
        output:
            bam=temp(OUTPUT_DIR + "/aligned/shifted_for_tn5_insertion/{sample}.bam"),
            bai=temp(OUTPUT_DIR + "/aligned/shifted_for_tn5_insertion/{sample}.bam.bai"),
        params:
            sort_options=format_samtools_sort_options(CONFIG.third_party_tools.samtools.sort.command_line_arguments),
            read_log=read_log_shared_path(OUTPUT_DIR, "{sample}"),
            count_flags=lambda wildcards: get_read_count_flags(wildcards, INPUT_FILES),
        threads: CONFIG.third_party_tools.samtools.sort.threads
        resources:
            mem=lambda wildcards, threads, attempt: define_samtools_sort_memory_requested(CONFIG.third_party_tools.samtools.sort.command_line_arguments, threads=threads, initial_value=8, attempts=attempt, scale=SCALE_RESOURCES),
            runtime=lambda wildcards, attempt: define_time_requested(initial_value=1, attempts=attempt, scale=SCALE_RESOURCES),
        container: CONTAINERS.SEQNADO_PIPELINE
        log: OUTPUT_DIR + "/logs/alignment_post_process/{sample}_atac_shift_sort.log",
        benchmark: OUTPUT_DIR + "/.benchmark/alignment_post_process/{sample}_atac_shift.tsv",
        message: "Sorting and indexing shifted ATAC-seq alignments for sample {wildcards.sample}",
        shell: f"""
        echo "Sorting and indexing shifted ATAC-seq alignments" > {{log}} 2>&1 &&
        before=$(samtools view -c {{params.count_flags}} {{input.bam_before}}) &&
        samtools sort {{input.tmp}} -@ {{threads}} {{params.sort_options}} -o {{output.bam}} >> {{log}} 2>&1 &&
        samtools index {{output.bam}} >> {{log}} 2>&1 &&
        after=$(samtools view -c {{params.count_flags}} {{output.bam}}) &&
        {emit_read_logs("ATAC Shift", "{wildcards.sample}", "{params.read_log}")}
        """

else:
    rule bam_move_to_temp_location:
        input:
            bam=OUTPUT_DIR + "/aligned/duplicates_removed/{sample}.bam",
            bai=OUTPUT_DIR + "/aligned/duplicates_removed/{sample}.bam.bai",
        output:
            bam=temp(OUTPUT_DIR + "/aligned/shifted_for_tn5_insertion/{sample}.bam"),
            bai=temp(
                OUTPUT_DIR + "/aligned/shifted_for_tn5_insertion/{sample}.bam.bai"
            ),
        params:
            read_log=read_log_shared_path(OUTPUT_DIR, "{sample}"),
            count_flags=lambda wildcards: get_read_count_flags(wildcards, INPUT_FILES),
        threads: 1
        container: CONTAINERS.SEQNADO_PIPELINE
        log: OUTPUT_DIR + "/logs/alignment_post_process/{sample}_atac_shift.log",
        benchmark: OUTPUT_DIR + "/.benchmark/alignment_post_process/{sample}_atac_shift.tsv",
        message: "Skipping ATAC-seq shift for sample {wildcards.sample}",
        shell: f"""
        echo "Skipping ATAC-seq shift" > {{log}} 2>&1 &&
        before=$(samtools view -c {{params.count_flags}} {{input.bam}}) &&
        cp {{input.bam}} {{output.bam}} >> {{log}} 2>&1 &&
        cp {{input.bai}} {{output.bai}} >> {{log}} 2>&1 &&
        after=$(samtools view -c {{params.count_flags}} {{output.bam}}) &&
        {emit_read_logs("ATAC Shift", "{wildcards.sample}", "{params.read_log}")}
        """
