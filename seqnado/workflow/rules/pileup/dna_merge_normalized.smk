from seqnado.workflow.helpers.common import names_to_constraint
from seqnado.workflow.helpers.common import (
    format_bamnado_options,
    define_memory_requested,
    define_time_requested,
    format_deeptools_options,
)
from seqnado.workflow.helpers.normalization import (
    get_scaling_factor_for_merged_group,
    get_norm_factor_spikein_for_merged_group,
)


if CONFIG.third_party_tools.deeptools is not None:
    rule bigwigs_deeptools_merged_scale:
        input:
            bam=OUTPUT_DIR + "/aligned/merged/{group}.bam",
            bai=OUTPUT_DIR + "/aligned/merged/{group}.bam.bai",
            scaling_factors=OUTPUT_DIR + "/resources/{scaling_method}/{group}_scaling_factors.tsv",
        output:
            bigwig=OUTPUT_DIR + "/bigwigs/deeptools/merged/" + DataScalingTechnique.PER_GROUP.value + "/{scaling_method}/{group}.bigWig",
        params:
            scale=lambda wc: get_scaling_factor_for_merged_group(wc, SAMPLE_GROUPINGS, OUTPUT_DIR),
            options=lambda wc: format_deeptools_options(
                wc,
                str(CONFIG.third_party_tools.deeptools.bam_coverage.command_line_arguments),
                INPUT_FILES,
                SAMPLE_GROUPINGS,
                raw_counts=True,
            ),
        threads: CONFIG.third_party_tools.deeptools.bam_coverage.threads
        resources:
            mem=lambda wildcards, attempt: define_memory_requested(initial_value=4, attempts=attempt, scale=SCALE_RESOURCES),
            runtime=lambda wildcards, attempt: define_time_requested(initial_value=4, attempts=attempt, scale=SCALE_RESOURCES),
        log: OUTPUT_DIR + "/logs/bigwigs/deeptools/merged/" + DataScalingTechnique.PER_GROUP.value + "/{scaling_method}/{group}.log",
        benchmark: OUTPUT_DIR + "/.benchmark/bigwigs/deeptools/merged/" + DataScalingTechnique.PER_GROUP.value + "/{scaling_method}/{group}.tsv",
        message: "Making {wildcards.scaling_method}-scaled merged bigWig with deeptools for group {wildcards.group}"
        wildcard_constraints:
            group=names_to_constraint(SAMPLE_GROUPINGS.get_grouping('consensus').group_names),
        shell:
            """
            bamCoverage -b {input.bam} -o {output.bigwig} --scaleFactor {params.scale} -p {threads} {params.options} > {log} 2>&1
            """

    rule bigwigs_deeptools_merged_spikein:
        input:
            bam=OUTPUT_DIR + "/aligned/merged/{group}.bam",
            bai=OUTPUT_DIR + "/aligned/merged/{group}.bam.bai",
            scaling_factors=OUTPUT_DIR + "/resources/{spikein_method}/normalisation_factors.json",
        output:
            bigwig=OUTPUT_DIR + "/bigwigs/deeptools/merged/spikein/{spikein_method}/{group}.bigWig",
        params:
            scale=lambda wc: get_norm_factor_spikein_for_merged_group(wc, SAMPLE_GROUPINGS, OUTPUT_DIR, negative=False),
            options=lambda wc: format_deeptools_options(
                wc,
                str(CONFIG.third_party_tools.deeptools.bam_coverage.command_line_arguments),
                INPUT_FILES,
                SAMPLE_GROUPINGS,
                raw_counts=True,
            ),
        threads: CONFIG.third_party_tools.deeptools.bam_coverage.threads
        resources:
            mem=lambda wildcards, attempt: define_memory_requested(initial_value=4, attempts=attempt, scale=SCALE_RESOURCES),
            runtime=lambda wildcards, attempt: define_time_requested(initial_value=4, attempts=attempt, scale=SCALE_RESOURCES),
        log: OUTPUT_DIR + "/logs/bigwigs/deeptools/merged/spikein/{spikein_method}/{group}.log",
        benchmark: OUTPUT_DIR + "/.benchmark/bigwigs/deeptools/merged/spikein/{spikein_method}/{group}.tsv",
        message: "Making spike-in normalized merged bigWig with deeptools for group {wildcards.group} using {wildcards.spikein_method}"
        wildcard_constraints:
            group=names_to_constraint(SAMPLE_GROUPINGS.get_grouping('consensus').group_names),
        shell:
            """
            bamCoverage -b {input.bam} -o {output.bigwig} --scaleFactor {params.scale} -p {threads} {params.options} > {log} 2>&1
            """


if CONFIG.third_party_tools.bamnado is not None:
    rule bigwigs_bamnado_merged_scale:
        input:
            bam=OUTPUT_DIR + "/aligned/merged/{group}.bam",
            bai=OUTPUT_DIR + "/aligned/merged/{group}.bam.bai",
            scaling_factors=OUTPUT_DIR + "/resources/{scaling_method}/{group}_scaling_factors.tsv",
        output:
            bigwig=OUTPUT_DIR + "/bigwigs/bamnado/merged/" + DataScalingTechnique.PER_GROUP.value + "/{scaling_method}/{group}.bigWig",
        params:
            scale=lambda wc: get_scaling_factor_for_merged_group(wc, SAMPLE_GROUPINGS, OUTPUT_DIR),
            options=format_bamnado_options(CONFIG.third_party_tools.bamnado.bam_coverage.command_line_arguments, raw_counts=True),
        threads: CONFIG.third_party_tools.bamnado.bam_coverage.threads
        resources:
            mem=lambda wildcards, attempt: define_memory_requested(initial_value=4, attempts=attempt, scale=SCALE_RESOURCES),
            runtime=lambda wildcards, attempt: define_time_requested(initial_value=4, attempts=attempt, scale=SCALE_RESOURCES),
        container: CONTAINERS.BAMNADO
        log: OUTPUT_DIR + "/logs/bigwigs/bamnado/merged/" + DataScalingTechnique.PER_GROUP.value + "/{scaling_method}/{group}.log",
        benchmark: OUTPUT_DIR + "/.benchmark/bigwigs/bamnado/merged/" + DataScalingTechnique.PER_GROUP.value + "/{scaling_method}/{group}.tsv",
        message: "Making {wildcards.scaling_method}-scaled merged bigWig with bamnado for group {wildcards.group}"
        wildcard_constraints:
            group=names_to_constraint(SAMPLE_GROUPINGS.get_grouping('consensus').group_names),
        shell:
            """
            export RAYON_NUM_THREADS={threads}
            bamnado bam-coverage {params.options} --scale-factor={params.scale} -b {input.bam} -o {output.bigwig} > {log} 2>&1
            """

    rule bigwigs_bamnado_merged_spikein:
        input:
            bam=OUTPUT_DIR + "/aligned/merged/{group}.bam",
            bai=OUTPUT_DIR + "/aligned/merged/{group}.bam.bai",
            scaling_factors=OUTPUT_DIR + "/resources/{spikein_method}/normalisation_factors.json",
        output:
            bigwig=OUTPUT_DIR + "/bigwigs/bamnado/merged/spikein/{spikein_method}/{group}.bigWig",
        params:
            scale=lambda wc: get_norm_factor_spikein_for_merged_group(wc, SAMPLE_GROUPINGS, OUTPUT_DIR, negative=False),
            options=format_bamnado_options(CONFIG.third_party_tools.bamnado.bam_coverage.command_line_arguments, raw_counts=True),
        threads: CONFIG.third_party_tools.bamnado.bam_coverage.threads
        resources:
            mem=lambda wildcards, attempt: define_memory_requested(initial_value=4, attempts=attempt, scale=SCALE_RESOURCES),
            runtime=lambda wildcards, attempt: define_time_requested(initial_value=4, attempts=attempt, scale=SCALE_RESOURCES),
        container: CONTAINERS.BAMNADO
        log: OUTPUT_DIR + "/logs/bigwigs/bamnado/merged/spikein/{spikein_method}/{group}.log",
        benchmark: OUTPUT_DIR + "/.benchmark/bigwigs/bamnado/merged/spikein/{spikein_method}/{group}.tsv",
        message: "Making spike-in normalized merged bigWig with bamnado for group {wildcards.group} using {wildcards.spikein_method}"
        wildcard_constraints:
            group=names_to_constraint(SAMPLE_GROUPINGS.get_grouping('consensus').group_names),
        shell:
            """
            export RAYON_NUM_THREADS={threads}
            bamnado bam-coverage {params.options} --scale-factor={params.scale} -b {input.bam} -o {output.bigwig} > {log} 2>&1
            """
