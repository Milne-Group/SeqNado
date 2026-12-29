from seqnado.workflow.helpers.common import names_to_constraint
from seqnado import GroupScalingMethod
from seqnado.workflow.helpers.bam import get_bam_files_for_scaling_group
from seqnado.workflow.helpers.common import define_time_requested, define_memory_requested


rule bamnado_scaling_factors:
    input:
        bam=lambda wc: get_bam_files_for_scaling_group(wc, SAMPLE_GROUPINGS, OUTPUT_DIR),
        bai=lambda wc: [b + ".bai" for b in get_bam_files_for_scaling_group(wc, SAMPLE_GROUPINGS, OUTPUT_DIR)],
    output:
        scaling_factors=OUTPUT_DIR + "/resources/{scaling_method}/{group}_scaling_factors.tsv",
    params:
        bams=lambda wc, input: " ".join(f"-b {b}" for b in input.bam),
        options=str(CONFIG.third_party_tools.bamnado.bam_normalize.command_line_arguments),
    threads: CONFIG.third_party_tools.bamnado.bam_normalize.threads
    wildcard_constraints:
        scaling_method=names_to_constraint(m.value for m in GroupScalingMethod),
        group=names_to_constraint(
            {
                *SAMPLE_GROUPINGS.get_grouping("scaling").group_names,
                *SAMPLE_GROUPINGS.get_grouping("consensus").group_names,
            }
        ),
    resources:
        mem=lambda wildcards, attempt: define_memory_requested(initial_value=2, attempts=attempt, scale=SCALE_RESOURCES),
        runtime=lambda wildcards, attempt: define_time_requested(initial_value=1, attempts=attempt, scale=SCALE_RESOURCES),
    container: CONTAINERS.BAMNADO
    log:
        OUTPUT_DIR + "/logs/normalization/{scaling_method}/{group}_scaling_factors.log"
    benchmark:
        OUTPUT_DIR + "/.benchmark/normalization/{scaling_method}/{group}_scaling_factors.tsv"
    message:
        "Calculating {wildcards.scaling_method} scaling factors for group {wildcards.group}"
    shell: """
    bamnado bam-normalize {params.bams} --method {wildcards.scaling_method} --format tsv {params.options} -o {output.scaling_factors} > {log} 2>&1
    """
