from seqnado.workflow.helpers.common import names_to_constraint


rule tag_directory:
    input:
        bam=OUTPUT_DIR + "/aligned/{sample}.bam",
    output:
        homer_tag_directory=directory(OUTPUT_DIR + "/tag_dirs/{sample}"),
    wildcard_constraints:
        sample=r"(?!merged/).*",
    params:
        options=str(
            CONFIG.third_party_tools.homer.make_tag_directory.command_line_arguments
        ) if CONFIG.third_party_tools.homer else "",
    resources:
        mem=lambda wildcards, attempt: define_memory_requested(
            initial_value=4, attempts=attempt, scale=SCALE_RESOURCES
        ),
        runtime=lambda wildcards, attempt: define_time_requested(
            initial_value=2, attempts=attempt, scale=SCALE_RESOURCES
        ),
    container:
        CONTAINERS.SEQNADO_PIPELINE
    log:
        OUTPUT_DIR + "/logs/homer/maketagdirectory_{sample}.log",
    benchmark:
        OUTPUT_DIR + "/.benchmark/homer/maketagdirectory_{sample}.tsv"
    message:
        "Making tag directory with HOMER for sample {wildcards.sample}"
    shell:
        """
    makeTagDirectory {output.homer_tag_directory} {input.bam} {params.options} > {log} 2>&1
    """

rule tag_directory_merged:
    input:
        bam=OUTPUT_DIR + "/aligned/merged/{group}.bam",
    output:
        homer_tag_directory=directory(OUTPUT_DIR + "/tag_dirs/merged/" + DataScalingTechnique.PER_SAMPLE.value + "/{group}"),
    params:
        options=str(
            CONFIG.third_party_tools.homer.make_tag_directory.command_line_arguments
        ) if CONFIG.third_party_tools.homer else "",
    resources:
        mem=lambda wildcards, attempt: define_memory_requested(
            initial_value=4, attempts=attempt, scale=SCALE_RESOURCES
        ),
        runtime=lambda wildcards, attempt: define_time_requested(
            initial_value=2, attempts=attempt, scale=SCALE_RESOURCES
        ),
    container:
        CONTAINERS.SEQNADO_PIPELINE
    log:
        OUTPUT_DIR + "/logs/homer/maketagdirectory/merged/{group}.log",
    benchmark:
        OUTPUT_DIR + "/.benchmark/homer/maketagdirectory/merged/{group}.tsv"
    message:
        "Making tag directory with HOMER for merged sample {wildcards.group}"
    wildcard_constraints:
        group=names_to_constraint(SAMPLE_GROUPINGS.get_grouping('consensus').group_names),
    shell:
        """
        makeTagDirectory {output.homer_tag_directory} {input.bam} {params.options} > {log} 2>&1
        """



ruleorder: tag_directory > tag_directory_merged
