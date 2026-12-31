from seqnado.workflow.helpers.common import names_to_constraint
from seqnado.workflow.helpers.common import format_bamnado_options
import itertools
from seqnado.workflow.helpers.mcc import (
    get_n_cis_scaling_factor,
    get_mcc_bam_files_for_merge,
)


rule bigwigs_mcc_replicates:
    input:
        bam=OUTPUT_DIR + "/mcc/replicates/{sample}/{sample}.bam",
        bai=OUTPUT_DIR + "/mcc/replicates/{sample}/{sample}.bam.bai",
        excluded_regions=OUTPUT_DIR + "/resources/exclusion_regions.bed",
        cis_or_trans_stats=OUTPUT_DIR
        + "/resources/replicates/{sample}_ligation_stats.json",
    output:
        bigwig=OUTPUT_DIR + "/bigwigs/mcc/replicates/{sample}_{viewpoint_group}.bigWig",
    params:
        options=format_bamnado_options(CONFIG.third_party_tools.bamnado.bam_coverage.command_line_arguments, raw_counts=True),
        scale_factor=lambda wc: get_n_cis_scaling_factor(wc, OUTPUT_DIR=OUTPUT_DIR),
    log:
        OUTPUT_DIR + "/logs/bigwig/{sample}_{viewpoint_group}.log",
    benchmark:
        OUTPUT_DIR + "/.benchmark/bigwig/{sample}_{viewpoint_group}.tsv",
    container:
        CONTAINERS.BAMNADO,
    message:
        "Generating bigWig for MCC sample {wildcards.sample} and viewpoint group {wildcards.viewpoint_group}",
    threads: 8,
    shell:
        """
    export RAYON_NUM_THREADS={threads} &&
    bamnado \
    bam-coverage \
    -b {input.bam} \
    -o {output.bigwig} \
    --scale-factor={params.scale_factor} \
    --blacklisted-locations {input.excluded_regions} \
    --min-mapq 0 \
    --filter-tag VP \
    --filter-tag-value {wildcards.viewpoint_group} \
    {params.options} > {log} 2>&1
    """


use rule bigwigs_mcc_replicates as bigwigs_mcc_grouped_norm with:
    input:
        bam=OUTPUT_DIR + "/mcc/{group}/{group}.bam",
        bai=OUTPUT_DIR + "/mcc/{group}/{group}.bam.bai",
        excluded_regions=OUTPUT_DIR + "/resources/exclusion_regions.bed",
        cis_or_trans_stats=OUTPUT_DIR + "/resources/{group}_ligation_stats.json",
    output:
        bigwig=OUTPUT_DIR + "/bigwigs/mcc/n_cis/{group}_{viewpoint_group}.bigWig",
    wildcard_constraints:
        group=names_to_constraint(SAMPLE_GROUPINGS.get_grouping("consensus").group_names),
        viewpoint_group=names_to_constraint(VIEWPOINT_TO_GROUPED_VIEWPOINT.values()),
    params:
        scale_factor=lambda wc: get_n_cis_scaling_factor(wc, OUTPUT_DIR=OUTPUT_DIR),
        options=format_bamnado_options(CONFIG.third_party_tools.bamnado.bam_coverage.command_line_arguments, raw_counts=True),
    log:
        OUTPUT_DIR + "/logs/bigwig/{group}_{viewpoint_group}_n_cis.log",
    benchmark:
        OUTPUT_DIR + "/.benchmark/bigwig/{group}_{viewpoint_group}_n_cis.tsv",
    message:
        "Generating n_cis normalized bigWig for MCC group {wildcards.group} and viewpoint group {wildcards.viewpoint_group}",
    container:
        CONTAINERS.BAMNADO,


use rule bigwigs_mcc_replicates as bigwigs_mcc_grouped_raw with:
    input:
        bam=OUTPUT_DIR + "/mcc/{group}/{group}.bam",
        bai=OUTPUT_DIR + "/mcc/{group}/{group}.bam.bai",
        excluded_regions=OUTPUT_DIR + "/resources/exclusion_regions.bed",
    output:
        bigwig=OUTPUT_DIR + "/bigwigs/mcc/{group}_{viewpoint_group}.bigWig",
    params:
        scale_factor=1,
        options=format_bamnado_options(CONFIG.third_party_tools.bamnado.bam_coverage.command_line_arguments, raw_counts=True),
    wildcard_constraints:
        group=names_to_constraint(SAMPLE_GROUPINGS.get_grouping("consensus").group_names),
        viewpoint_group=names_to_constraint(VIEWPOINT_TO_GROUPED_VIEWPOINT.values()),
    log:
        OUTPUT_DIR + "/logs/bigwig/{group}_{viewpoint_group}_" + DataScalingTechnique.PER_SAMPLE.value + ".log",
    benchmark:
        OUTPUT_DIR + "/.benchmark/bigwig/{group}_{viewpoint_group}_" + DataScalingTechnique.PER_SAMPLE.value + ".tsv",
    container:
        CONTAINERS.BAMNADO,
    message:
        "Generating per-sample bigWig for MCC group {wildcards.group} and viewpoint group {wildcards.viewpoint_group}"


rule confirm_bigwigs_generated:
    input:
        replicates=expand(
            OUTPUT_DIR + "/bigwigs/mcc/replicates/{sample}_{viewpoint_group}.bigWig",
            sample=SAMPLE_NAMES,
            viewpoint_group=VIEWPOINT_TO_GROUPED_VIEWPOINT.values(),
        ) if CONFIG.assay_config.mcc.create_replicate_bigwigs else [],
        n_cis_consensus=expand(
            OUTPUT_DIR + "/bigwigs/mcc/n_cis/{group}_{viewpoint_group}.bigWig",
            group=SAMPLE_GROUPINGS.get_grouping("consensus").group_names,
            viewpoint_group=VIEWPOINT_TO_GROUPED_VIEWPOINT.values(),
        ),
        per_sample_consensus=expand(
            OUTPUT_DIR + "/bigwigs/mcc/{group}_{viewpoint_group}.bigWig",
            group=SAMPLE_GROUPINGS.get_grouping("consensus").group_names,
            viewpoint_group=VIEWPOINT_TO_GROUPED_VIEWPOINT.values(),
        ),
        subtractions=[
            str(Path(OUTPUT_DIR) / f"bigwigs/mcc/subtractions/{group1}_vs_{group2}_{viewpoint_group}.bigWig")
            for group1, group2 in itertools.product(
                SAMPLE_GROUPINGS.get_grouping("condition").group_names,
                SAMPLE_GROUPINGS.get_grouping("condition").group_names,
            )
            if group1 != group2
            for viewpoint_group in VIEWPOINT_TO_GROUPED_VIEWPOINT.values()
        ] if (
            getattr(CONFIG.assay_config.bigwigs, "perform_comparisons", False)
            and len(SAMPLE_GROUPINGS.get_grouping("condition").group_names) >= 2
        ) else [],
    output:
        touch(temp(OUTPUT_DIR + "/bigwigs/mcc/.mcc_bigwigs_generated.txt")),
    message:
        "Confirming all MCC bigWigs have been generated"
    log:
        OUTPUT_DIR + "/logs/mcc/mcc_bigwigs_generated.log",
    benchmark:
        OUTPUT_DIR + "/.benchmark/mcc/mcc_bigwigs_generated.tsv",
    shell:
        """
        touch {output}
        echo "MCC bigWigs generated." > {log}
        """
