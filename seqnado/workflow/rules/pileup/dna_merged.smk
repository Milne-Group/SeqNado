from seqnado.workflow.helpers.common import names_to_constraint
from seqnado.workflow.helpers.common import define_time_requested, define_memory_requested, format_deeptools_options

if CONFIG.third_party_tools.bamnado is not None:
    rule bigwigs_bamnado_merged:
        input:
            bam=OUTPUT_DIR + "/aligned/merged/{group}.bam",
            bai=OUTPUT_DIR + "/aligned/merged/{group}.bam.bai",
        output:
            bigwig=OUTPUT_DIR + "/bigwigs/bamnado/merged/" + DataScalingTechnique.PER_SAMPLE.value + "/{group}.bigWig",
        params:
            options=str(
                CONFIG.third_party_tools.bamnado.bam_coverage.command_line_arguments
            ),
        resources:
            mem=lambda wildcards, attempt: define_memory_requested(initial_value=4, attempts=attempt, scale=SCALE_RESOURCES),
            runtime=lambda wildcards, attempt: define_time_requested(initial_value=6, attempts=attempt, scale=SCALE_RESOURCES),
        threads:
            CONFIG.third_party_tools.bamnado.bam_coverage.threads,
        container: CONTAINERS.BAMNADO
        log: OUTPUT_DIR + "/logs/bigwigs/bamnado/merged/{group}.log",
        benchmark: OUTPUT_DIR + "/.benchmark/bigwigs/bamnado/merged/{group}.tsv",
        message: "Making bigWig with bamnado for merged sample {wildcards.group}"
        wildcard_constraints:
            group=names_to_constraint(SAMPLE_GROUPINGS.get_grouping('consensus').group_names),
        shell:
            """
            export RAYON_NUM_THREADS={threads}
            bamnado bam-coverage {params.options} -b {input.bam} -o {output.bigwig} > {log} 2>&1
            """


if CONFIG.third_party_tools.deeptools is not None:
    rule bigwigs_deeptools_merged:
        input:
            bam=OUTPUT_DIR + "/aligned/merged/{group}.bam",
            bai=OUTPUT_DIR + "/aligned/merged/{group}.bam.bai",
        output:
            bigwig=OUTPUT_DIR + "/bigwigs/deeptools/merged/" + DataScalingTechnique.PER_SAMPLE.value + "/{group}.bigWig",
        params:
           options=lambda wildcards: format_deeptools_options(
               wildcards,
               str(CONFIG.third_party_tools.deeptools.bam_coverage.command_line_arguments),
               INPUT_FILES,
               SAMPLE_GROUPINGS,
           ),
        resources:
            mem=lambda wildcards, attempt: define_memory_requested(initial_value=4, attempts=attempt, scale=SCALE_RESOURCES),
            runtime=lambda wildcards, attempt: define_time_requested(initial_value=4, attempts=attempt, scale=SCALE_RESOURCES),
        threads:
            CONFIG.third_party_tools.deeptools.bam_coverage.threads,
        container: CONTAINERS.SEQNADO_PIPELINE
        log: OUTPUT_DIR + "/logs/bigwigs/deeptools/merged/{group}.log",
        benchmark: OUTPUT_DIR + "/.benchmark/bigwigs/deeptools/merged/{group}.tsv",
        message: "Making bigWig with deeptools for merged sample {wildcards.group}"
        wildcard_constraints:
            group=names_to_constraint(SAMPLE_GROUPINGS.get_grouping('consensus').group_names),
        shell:
            """
            bamCoverage {params.options} -p {threads} -b {input.bam} -o {output.bigwig} > {log} 2>&1
            """


if CONFIG.third_party_tools.homer is not None:
    rule bigwigs_homer_merged:
        input:
            homer_tag_directory=OUTPUT_DIR + "/tag_dirs/merged/" + DataScalingTechnique.PER_SAMPLE.value + "/{group}",
        output:
            homer_bigwig=OUTPUT_DIR + "/bigwigs/homer/merged/" + DataScalingTechnique.PER_SAMPLE.value + "/{group}.bigWig",
        params:
            genome_name=CONFIG.genome.name,
            genome_chrom_sizes=CONFIG.genome.chromosome_sizes,
            options=str(CONFIG.third_party_tools.homer.make_bigwig.command_line_arguments),
            outdir=OUTPUT_DIR + "/bigwigs/homer/merged/" + DataScalingTechnique.PER_SAMPLE.value + "/",
            temp_bw=lambda wc, output: output.homer_bigwig.replace(
                ".bigWig", ".ucsc.bigWig"
            ),
        container:
            CONTAINERS.SEQNADO_PIPELINE
        resources:
            mem=lambda wildcards, attempt: define_memory_requested(
                initial_value=4, attempts=attempt, scale=SCALE_RESOURCES
            ),
            runtime=lambda wildcards, attempt: define_time_requested(
                initial_value=2, attempts=attempt, scale=SCALE_RESOURCES
            ),
        log:
            OUTPUT_DIR + "/logs/homer/makebigwigs/merged/{group}.log",
        benchmark:
            OUTPUT_DIR + "/.benchmark/homer/makebigwigs/merged/{group}.tsv"
        message:
            "Making bigWig with HOMER for merged sample {wildcards.group}"
        wildcard_constraints:
            group=names_to_constraint(SAMPLE_GROUPINGS.get_grouping('consensus').group_names),
        shell:
            """
            makeBigWig.pl {input.homer_tag_directory} {params.genome_name} -chromSizes {params.genome_chrom_sizes:q} -url INSERT_URL -webdir {params.outdir} {params.options} > {log} 2>&1 &&
            mv {params.temp_bw} {output.homer_bigwig}
            """
