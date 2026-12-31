from seqnado.workflow.helpers.common import format_bamnado_options, format_deeptools_options

rule bigwigs_deeptools_rna_plus:
    input:
        bam=OUTPUT_DIR + "/aligned/{sample}.bam",
        bai=OUTPUT_DIR + "/aligned/{sample}.bam.bai",
    output:
        bigwig=OUTPUT_DIR + "/bigwigs/deeptools/" + DataScalingTechnique.PER_SAMPLE.value + "/{sample}_plus.bigWig",
    params:
        options=str(CONFIG.third_party_tools.deeptools.bam_coverage.command_line_arguments),
    threads: CONFIG.third_party_tools.deeptools.bam_coverage.threads
    resources:
        mem=lambda wildcards, attempt: define_memory_requested(initial_value=2, attempts=attempt, scale=SCALE_RESOURCES),
        runtime=lambda wildcards, attempt: define_time_requested(initial_value=4, attempts=attempt, scale=SCALE_RESOURCES),
    container: CONTAINERS.SEQNADO_PIPELINE
    log: OUTPUT_DIR + "/logs/pileups/deeptools/" + DataScalingTechnique.PER_SAMPLE.value + "/{sample}_plus.log",
    benchmark: OUTPUT_DIR + "/.benchmark/deeptools/makebigwigs_{sample}_plus.tsv",
    message: "Making plus strand bigWig with deeptools for sample {wildcards.sample}"
    shell: """
    bamCoverage {params.options} -p {threads} --filterRNAstrand forward -b {input.bam} -o {output.bigwig} > {log} 2>&1
    """


rule bigwigs_deeptools_rna_minus:
    input:
        bam=OUTPUT_DIR + "/aligned/{sample}.bam",
        bai=OUTPUT_DIR + "/aligned/{sample}.bam.bai",
    output:
        bigwig=OUTPUT_DIR + "/bigwigs/deeptools/" + DataScalingTechnique.PER_SAMPLE.value + "/{sample}_minus.bigWig",
    params:
        options=str(CONFIG.third_party_tools.deeptools.bam_coverage.command_line_arguments),
    threads: CONFIG.third_party_tools.deeptools.bam_coverage.threads
    resources:
        mem=lambda wildcards, attempt: define_memory_requested(initial_value=2, attempts=attempt, scale=SCALE_RESOURCES),
        runtime=lambda wildcards, attempt: define_time_requested(initial_value=4, attempts=attempt, scale=SCALE_RESOURCES),
    container: CONTAINERS.SEQNADO_PIPELINE
    log: OUTPUT_DIR + "/logs/pileups/deeptools/" + DataScalingTechnique.PER_SAMPLE.value + "/{sample}_minus.log",
    benchmark: OUTPUT_DIR + "/.benchmark/deeptools/makebigwigs_{sample}_minus.tsv",
    message: "Making minus strand bigWig with deeptools for sample {wildcards.sample}"
    shell: """
    bamCoverage {params.options} -p {threads} -b {input.bam} -o {output.bigwig} --filterRNAstrand reverse --scaleFactor -1 > {log} 2>&1
    """

rule bigwigs_homer_rna:
    input:
        homer_tag_directory=OUTPUT_DIR + "/tag_dirs/{sample}",
    output:
        bw_plus=OUTPUT_DIR + "/bigwigs/homer/" + DataScalingTechnique.PER_SAMPLE.value + "/{sample}_plus.bigWig",
        bw_minus=OUTPUT_DIR + "/bigwigs/homer/" + DataScalingTechnique.PER_SAMPLE.value + "/{sample}_minus.bigWig",
    params:
        genome_name=CONFIG.genome.name,
        genome_chrom_sizes=CONFIG.genome.chromosome_sizes,
        options=str(CONFIG.third_party_tools.homer.make_bigwig.command_line_arguments),
        outdir=OUTPUT_DIR + "/bigwigs/homer/" + DataScalingTechnique.PER_SAMPLE.value + "/",
        temp_bw_plus=lambda wc, output: output.bw_plus.replace(
            "_plus.bigWig", "pos.ucsc.bigWig"
        ),
        temp_bw_minus=lambda wc, output: output.bw_minus.replace(
            "_minus.bigWig", "neg.ucsc.bigWig"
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
        OUTPUT_DIR + "/logs/homer/makebigwigs_{sample}.log",
    benchmark:
        OUTPUT_DIR + "/.benchmark/homer/makebigwigs_{sample}.tsv"
    message:
        "Making bigWig with HOMER for sample {wildcards.sample}"
    shell:
        """
    makeBigWig.pl {input.homer_tag_directory} {params.genome_name} -chromSizes {params.genome_chrom_sizes:q} -url INSERT_URL -webdir {params.outdir} -strand separate {params.options} > {log} 2>&1 &&
    mv {params.temp_bw_plus} {output.bw_plus} &&
    mv {params.temp_bw_minus} {output.bw_minus}
    """


rule bigwigs_bamnado_rna_plus:
    input:
        bam=OUTPUT_DIR + "/aligned/{sample}.bam",
        bai=OUTPUT_DIR + "/aligned/{sample}.bam.bai",
    output:
        bigwig=OUTPUT_DIR + "/bigwigs/bamnado/" + DataScalingTechnique.PER_SAMPLE.value + "/{sample}_plus.bigWig",
    params:
        options=str(CONFIG.third_party_tools.bamnado.bam_coverage.command_line_arguments),
    threads: CONFIG.third_party_tools.bamnado.bam_coverage.threads,
    resources:
        mem=lambda wildcards, attempt: define_memory_requested(initial_value=2, attempts=attempt, scale=SCALE_RESOURCES),
        runtime=lambda wildcards, attempt: define_time_requested(initial_value=4, attempts=attempt, scale=SCALE_RESOURCES),
    container: CONTAINERS.BAMNADO
    log: OUTPUT_DIR + "/logs/pileups/bamnado/{sample}_plus.log",
    benchmark: OUTPUT_DIR + "/.benchmark/bamnado/makebigwigs_{sample}_plus.tsv",
    message: "Making plus strand bigWig with bamnado for sample {wildcards.sample}"
    shell: """
    export RAYON_NUM_THREADS={threads}
    bamnado bam-coverage {params.options} -b {input.bam} -o {output.bigwig} --strand forward > {log} 2>&1
    """

rule bigwigs_bamnado_rna_minus:
    input:
        bam=OUTPUT_DIR + "/aligned/{sample}.bam",
        bai=OUTPUT_DIR + "/aligned/{sample}.bam.bai",
    output:
        bigwig=OUTPUT_DIR + "/bigwigs/bamnado/" + DataScalingTechnique.PER_SAMPLE.value + "/{sample}_minus.bigWig",
    params:
        options=str(CONFIG.third_party_tools.bamnado.bam_coverage.command_line_arguments),
    threads: CONFIG.third_party_tools.bamnado.bam_coverage.threads,
    resources: 
        mem=lambda wildcards, attempt: define_memory_requested(initial_value=2, attempts=attempt, scale=SCALE_RESOURCES),
        runtime=lambda wildcards, attempt: define_time_requested(initial_value=4, attempts=attempt, scale=SCALE_RESOURCES),
    container: CONTAINERS.BAMNADO
    log: OUTPUT_DIR + "/logs/pileups/bamnado/{sample}_minus.log",
    benchmark: OUTPUT_DIR + "/.benchmark/bamnado/makebigwigs_{sample}_minus.tsv",
    message: "Making minus strand bigWig with bamnado for sample {wildcards.sample}"
    shell: """
    export RAYON_NUM_THREADS={threads}
    bamnado bam-coverage {params.options} -b {input.bam} -o {output.bigwig} --strand reverse > {log} 2>&1
    """


ruleorder: bigwigs_deeptools_rna_plus > bigwigs_deeptools_rna_minus
ruleorder: bigwigs_bamnado_rna_plus > bigwigs_bamnado_rna_minus


# Raw (unnormalised) stranded coverage: same rules with tool normalisation flags stripped.

use rule bigwigs_deeptools_rna_plus as bigwigs_deeptools_rna_raw_plus with:
    output:
        bigwig=OUTPUT_DIR + "/bigwigs/deeptools/" + DataScalingTechnique.RAW.value + "/{sample}_plus.bigWig",
    params:
        options=lambda wildcards: format_deeptools_options(wildcards, str(CONFIG.third_party_tools.deeptools.bam_coverage.command_line_arguments), INPUT_FILES, raw_counts=True),
    log: OUTPUT_DIR + "/logs/pileups/deeptools/" + DataScalingTechnique.RAW.value + "/{sample}_plus.log",
    benchmark: OUTPUT_DIR + "/.benchmark/deeptools/makebigwigs_raw_{sample}_plus.tsv",
    message: "Making plus strand raw (unnormalised) bigWig with deeptools for sample {wildcards.sample}"

use rule bigwigs_deeptools_rna_minus as bigwigs_deeptools_rna_raw_minus with:
    output:
        bigwig=OUTPUT_DIR + "/bigwigs/deeptools/" + DataScalingTechnique.RAW.value + "/{sample}_minus.bigWig",
    params:
        options=lambda wildcards: format_deeptools_options(wildcards, str(CONFIG.third_party_tools.deeptools.bam_coverage.command_line_arguments), INPUT_FILES, raw_counts=True),
    log: OUTPUT_DIR + "/logs/pileups/deeptools/" + DataScalingTechnique.RAW.value + "/{sample}_minus.log",
    benchmark: OUTPUT_DIR + "/.benchmark/deeptools/makebigwigs_raw_{sample}_minus.tsv",
    message: "Making minus strand raw (unnormalised) bigWig with deeptools for sample {wildcards.sample}"

use rule bigwigs_bamnado_rna_plus as bigwigs_bamnado_rna_raw_plus with:
    output:
        bigwig=OUTPUT_DIR + "/bigwigs/bamnado/" + DataScalingTechnique.RAW.value + "/{sample}_plus.bigWig",
    params:
        options=format_bamnado_options(CONFIG.third_party_tools.bamnado.bam_coverage.command_line_arguments, raw_counts=True),
    log: OUTPUT_DIR + "/logs/pileups/bamnado/" + DataScalingTechnique.RAW.value + "/{sample}_plus.log",
    benchmark: OUTPUT_DIR + "/.benchmark/bamnado/makebigwigs_raw_{sample}_plus.tsv",
    message: "Making plus strand raw (unnormalised) bigWig with bamnado for sample {wildcards.sample}"

use rule bigwigs_bamnado_rna_minus as bigwigs_bamnado_rna_raw_minus with:
    output:
        bigwig=OUTPUT_DIR + "/bigwigs/bamnado/" + DataScalingTechnique.RAW.value + "/{sample}_minus.bigWig",
    params:
        options=format_bamnado_options(CONFIG.third_party_tools.bamnado.bam_coverage.command_line_arguments, raw_counts=True),
    log: OUTPUT_DIR + "/logs/pileups/bamnado/" + DataScalingTechnique.RAW.value + "/{sample}_minus.log",
    benchmark: OUTPUT_DIR + "/.benchmark/bamnado/makebigwigs_raw_{sample}_minus.tsv",
    message: "Making minus strand raw (unnormalised) bigWig with bamnado for sample {wildcards.sample}"


ruleorder: bigwigs_deeptools_rna_raw_plus > bigwigs_deeptools_rna_raw_minus
ruleorder: bigwigs_bamnado_rna_raw_plus > bigwigs_bamnado_rna_raw_minus
