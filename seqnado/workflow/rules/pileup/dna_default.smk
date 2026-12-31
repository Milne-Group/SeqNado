from seqnado.workflow.helpers.common import define_samtools_sort_memory_requested, format_samtools_sort_options
import re
from seqnado.workflow.helpers.common import define_time_requested, define_memory_requested, format_deeptools_options, format_bamnado_options
from seqnado.config.third_party_tools import CommandLineArguments

# Only define HOMER bigwig rule if HOMER is configured (to avoid accessing None attributes)
if CONFIG.third_party_tools.homer is not None:
    rule bigwigs_homer:
        input:
            homer_tag_directory=OUTPUT_DIR + "/tag_dirs/{sample}",
        output:
            homer_bigwig=OUTPUT_DIR + "/bigwigs/homer/" + DataScalingTechnique.PER_SAMPLE.value + "/{sample}.bigWig",
        params:
            genome_name=CONFIG.genome.name,
            genome_chrom_sizes=CONFIG.genome.chromosome_sizes,
            options=str(CONFIG.third_party_tools.homer.make_bigwig.command_line_arguments),
            outdir=OUTPUT_DIR + "/bigwigs/homer/",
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
            OUTPUT_DIR + "/logs/homer/makebigwigs_{sample}.log",
        benchmark:
            OUTPUT_DIR + "/.benchmark/homer/makebigwigs_{sample}.tsv"
        message:
            "Making bigWig with HOMER for sample {wildcards.sample}"
        shell:
            """
        makeBigWig.pl {input.homer_tag_directory} {params.genome_name} -chromSizes {params.genome_chrom_sizes:q} -url INSERT_URL -webdir {params.outdir} {params.options} > {log} 2>&1 &&
        mv {params.outdir}/{wildcards.sample}.ucsc.bigWig {output.homer_bigwig}
        """

if CONFIG.third_party_tools.deeptools is not None:
    rule bigwigs_deeptools:
        input:
            bam=OUTPUT_DIR + "/aligned/{sample}.bam",
            bai=OUTPUT_DIR + "/aligned/{sample}.bam.bai",
        output:
            bigwig=OUTPUT_DIR + "/bigwigs/deeptools/" + DataScalingTechnique.PER_SAMPLE.value + "/{sample}.bigWig",
        params:
            options=lambda wildcards: format_deeptools_options(
                wildcards,
                str(CONFIG.third_party_tools.deeptools.bam_coverage.command_line_arguments),
                INPUT_FILES,
                SAMPLE_GROUPINGS,
            ),
        resources:
            mem=lambda wildcards, attempt: define_memory_requested(
                initial_value=4, attempts=attempt, scale=SCALE_RESOURCES
            ),
            runtime=lambda wildcards, attempt: define_time_requested(
                initial_value=6, attempts=attempt, scale=SCALE_RESOURCES
            ),
        threads: CONFIG.third_party_tools.deeptools.bam_coverage.threads
        container:
            CONTAINERS.SEQNADO_PIPELINE
        log:
            OUTPUT_DIR + "/logs/pileups/deeptools/" + DataScalingTechnique.PER_SAMPLE.value + "/{sample}.log",
        benchmark:
            OUTPUT_DIR + "/.benchmark/deeptools/makebigwigs_{sample}.tsv"
        message:
            "Making bigWig with deeptools for sample {wildcards.sample}"
        shell:
            """
        bamCoverage {params.options} -p {threads} -b {input.bam} -o {output.bigwig} > {log} 2>&1
        """

if CONFIG.third_party_tools.bamnado is not None:
    rule bigwigs_bamnado:
        input:
            bam=OUTPUT_DIR + "/aligned/{sample}.bam",
            bai=OUTPUT_DIR + "/aligned/{sample}.bam.bai",
        output:
            bigwig=OUTPUT_DIR + "/bigwigs/bamnado/" + DataScalingTechnique.PER_SAMPLE.value + "/{sample}.bigWig",
        params:
            options=str(
                CONFIG.third_party_tools.bamnado.bam_coverage.command_line_arguments
            ),
        resources:
            mem=lambda wildcards, attempt: define_memory_requested(
                initial_value=4, attempts=attempt, scale=SCALE_RESOURCES
            ),
            runtime=lambda wildcards, attempt: define_time_requested(
                initial_value=6, attempts=attempt, scale=SCALE_RESOURCES
            ),
        threads: CONFIG.third_party_tools.bamnado.bam_coverage.threads
        container:
            CONTAINERS.BAMNADO
        log:
            OUTPUT_DIR + "/logs/pileups/bamnado/" + DataScalingTechnique.PER_SAMPLE.value + "/{sample}.log",
        benchmark:
            OUTPUT_DIR + "/.benchmark/bamnado/makebigwigs_{sample}.tsv"
        message:
            "Making bigWig with bamnado for sample {wildcards.sample}"
        shell:
            """
        export RAYON_NUM_THREADS={threads}
        bamnado bam-coverage {params.options} -b {input.bam} -o {output.bigwig} > {log} 2>&1
        """


# Raw (unnormalised) coverage: same rules with tool normalisation flags stripped.
if CONFIG.third_party_tools.deeptools is not None:
    use rule bigwigs_deeptools as bigwigs_deeptools_raw with:
        output:
            bigwig=OUTPUT_DIR + "/bigwigs/deeptools/" + DataScalingTechnique.RAW.value + "/{sample}.bigWig",
        params:
            options=lambda wildcards: format_deeptools_options(
                wildcards,
                str(CONFIG.third_party_tools.deeptools.bam_coverage.command_line_arguments),
                INPUT_FILES,
                SAMPLE_GROUPINGS,
                raw_counts=True,
            ),
        log:
            OUTPUT_DIR + "/logs/pileups/deeptools/" + DataScalingTechnique.RAW.value + "/{sample}.log",
        benchmark:
            OUTPUT_DIR + "/.benchmark/deeptools/makebigwigs_raw_{sample}.tsv"
        message:
            "Making raw (unnormalised) bigWig with deeptools for sample {wildcards.sample}"

if CONFIG.third_party_tools.bamnado is not None:
    use rule bigwigs_bamnado as bigwigs_bamnado_raw with:
        output:
            bigwig=OUTPUT_DIR + "/bigwigs/bamnado/" + DataScalingTechnique.RAW.value + "/{sample}.bigWig",
        params:
            options=format_bamnado_options(
                CONFIG.third_party_tools.bamnado.bam_coverage.command_line_arguments, raw_counts=True
            ),
        log:
            OUTPUT_DIR + "/logs/pileups/bamnado/" + DataScalingTechnique.RAW.value + "/{sample}.log",
        benchmark:
            OUTPUT_DIR + "/.benchmark/bamnado/makebigwigs_raw_{sample}.tsv"
        message:
            "Making raw (unnormalised) bigWig with bamnado for sample {wildcards.sample}"


rule fragment_bedgraph:
    input:
        bam=OUTPUT_DIR + "/aligned/{sample}.bam",
        bai=OUTPUT_DIR + "/aligned/{sample}.bam.bai",
    output:
        filtered=temp(OUTPUT_DIR + "/bedgraphs/{sample}.filtered.bam"),
        sort=temp(OUTPUT_DIR + "/bedgraphs/{sample}.sorted.bam"),
        bed=temp(OUTPUT_DIR + "/bedgraphs/{sample}.bed"),
        bed_log=temp(OUTPUT_DIR + "/logs/bedgraphs/{sample}_bamtobed.log"),
        fragments=temp(OUTPUT_DIR + "/bedgraphs/{sample}.fragments.bed"),
        bdg=temp(OUTPUT_DIR + "/bedgraphs/{sample}.bedGraph"),
    params:
        sort_options=format_samtools_sort_options(CONFIG.third_party_tools.samtools.sort.command_line_arguments),
        chromosome_sizes=CONFIG.genome.chromosome_sizes,
    threads: CONFIG.third_party_tools.samtools.sort.threads
    resources:
        mem=lambda wildcards, threads, attempt: define_samtools_sort_memory_requested(CONFIG.third_party_tools.samtools.sort.command_line_arguments, threads=threads, initial_value=12, attempts=attempt, scale=SCALE_RESOURCES),
        runtime=lambda wildcards, attempt: define_time_requested(
            initial_value=4, attempts=attempt, scale=SCALE_RESOURCES
        ),
    container:
        CONTAINERS.SEQNADO_PIPELINE
    log:
        OUTPUT_DIR + "/logs/bedgraphs/{sample}.log",
    benchmark:
        OUTPUT_DIR + "/.benchmark/bedgraphs/fragment_bedgraph_{sample}.tsv"
    message:
        "Generating fragment bedGraph for sample {wildcards.sample}"
    shell:
        """
    echo "Generating fragment bedGraph for sample {wildcards.sample}" 2>&1 | tee {log}

    samtools view -@ {threads} -q 30 -f 2 -h {input.bam} | grep -v chrM > {output.filtered} 2>&1 | tee -a {log}
    samtools sort -@ {threads} {params.sort_options} -o {output.sort} -T {output.sort}.tmp {output.filtered} 2>&1 | tee -a {log}
    bedtools bamtobed -bedpe -i {output.sort} > {output.bed} 2>&1 | tee -a {output.bed_log}
    awk '$1==$4 && $6-$2 < 1000' {output.bed} > {output.fragments}.temp 2>&1 | tee -a {log}
    awk 'BEGIN {{OFS="\t"}} {{print $1, $2, $6}}' {output.fragments}.temp | sort -k1,1 -k2,2n -k3,3n > {output.fragments} 2>&1 | tee -a {log}
    bedtools genomecov -bg -i {output.fragments} -g {params.chromosome_sizes:q} > {output.bdg} 2>&1 | tee -a {log}
    rm -f {output.fragments}.temp
    """
