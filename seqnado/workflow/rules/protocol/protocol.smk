from seqnado._version import __version__ as SEQNADO_VERSION
from seqnado.workflow.helpers.protocol import get_dedicated_version_tools

assay_for_protocol = ASSAY.name

protocol_inputs = [
    str(p)
    for p in OUTPUT.files
    if "/geo_submission/" not in str(p) 
    and not str(p).endswith("/protocol.txt")
    and "genome_browser_plots" not in str(p)
    and "track_plots" not in str(p)
    and "heatmap" not in str(p)
    and "hub/" not in str(p)
]


# Tools with their own containers: (image, version command). The protocol script
# runs inside the core container, which has neither these tools nor
# apptainer, so each version is recorded by a rule running in the tool's image.
DEDICATED_VERSION_COMMANDS = {
    "macs2": (CONTAINERS.MACS2, "macs2 --version"),
    "macs3": (CONTAINERS.MACS3, "macs3 --version"),
    "lanceotron": (
        CONTAINERS.LANCEOTRON,
        "python -c 'import importlib.metadata as m; print(m.version(\"lanceotron\"))'",
    ),
    "bamnado": (CONTAINERS.BAMNADO, "bamnado --version"),
    "mccnado": (CONTAINERS.MCCNADO, "mccnado --version"),
    "mcc_peaks": (
        CONTAINERS.MCC_PEAKS,
        "python -c 'import importlib.metadata as m; print(m.version(\"mcc-peaks\"))'",
    ),
    "mageck": (CONTAINERS.MAGECK, "mageck --version"),
    "meme": (CONTAINERS.MEME, "meme-chip --version"),
}

protocol_version_files = {
    tool: OUTPUT_DIR + f"/.tool_versions/{tool}.txt"
    for tool in get_dedicated_version_tools(ASSAY.name, config)
}

for _tool, _version_file in protocol_version_files.items():
    _image, _command = DEDICATED_VERSION_COMMANDS[_tool]

    rule:
        name: f"tool_version_{_tool}"
        output:
            temp(_version_file),
        params:
            # Part of the rule's params so that a new image triggers a rerun.
            image=_image,
            command=_command,
        container: _image
        log: OUTPUT_DIR + f"/logs/tool_versions/{_tool}.log",
        benchmark: OUTPUT_DIR + f"/.benchmark/tool_versions/{_tool}.tsv",
        message: f"Recording {_tool} version",
        shell:
            # A failed query must not fail the run: the protocol script warns
            # and uses its fallback version if the output cannot be parsed.
            """
            ( {params.command} || true ) > {output} 2> {log}
            cat {log} >> {output}
            """


rule protocol:
    input:
        protocol_inputs,
        version_files=list(protocol_version_files.values()),
    output:
        OUTPUT_DIR + "/protocol.txt",
    params:
        assay=assay_for_protocol,
        seqnado_version=SEQNADO_VERSION,
        dedicated_version_files=protocol_version_files,
    container: CONTAINERS.SEQNADO_CORE
    log: OUTPUT_DIR + "/logs/protocol.log",
    benchmark: OUTPUT_DIR + "/.benchmark/protocol.tsv",
    message: "Producing data processing protocol",
    script:
        "../../scripts/produce_data_processing_protocol.py"