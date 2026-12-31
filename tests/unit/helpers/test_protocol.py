"""Tests for recording dedicated-container tool versions in the protocol."""

import re
from pathlib import Path
from types import SimpleNamespace

import pytest

from seqnado.workflow.helpers.protocol import get_dedicated_version_tools

WORKFLOW_DIR = Path(__file__).resolve().parents[3] / "seqnado" / "workflow"
SCRIPT = WORKFLOW_DIR / "scripts" / "produce_data_processing_protocol.py"

pytestmark = pytest.mark.unit


@pytest.mark.parametrize(
    "assay_name,config,expected",
    [
        ("MCC", {"assay_config": {"mcc": {}}}, ["bamnado", "mccnado"]),
        (
            "MCC",
            {
                "assay_config": {"mcc": {}, "call_peaks": True},
                "third_party_tools": {"lanceotron_mcc": {}},
            },
            ["bamnado", "mccnado", "mcc_peaks"],
        ),
        (
            "MCC",
            {
                "assay_config": {"mcc": {}, "call_peaks": False},
                "third_party_tools": {"lanceotron_mcc": {}},
            },
            ["bamnado", "mccnado"],
        ),
        ("ATAC", {"assay_config": {"tn5_shift": True}}, ["bamnado"]),
        ("CHIP", {"assay_config": {"bigwigs": {"pileup_method": ["BamNado"]}}}, ["bamnado"]),
        (
            "CHIP",
            {"assay_config": {"create_bigwigs": False, "bigwigs": {"pileup_method": "bamnado"}}},
            [],
        ),
        (
            "CHIP",
            {"assay_config": {"peak_calling": {"run_motif_analysis": True, "motif_method": ["meme"]}}},
            ["meme"],
        ),
        (
            "CRISPR",
            {"assay_config": {"use_mageck": True}, "third_party_tools": {"mageck": {}}},
            ["mageck"],
        ),
        *(
            (
                "CHIP",
                {
                    "assay_config": {
                        "call_peaks": True,
                        "peak_calling": {"method": [method]},
                    }
                },
                [method],
            )
            for method in ("macs2", "macs3", "lanceotron")
        ),
        (
            "ATAC",
            {
                "assay_config": {
                    "call_peaks": False,
                    "peak_calling": {"method": ["macs3"]},
                }
            },
            [],
        ),
        ("SNP", {"assay_config": {"bigwigs": None, "mcc": None}}, []),
        ("RNA", {"assay_config": None}, []),
    ],
)
def test_get_dedicated_version_tools(assay_name, config, expected):
    assert get_dedicated_version_tools(assay_name, config) == expected


def _load_script(tmp_path: Path, outputs: dict[str, str]) -> dict:
    files = {}
    for tool, text in outputs.items():
        path = tmp_path / f"{tool}.txt"
        path.write_text(text)
        files[tool] = str(path)
    snakemake = SimpleNamespace(
        params=SimpleNamespace(
            seqnado_version="1.0", assay="MCC", dedicated_version_files=files
        ),
        config={},
        log=[str(tmp_path / "protocol.log")],
    )
    namespace = {"snakemake": snakemake, "__name__": "protocol_script"}
    exec(compile(SCRIPT.read_text(), str(SCRIPT), "exec"), namespace)
    return namespace


@pytest.mark.parametrize(
    "tool,output,expected",
    [
        ("mccnado", "mccnado 9.8.7\n", "9.8.7"),
        ("bamnado", "bamnado 9.8.7\n", "9.8.7"),
        ("mcc_peaks", "9.8.7\n", "9.8.7"),
        ("mageck", "9.8.7.6\n", "9.8.7.6"),
        ("meme", "9.8.7\n", "9.8.7"),
        ("macs2", "macs2 9.8.7.6\n", "9.8.7.6"),
        ("macs3", "macs3 9.8.7\n", "9.8.7"),
        ("lanceotron", "9.8.7\n", "9.8.7"),
    ],
)
def test_version_read_from_recorded_output(tmp_path, tool, output, expected):
    script = _load_script(tmp_path, {tool: output})
    assert script["get_tool_version"](tool) == expected


@pytest.mark.parametrize("outputs", [{}, {"mccnado": "command not found"}])
def test_unrecorded_version_uses_fallback(tmp_path, outputs):
    script = _load_script(tmp_path, outputs)
    assert script["get_tool_version"]("mccnado") == script["TOOL_VERSIONS"]["mccnado"][2]


def test_dedicated_tools_match_rule_commands(tmp_path):
    smk = (WORKFLOW_DIR / "rules" / "protocol" / "protocol.smk").read_text()
    tools = set(re.findall(r'"(\w+)": \(\s*CONTAINERS\.', smk))
    assert tools == _load_script(tmp_path, {})["DEDICATED_TOOLS"]


def test_version_without_command_warns(tmp_path, monkeypatch):
    script = _load_script(tmp_path, {})
    warnings = []
    monkeypatch.setattr(
        script["logger"], "warning", lambda message, *args: warnings.append(message)
    )
    assert script["get_tool_version"]("seacr") == "1.3"
    assert "fallback version" in warnings[0]


@pytest.mark.parametrize("method", ["macs2", "macs3"])
def test_protocol_reports_recorded_macs_version(tmp_path, method):
    script = _load_script(tmp_path, {method: f"{method} 9.8.7\n"})
    section = script["PeakCallingSection"](
        {},
        {"call_peaks": True, "peak_calling": {"method": [method]}},
        {},
        script["logger"],
    )
    section.versions = section.collect_versions()
    assert f"{method.upper()} v9.8.7" in section.generate_text()[0]
