"""Helpers for the data processing protocol rules."""

from typing import Any


def _lowercase_set(value: Any) -> set[str]:
    """Normalise a scalar, list or None config value to lowercase strings."""
    if value is None:
        return set()
    values = value if isinstance(value, (list, tuple, set)) else [value]
    return {str(v).lower() for v in values}


def get_dedicated_version_tools(assay: str, config: dict[str, Any]) -> list[str]:
    """Return tools in the protocol that run in their own dedicated container.

    Only tools the workflow uses are returned, so recording versions never
    pulls an image that would not otherwise be needed.

    Args:
        assay: Assay name, e.g. ``"MCC"``.
        config: Raw Snakemake config, as seen by the protocol script.
    """
    assay_config = config.get("assay_config") or {}
    third_party_tools = config.get("third_party_tools") or {}
    peak_config = assay_config.get("peak_calling") or {}
    bigwig_config = assay_config.get("bigwigs") or {}

    is_mcc = assay_config.get("mcc") is not None
    bamnado_bigwigs = assay_config.get(
        "create_bigwigs", True
    ) and "bamnado" in _lowercase_set(bigwig_config.get("pileup_method"))

    # Peak callers with their own images; the rules exist only for non-MCC assays.
    peak_methods = (
        _lowercase_set(peak_config.get("method"))
        if not is_mcc and assay_config.get("call_peaks", False)
        else set()
    )

    used = {
        "macs2": bool(peak_methods & {"macs2", "macs"}),
        "macs3": "macs3" in peak_methods,
        "lanceotron": "lanceotron" in peak_methods,
        "bamnado": is_mcc or assay_config.get("tn5_shift", False) or bamnado_bigwigs,
        "mccnado": is_mcc,
        "mcc_peaks": (
            is_mcc
            and assay_config.get("call_peaks", False)
            and third_party_tools.get("lanceotron_mcc") is not None
        ),
        "mageck": (
            assay == "CRISPR"
            and assay_config.get("use_mageck", False)
            and third_party_tools.get("mageck") is not None
        ),
        "meme": (
            peak_config.get("run_motif_analysis", False)
            and "meme" in _lowercase_set(peak_config.get("motif_method"))
        ),
    }
    return [tool for tool, is_used in used.items() if is_used]
