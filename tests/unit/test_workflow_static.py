"""Static checks on the Snakemake sources: mistakes that only fail at run time."""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any, get_args

import pytest
from pydantic import BaseModel

from seqnado.config import SeqnadoConfig

pytestmark = pytest.mark.unit

WORKFLOW = Path(__file__).resolve().parents[2] / "seqnado" / "workflow"
RULE_FILES = sorted((WORKFLOW / "rules").rglob("*.smk"))
SOURCES = [WORKFLOW / "Snakefile", *RULE_FILES]

RULE_RE = re.compile(
    r"^\s*(?:rule|checkpoint|use rule (?P<parent>\w+) as) (?P<name>\w+)(?: with)?:\s*$"
)
CONTAINER_RE = re.compile(r"container:\s*CONTAINERS\.(\w+)")
# Tools that are absent from the general pipeline image
TOOL_CONTAINERS = {
    "bamnado": {"BAMNADO"},
    "mccnado": {"MCCNADO"},
    "quantnado": {"QUANTNADO"},
    "lanceotron": {"LANCEOTRON"},
    "macs2": {"MACS2"},
    "macs3": {"MACS3"},
    "quarto": {"SEQNADO_R"},
}


def name(path: Path) -> str:
    return str(path.relative_to(WORKFLOW))


def rule_blocks(text: str) -> list[tuple[str, str | None, str]]:
    """Return (rule, parent rule, body) for every rule in a file."""
    blocks: list[tuple[str, str | None, list[str]]] = []
    for line in text.splitlines():
        if match := RULE_RE.match(line):
            blocks.append((match["name"], match["parent"], []))
        elif blocks:
            blocks[-1][2].append(line)
    return [(rule, parent, "\n".join(body)) for rule, parent, body in blocks]


def models_in(annotation: Any) -> set[type[BaseModel]]:
    if isinstance(annotation, type) and issubclass(annotation, BaseModel):
        return {annotation}
    nested = (models_in(a) for a in get_args(annotation) if not isinstance(a, str))
    return set().union(*nested)


def first_bad_attribute(attributes: list[str]) -> str | None:
    """Follow a CONFIG path through the models; return the first unknown name."""
    models: set[type[BaseModel]] = {SeqnadoConfig}
    for attribute in attributes:
        if not models:
            return None  # reached a plain value, e.g. a string or a Path
        owners = [m for m in models if attribute in m.model_fields]
        if not owners and not any(hasattr(m, attribute) for m in models):
            return attribute
        fields = (models_in(m.model_fields[attribute].annotation) for m in owners)
        models = set().union(*fields)
    return None


def test_attribute_check_catches_the_reported_typo() -> None:
    assert first_bad_attribute(["assay_config", "spike_in", "method"]) == "spike_in"
    assert first_bad_attribute(["assay_config", "spikein", "method"]) is None


@pytest.mark.parametrize("path", SOURCES, ids=name)
def test_config_attributes_exist(path: Path) -> None:
    bad = []
    for number, line in enumerate(path.read_text().splitlines(), start=1):
        for match in re.finditer(r"\bCONFIG((?:\.[A-Za-z_]\w*)+)", line):
            if attribute := first_bad_attribute(match[1][1:].split(".")):
                bad.append(f"line {number}: CONFIG{match[1]} ('{attribute}')")
    assert not bad, f"Not on the config models: {bad}"


@pytest.mark.parametrize("path", SOURCES, ids=name)
def test_no_constraint_can_be_empty(path: Path) -> None:
    """Snakemake reads an empty constraint as "match anything", not "match nothing"."""
    text = path.read_text()
    in_constraints = [
        line
        for block in re.findall(
            r"^( *)wildcard_constraints:\n((?:\1 +.*\n)+)", text, re.M
        )
        for line in block[1].splitlines()
    ]
    empty = [
        line.strip()
        for line in in_constraints
        if re.search(r"""(=|\belse)\s*(""|''),?\s*$""", line)
    ]
    joined = [
        line.strip()
        for line in in_constraints
        if '"|".join' in line and "config.get(" not in line
    ]
    assert not empty, f"Use '|' to allow an empty match: {empty}"
    assert not joined, f"Use names_to_constraint(): {joined}"


@pytest.mark.parametrize("path", RULE_FILES, ids=name)
def test_tools_run_in_a_container_that_has_them(path: Path) -> None:
    blocks = rule_blocks(path.read_text())
    bodies = {rule: body for rule, _, body in blocks}
    wrong = []
    for rule, parent, body in blocks:
        inherited = bodies.get(parent, "") if parent else ""
        container = CONTAINER_RE.search(body) or CONTAINER_RE.search(inherited)
        for tool, allowed in TOOL_CONTAINERS.items():
            if re.search(rf"^\s*{tool}\s+\S", body + "\n" + inherited, re.M):
                used = container[1] if container else "the default image"
                if used not in allowed:
                    wrong.append(f"{rule} runs {tool} in {used}")
    assert not wrong, wrong
