"""Early, readable errors for paths with spaces that a tool cannot handle.

Project directories and most reference files may contain spaces. The checks here
cover the exceptions, which would otherwise fail deep inside a tool.
"""

from pathlib import Path

from seqnado.config.configs import UserFriendlyError


def has_whitespace(path: str | Path) -> bool:
    return any(character.isspace() for character in str(path))


def check_output_dir(output_dir: str | Path) -> None:
    """HOMER and Qualimap split an output path with spaces into several words."""
    if has_whitespace(output_dir):
        raise UserFriendlyError(
            f"output_dir must not contain spaces: '{output_dir}'\n"
            "Use a relative output_dir (the default); the project directory "
            "itself may contain spaces."
        )


def check_qualimap_annotation(gtf: str | Path | None) -> None:
    """The Qualimap launcher splits its arguments on spaces."""
    if gtf is not None and has_whitespace(gtf):
        raise UserFriendlyError(
            f"Qualimap cannot read a GTF file whose path contains spaces: '{gtf}'\n"
            "Move or link the file to a path without spaces and update the genome "
            "config (seqnado genomes edit)."
        )


def check_fastq_screen_config(config_file: str | Path) -> None:
    """FastQ Screen splits database index paths on spaces, even when quoted."""
    config_file = Path(config_file)
    if not config_file.is_file():
        return  # Snakemake reports the missing input

    for line in config_file.read_text().splitlines():
        fields = line.split("\t")
        if (
            len(fields) >= 3
            and fields[0].strip() == "DATABASE"
            and has_whitespace(fields[2].strip())
        ):
            raise UserFriendlyError(
                f"FastQ Screen cannot use an index whose path contains spaces: "
                f"'{fields[2].strip()}' (database '{fields[1]}' in {config_file})\n"
                "Move or link the index to a path without spaces, or set "
                "'qc: run_fastq_screen: false' in your config."
            )
