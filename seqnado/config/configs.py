import re
from datetime import date as _date
from pathlib import Path
from typing import Annotated, Literal

from pydantic import (
    BaseModel,
    BeforeValidator,
    Field,
    ValidationInfo,
    computed_field,
    field_serializer,
    field_validator,
    model_validator,
)

from seqnado import (
    Assay,
    MethylationMethod,
    MotifMethod,
    PCRDuplicateHandling,
    PCRDuplicateTool,
    PeakCallingMethod,
    PileupMethod,
    QuantificationMethod,
    SNPCallingMethod,
    SpikeInMethod,
)

from .mixins import (
    PathValidatorMixin,
)


class GenomicCoordinate(BaseModel):
    """Configuration for genomic coordinates."""

    chromosome: str
    start: int
    end: int

    @field_validator("start", "end")
    def validate_coordinates(cls, v: int) -> int:
        if v < 0:
            raise ValueError("Genomic coordinates must be non-negative.")
        return v

    @field_validator("end")
    def validate_end_greater_than_start(cls, v: int, info) -> int:
        if "start" in info.data and v < info.data["start"]:
            raise ValueError("End coordinate must be greater than start coordinate.")
        return v

    @classmethod
    def from_string(cls, coord_str: str) -> "GenomicCoordinate":
        chromosome, positions = coord_str.split(":")
        start, end = map(int, positions.split("-"))
        return cls(chromosome=chromosome, start=start, end=end)


NONE_LIKE_STRINGS = {"none", "na", "n/a", ""}


def none_str_to_none(v):
    if isinstance(v, str) and v.strip().lower() in NONE_LIKE_STRINGS:
        return None
    return v


def coerce_contig_prefixes(v):
    """Normalise a contig-prefix option to a list of non-empty strings or None.

    Accepts a single string, a comma-separated string, or a list. YAML
    ``"none"``-like strings and empty values become ``None``.
    """
    v = none_str_to_none(v)
    if v is None:
        return None
    if isinstance(v, str):
        v = v.split(",")
    if not isinstance(v, (list, tuple)):
        raise ValueError("Contig prefixes must be a string or a list of strings.")
    cleaned = [str(p).strip() for p in v if p is not None and str(p).strip()]
    return cleaned or None


class UserFriendlyError(Exception):
    """Custom exception for user-friendly error messages that should be displayed without traceback."""

    pass


def validate_bowtie2_index_prefix(p: Path) -> None:
    """
    Validate that `p` looks like a valid Bowtie2 index prefix.
    It simply globs files with the prefix and verifies at least one
    matching index file (e.g. .bt2 or .bt2l) exists.

    This is lenient — it does not enforce a fixed set of suffixes.
    """
    p = Path(p)
    pattern = re.compile(r"\.(?:[1-4]|rev\.[12])\.bt2l?$")

    matches = [
        f
        for f in p.parent.glob(f"{p.name}*.bt2*")
        if pattern.search(f.name) and f.is_file()
    ]

    if not matches:
        raise ValueError(
            f"No Bowtie2 index files found for prefix '{p}'. "
            f"Expected files like '{p.name}.1.bt2' or '{p.name}.rev.1.bt2l' in {p.parent}."
        )


class BowtieIndex(BaseModel):
    """Container for Bowtie2 index files."""

    type: Literal["Bowtie2"] = "Bowtie2"
    prefix: Annotated[str | None, BeforeValidator(none_str_to_none)] = None

    @field_validator("prefix")
    def validate_prefix(cls, v: str) -> str:

        if v is None or v.strip() == "":
            return v
        p = Path(v)
        if not p.parent.exists() and not p.parent.is_dir():
            raise ValueError(
                f"The directory {p.parent} does not exist. Please provide a valid path together with the prefix."
            )
        else:
            validate_bowtie2_index_prefix(p)
        return v

    @property
    def files(self) -> list[Path]:
        """Return a list of all Bowtie2 index files."""
        if self.prefix is None or self.prefix.strip() == "":
            return []
        else:
            p = Path(self.prefix)
            return [f for f in p.parent.glob(f"{p.name}*.bt2*") if f.is_file()]


class STARIndex(BaseModel):
    """Container for STAR index files."""

    type: Literal["STAR"] = "STAR"
    prefix: Annotated[Path | None, BeforeValidator(none_str_to_none)] = None

    @field_validator("prefix")
    def validate_prefix(cls, v: Path) -> Path:
        # The prefix should be a valid path with a prefix for the index files.
        # Ensure that its parent is a valid directory.
        # If the prefix is None, skip validation (happens when not set and want to allow default None).

        if v is None:
            return v

        try:
            exists = v.exists()
            is_dir = v.is_dir()
        except (OSError, PermissionError):
            # Path doesn't exist or can't be accessed
            exists = False
            is_dir = False

        if not exists or not is_dir:
            raise ValueError(
                f"The directory {v} does not exist or is not a directory. Please provide a valid path for the STAR index prefix."
            )
        return v

    @property
    def files(self) -> list[Path]:
        """Return a list of all STAR index files."""
        if self.prefix is None:
            return []
        else:
            return list(self.prefix.glob("*"))


class GenomeConfig(BaseModel):
    """Configuration for genome-related files and indices."""

    name: str
    index: BowtieIndex | STARIndex
    fasta: Annotated[Path | None, BeforeValidator(none_str_to_none)] = None
    chromosome_sizes: Annotated[Path | None, BeforeValidator(none_str_to_none)] = None
    gtf: Annotated[Path | None, BeforeValidator(none_str_to_none)] = None
    genes: Annotated[Path | None, BeforeValidator(none_str_to_none)] = None
    blacklist: Annotated[Path | None, BeforeValidator(none_str_to_none)] = None
    bin_size: int = 1000
    organism: str | None = None
    version: str | None = None

    # --- Serialization helpers to avoid Pydantic union/path warnings ---

    @field_serializer(
        "fasta", "chromosome_sizes", "gtf", "genes", "blacklist", when_used="json"
    )
    def _serialize_optional_path(self, v):
        from pathlib import Path as _Path

        return str(v) if isinstance(v, _Path) else v

    @field_serializer("index", when_used="json")
    def _serialize_index(self, v):
        from pathlib import Path as _Path

        if isinstance(v, BowtieIndex):
            return {"type": v.type, "prefix": v.prefix}
        if isinstance(v, STARIndex):
            return {
                "type": v.type,
                "prefix": str(v.prefix) if isinstance(v.prefix, _Path) else v.prefix,
            }
        return v

    def model_post_init(self, context):
        if not self.organism:
            self.organism = self.predict_organism()

    @field_validator("fasta", "chromosome_sizes", "gtf", "blacklist")
    def validate_paths_exist(cls, v: Path | None) -> Path | None:
        if v is not None and not v.exists():
            # Get the field name from validation info if available
            import inspect

            frame = inspect.currentframe()
            try:
                # Try to get the field name from the call stack
                caller_locals = frame.f_back.f_locals
                # field_name not used for message anymore; keep logic minimal
                _ = caller_locals.get("field_name")
            except Exception:
                pass
            finally:
                del frame

            # Handle both relative and absolute paths properly
            original_path = str(v)
            try:
                abs_path = v.resolve()
                parent_dir = abs_path.parent
            except Exception:
                # Fallback for problematic paths
                abs_path = v
                parent_dir = v.parent

            error_msg = "Genome file not found\n\n"
            error_msg += f"Looking for: {v.name}\n"
            error_msg += f"In directory: {parent_dir}\n"
            error_msg += f"Full path: {original_path}\n\n"

            if parent_dir.exists():
                error_msg += "Directory exists, but file is missing\n\n"

                # Show available files in the directory
                try:
                    all_files = [f.name for f in parent_dir.iterdir() if f.is_file()]
                    if all_files:
                        # Show files with similar names first
                        filename_lower = v.name.lower()
                        similar_files = [
                            f
                            for f in all_files
                            if filename_lower in f.lower()
                            or f.lower() in filename_lower
                        ]
                        other_files = [f for f in all_files if f not in similar_files]

                        if similar_files:
                            error_msg += "🎯 Similar files found:\n"
                            for file in sorted(similar_files)[:5]:
                                error_msg += f"   • {file}\n"
                            error_msg += "\n"

                        if other_files and len(all_files) <= 15:
                            error_msg += "All files in directory:\n"
                            for file in sorted(other_files)[:10]:
                                error_msg += f"   • {file}\n"
                            if len(other_files) > 10:
                                error_msg += (
                                    f"   ... and {len(other_files) - 10} more files\n"
                                )
                        elif other_files:
                            error_msg += (
                                f"Directory contains {len(other_files)} other files\n"
                            )
                        error_msg += "\n"
                    else:
                        error_msg += "Directory is empty\n\n"
                except Exception:
                    error_msg += "Could not list directory contents\n\n"
            else:
                error_msg += "Directory does not exist\n\n"

            error_msg += "🔧 How to fix:\n"
            error_msg += "   1. Check the file path for typos\n"
            error_msg += "   2. Ensure the file has been created/downloaded\n"
            error_msg += "   3. Verify file permissions\n"
            error_msg += "   4. Use absolute paths to avoid confusion\n"
            error_msg += f"   5. Current working directory: {Path.cwd()}"

            raise UserFriendlyError(error_msg)
        return v

    def predict_organism(self) -> str:
        if "hg" in self.name:
            return "Homo sapiens"
        elif "mm" in self.name:
            return "Mus musculus"
        else:
            return "Unknown"


_GENOME_NAME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9-]*$")


def _split_comma_list(v):
    if isinstance(v, str):
        return [g.strip() for g in v.split(",") if g.strip()]
    return v


def _validate_genome_name(name: str) -> str:
    if not _GENOME_NAME_RE.match(name):
        raise UserFriendlyError(
            f"Invalid genome name '{name}': use letters, digits, and hyphens only "
            "(underscores are reserved for the '{primary}_{spikein}' composite name)."
        )
    return name


class GenomeBuildConfig(BaseModel, PathValidatorMixin):
    """Validates a `seqnado genomes build` invocation before it reaches Snakemake.

    Reused on both sides of the CLI -> Snakemake process boundary: the CLI
    builds one instance to validate user input and flatten it into Snakemake's
    `config` dict (`to_snakemake_config`), and `Snakefile_genome` rebuilds an
    instance from that dict (`from_snakemake_config`) so the custom-fasta/gtf
    mapping logic (`custom_fasta`, `custom_gtf`) lives in one place only.
    """

    genomes: Annotated[list[str], BeforeValidator(_split_comma_list)]
    spikein: Annotated[str | None, BeforeValidator(none_str_to_none)] = None
    fasta_path: Annotated[Path | None, BeforeValidator(none_str_to_none)] = None
    gtf_path: Annotated[Path | None, BeforeValidator(none_str_to_none)] = None
    spikein_fasta_path: Annotated[Path | None, BeforeValidator(none_str_to_none)] = None
    spikein_gtf_path: Annotated[Path | None, BeforeValidator(none_str_to_none)] = None

    @field_validator("genomes")
    def validate_genome_names(cls, v: list[str]) -> list[str]:
        if not v:
            raise UserFriendlyError("No valid genome names provided.")
        return [_validate_genome_name(name) for name in v]

    @field_validator("spikein")
    def validate_spikein_name(cls, v: str | None, info: ValidationInfo) -> str | None:
        if v is None:
            return v
        v = _validate_genome_name(v)
        if len(info.data.get("genomes", [])) > 1:
            raise UserFriendlyError(
                "--spikein is only supported with a single genome, "
                "not multiple --name values."
            )
        return v

    @field_validator("fasta_path")
    def validate_fasta_path(cls, v: Path | None, info: ValidationInfo) -> Path | None:
        v = cls.validate_path_exists(v, "Custom FASTA path", info)
        if v is not None and len(info.data.get("genomes", [])) > 1:
            raise UserFriendlyError(
                "--fasta is only supported with a single genome, "
                "not multiple --name values."
            )
        return v

    @field_validator("gtf_path")
    def validate_gtf_path(cls, v: Path | None, info: ValidationInfo) -> Path | None:
        v = cls.validate_path_exists(v, "Custom GTF path", info)
        if v is not None and len(info.data.get("genomes", [])) > 1:
            raise UserFriendlyError(
                "--gtf is only supported with a single genome, "
                "not multiple --name values."
            )
        return v

    @field_validator("spikein_fasta_path")
    def validate_spikein_fasta_path(
        cls, v: Path | None, info: ValidationInfo
    ) -> Path | None:
        v = cls.validate_path_exists(v, "Custom spike-in FASTA path", info)
        if v is not None and not info.data.get("spikein"):
            raise UserFriendlyError("--spikein-fasta requires --spikein.")
        return v

    @field_validator("spikein_gtf_path")
    def validate_spikein_gtf_path(
        cls, v: Path | None, info: ValidationInfo
    ) -> Path | None:
        v = cls.validate_path_exists(v, "Custom spike-in GTF path", info)
        if v is not None and not info.data.get("spikein"):
            raise UserFriendlyError("--spikein-gtf requires --spikein.")
        return v

    def to_snakemake_config(self, output_dir: Path, threads: int) -> dict:
        """Flatten into the primitive dict Snakemake's `config` object expects."""
        cfg: dict = {
            "genome": ",".join(self.genomes),
            "output_dir": str(output_dir),
            "threads": threads,
        }
        if self.spikein:
            cfg["spikein"] = self.spikein
        if self.fasta_path:
            cfg["fasta_path"] = str(self.fasta_path)
        if self.gtf_path:
            cfg["gtf_path"] = str(self.gtf_path)
        if self.spikein_fasta_path:
            cfg["spikein_fasta_path"] = str(self.spikein_fasta_path)
        if self.spikein_gtf_path:
            cfg["spikein_gtf_path"] = str(self.spikein_gtf_path)
        return cfg

    @classmethod
    def from_snakemake_config(cls, config: dict) -> "GenomeBuildConfig":
        """Reconstruct from Snakemake's flat `config` dict.

        Snakemake runs the workflow in its own process, so this is a fresh
        instance rather than the literal CLI object -- but it's the same
        validated model/logic on both sides, so `Snakefile_genome` never
        duplicates the custom-fasta/gtf mapping rules. Paths were already
        validated when the CLI built the original instance, so re-checking
        existence here would just be redundant.
        """
        return cls.model_validate(
            {
                "genomes": config["genome"],
                "spikein": config.get("spikein"),
                "fasta_path": config.get("fasta_path"),
                "gtf_path": config.get("gtf_path"),
                "spikein_fasta_path": config.get("spikein_fasta_path"),
                "spikein_gtf_path": config.get("spikein_gtf_path"),
            },
            context={"skip_path_validation": True},
        )

    @property
    def custom_fasta(self) -> dict[str, str]:
        """Map of genome name -> custom FASTA path, for primary + spike-in."""
        m: dict[str, str] = {}
        if self.fasta_path:
            m[self.genomes[0]] = str(self.fasta_path)
        if self.spikein and self.spikein_fasta_path:
            m[self.spikein] = str(self.spikein_fasta_path)
        return m

    @property
    def custom_gtf(self) -> dict[str, str]:
        """Map of genome name -> custom GTF path, for primary + spike-in."""
        m: dict[str, str] = {}
        if self.gtf_path:
            m[self.genomes[0]] = str(self.gtf_path)
        if self.spikein and self.spikein_gtf_path:
            m[self.spikein] = str(self.spikein_gtf_path)
        return m


class ProjectConfig(BaseModel):
    """Configuration for the SeqNado project."""

    name: str
    date: _date = Field(default_factory=_date.today)
    description: str | None = None


class PCRDuplicatesConfig(BaseModel):
    """Configuration for PCR duplicates handling."""

    strategy: PCRDuplicateHandling = PCRDuplicateHandling.NONE
    tool: PCRDuplicateTool | None = None


class QCConfig(BaseModel):
    """Configuration for library quality control."""

    run_fastq_screen: bool = True
    calculate_library_complexity: bool = False
    calculate_fraction_of_reads_in_peaks: bool = False
    trim_fastq: bool = True
    remove_blacklist: bool = False


class BigwigConfig(BaseModel):
    """Configuration for bigwig generation."""

    pileup_method: list[PileupMethod] | None = None
    binsize: int | None = None
    scale_methods: list[str] | None = None  # e.g., ["scaled-per-sample", "spikein"]
    # Bamnado `bam-normalize` method(s) used when "scaled-per-group" is in scale_methods,
    # e.g. ["csaw-background"] (default), ["tmm"], ["median-of-ratios"], ["cpm"].
    group_scaling_methods: list[str] | None = None
    perform_comparisons: bool = False


class PlottingConfig(BaseModel):
    """Configuration for plotting features."""

    coordinates: str | None = None
    file_format: Literal["png", "pdf", "svg"] = "pdf"


class PeakCallingConfig(BaseModel):
    """Configuration for peak calling."""

    method: list[PeakCallingMethod] | None = None
    consensus_counts: bool = False
    run_motif_analysis: bool = False
    motif_method: list[MotifMethod] | None = Field(
        default=None, description="Motif analysis methods to run (homer, meme)"
    )


class SpikeInConfig(BaseModel):
    """Configuration for spike-in normalization."""

    method: list[SpikeInMethod]
    exogenous_genome: str | None = None
    endogenous_genome: str | None = None
    control_genes: list[str] | None = None
    endogenous_contig_prefix: Annotated[
        list[str] | None, BeforeValidator(coerce_contig_prefixes)
    ] = Field(
        default=None,
        description=(
            "Contig name prefix(es) identifying the reference (endogenous) genome. "
            "If unset, contigs starting with 'chr' or named 1-99/X/Y/Z/W/M/MT are used."
        ),
    )
    exogenous_contig_prefix: Annotated[
        list[str] | None, BeforeValidator(coerce_contig_prefixes)
    ] = Field(
        default=None,
        description=(
            "Contig name(s)/prefix(es) identifying the spike-in (exogenous) genome. "
            "A contig matches if it equals a prefix or starts with '<prefix>_'. "
            "Defaults to exogenous_genome."
        ),
    )


class UCSCHubConfig(BaseModel):
    """Configuration for UCSC Hub generation."""

    directory: str = "seqnado_output/hub/"
    name: str = "seqnado_hub"
    genome: str = "hg38"
    email: str = "test@example.com"
    two_bit: str | None = None
    organism: str | None = None
    default_position: GenomicCoordinate = Field(
        description="Default genomic position",
        default_factory=lambda: GenomicCoordinate.from_string("chr1:1-1000000"),
    )
    color_by: list[str] = Field(
        default_factory=lambda: ["samplename"],
        description="List of fields to color the bigwigs",
    )
    overlay_by: list[str] | None = Field(
        default=None, description="List of fields to overlay the bigwigs"
    )
    subgroup_by: list[str] | None = Field(
        default_factory=lambda: ["method", "norm"],
        description="List of fields to subgroup the bigwigs",
    )
    supergroup_by: list[str] | None = Field(
        default=None, description="List of fields to supergroup the bigwigs"
    )

    @field_validator("directory")
    def validate_directory(cls, v: str) -> str:
        """
        Make sure that at least the parent directory exists for absolute paths.
        Skip validation for relative paths (used during config generation).
        """
        path = Path(v)
        # Only validate if it's an absolute path
        if path.is_absolute():
            parent = path.parent
            if not parent.is_dir():
                raise ValueError(f"Parent directory {parent} does not exist.")
        return v

    @field_validator("name")
    def validate_name(cls, v: str) -> str:
        if not v:
            raise ValueError("Name must not be empty.")

        if not re.match(r"^[a-zA-Z0-9_.-]+$", v):
            raise ValueError(
                "Name must only contain alphanumeric characters, underscores, dashes, and periods."
            )

        return v

    @field_validator("overlay_by", "supergroup_by", mode="before")
    def _coerce_list_fields(cls, v):
        """Coerce values like 'None', None, comma-separated strings, or single strings into list[str] | None."""
        # If explicitly None or the string 'None', keep as None
        if v is None:
            return None
        if isinstance(v, str):
            if v.strip().lower() == "none":
                return None
            # allow comma-separated lists
            parts = [p.strip() for p in v.split(",") if p.strip()]
            # single word without commas -> return single-element list
            return parts if len(parts) > 1 else parts
        # If already a list, validate items are strings
        if isinstance(v, (list, tuple)):
            return [str(x) for x in v]
        # Otherwise, attempt to coerce to string then to a single-element list
        return [str(v)]

    @classmethod
    def for_assay(cls, assay: Assay) -> "UCSCHubConfig":
        """Per-assay hub layout defaults.

        Fields referenced here must be produced for *every* track of the assay by
        seqnado.workflow.helpers.hub.extract_seqnado_track_metadata, otherwise
        tracknado's TrackDesign raises a missing-column assertion. Grouping
        semantics: supergroup_by -> collapsible SuperTracks (coarsest split);
        subgroup_by -> composite-track filter dimensions; overlay_by -> multiWig
        overlay (signals drawn in one track); color_by -> track colouring.
        """
        match assay:
            case Assay.RNA:
                # Overlay the +/- strands of each sample (at a given method/scale)
                # into one stranded multiWig track, coloured by strand.
                return cls(
                    supergroup_by=None,
                    subgroup_by=["method", "norm", "strand"],
                    overlay_by=["samplename", "method", "norm"],
                    color_by=["strand"],
                )

            case Assay.MCC:
                # One collapsible section per viewpoint (and signal vs peaks),
                # split by track kind (replicate/aggregated/subtraction).
                return cls(
                    supergroup_by=["file_type", "viewpoint"],
                    subgroup_by=["track_kind"],
                    overlay_by=None,
                    color_by=["samplename"],
                )

            case Assay.CHIP | Assay.CAT:
                # One collapsible section per antibody (and signal vs peaks);
                # samples/methods/scales are composite dimensions within.
                return cls(
                    supergroup_by=["file_type", "antibody"],
                    subgroup_by=["method", "norm"],
                    overlay_by=None,
                    color_by=["samplename"],
                )

            case Assay.ATAC:
                return cls(
                    supergroup_by=["file_type"],
                    subgroup_by=["method", "norm"],
                    overlay_by=None,
                    color_by=["samplename"],
                )

            case _:
                return cls(
                    supergroup_by=["file_type"],
                    subgroup_by=["method", "norm"],
                    overlay_by=None,
                    color_by=["samplename"],
                )


class RNAQuantificationConfig(BaseModel, PathValidatorMixin):
    """Configuration for RNA quantification."""

    method: QuantificationMethod
    salmon_index: str | None = None
    run_deseq2: bool = False
    strandedness: int = 0

    @field_validator("salmon_index")
    def validate_salmon_index(cls, v: str | None, info: ValidationInfo) -> str | None:
        return cls.validate_path_exists(v, "Salmon index path", info)

    @model_validator(mode="after")
    def require_salmon_index_for_salmon(self) -> "RNAQuantificationConfig":
        if self.method == QuantificationMethod.SALMON and not self.salmon_index:
            raise UserFriendlyError(
                "salmon_index must be provided when the quantification method is 'salmon'."
            )
        return self

    @field_validator("strandedness")
    def validate_strandedness(cls, v: int) -> int:
        if v not in {0, 1, 2}:
            raise ValueError(
                "strandedness must be 0 (unstranded), 1 (forward), or 2 (reverse)."
            )
        return v


class SNPCallingConfig(BaseModel, PathValidatorMixin):
    """Configuration for SNP calling."""

    method: SNPCallingMethod
    snp_database: str | None = None
    create_heatmaps: bool = False  # Added to prevent AttributeError in output builder

    @field_validator("snp_database")
    def validate_snp_database(cls, v: str | None, info) -> str | None:
        return cls.validate_required_when(v, False, "snp_database")

    @computed_field
    @property
    def annotate_snps(self) -> bool:
        """Whether to annotate SNPs (computed from snp_database presence)."""
        return getattr(self, "snp_database", None) is not None


class MethylationConfig(BaseModel, PathValidatorMixin):
    """Configuration for methylation calling."""

    method: MethylationMethod
    reference_genome: str = Field(
        default_factory=lambda: "hg38",
        description="Reference genome for methylation calling",
    )
    spikein_genomes: list[str] = Field(
        default_factory=lambda: ["Lambda", "250bp-v1", "2kb-unmod"],
        description="List of spike-in genomes",
    )
    endogenous_contig_prefix: Annotated[
        list[str] | None, BeforeValidator(coerce_contig_prefixes)
    ] = Field(
        default=None,
        description=(
            "Contig name prefix(es) identifying the reference genome. If unset, "
            "contigs starting with 'chr' or named 1-99/X/Y/Z/W/M/MT are used."
        ),
    )

    @field_validator("spikein_genomes")
    def validate_spikein_genomes(cls, v: list[str]) -> list[str]:
        if not v:
            raise ValueError("spikein_genomes must contain at least one genome.")
        return v


class MCCConfig(BaseModel, PathValidatorMixin):
    """Configuration for MCC (Capture-C) analysis."""

    viewpoints: Path
    resolutions: list[int] = Field(
        default_factory=lambda: [
            100,
        ],
        description="List of resolutions (in base pairs) for contact file generation",
    )
    exclusion_zone: int = Field(
        default=500,
        description="Exclusion zone around the viewpoint in base pairs",
    )
    create_replicate_bigwigs: bool = Field(
        default=False,
        description="Whether to create bigwig files for individual replicates",
    )
    create_replicate_contact_files: bool = Field(
        default=False,
        description="Whether to create contact files for individual replicates",
    )

    @field_validator("viewpoints")
    def validate_viewpoints(cls, v: Path, info: ValidationInfo) -> Path:
        return cls.validate_path_exists(v, "Viewpoints path", info)

    @field_validator("resolutions")
    def validate_resolutions(cls, v: list[int]) -> list[int]:
        if not v:
            raise ValueError("Resolutions list must not be empty.")
        if any(resolution <= 0 for resolution in v):
            raise ValueError("All resolutions must be positive integers.")

        v = list(sorted(set(v)))  # Remove duplicates and sort
        return v
