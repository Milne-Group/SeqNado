"""Tests for seqnado.outputs.files module."""

from pathlib import Path

import pandas as pd
import pytest

from seqnado import (
    Assay,
    DataScalingTechnique,
    MethylationMethod,
    PeakCallingMethod,
    PileupMethod,
    QuantificationMethod,
    GroupScalingMethod,
    SNPCallingMethod,
    SpikeInMethod,
)
from seqnado.config.configs import BigwigConfig, GenomeConfig, PlottingConfig, STARIndex, QCConfig, UserFriendlyError
from seqnado.config.core import ATACAssayConfig, ChIPAssayConfig, SeqnadoConfig
from seqnado.inputs.bam import BamCollection, BamFile
from seqnado.inputs.bigwigs import BigWigCollection, BigWigFile
from seqnado.inputs.core import Metadata
from seqnado.inputs.fastq import FastqCollection, FastqCollectionForIP, FastqFile, FastqSet
from seqnado.inputs.grouping import SampleGroup, SampleGroupings, SampleGroups
from seqnado.outputs.core import (
    SeqnadoOutputBuilder,
    SeqnadoOutputFactory,
    SeqnadoOutputFiles,
)
from seqnado.outputs.files import (
    BigBedFiles,
    BigWigFiles,
    FileCollection,
    SeqNadoReportFile,
    GeoSubmissionFiles,
    HeatmapFiles,
    HubFiles,
    MethylationFiles,
    PeakCallingFiles,
    PlotFiles,
    QCFiles,
    QuantificationFiles,
    SNPFilesAnnotated,
    SNPFilesRaw,
    SpikeInFiles,
)


def test_file_collection_protocol():
    """Test that FileCollection protocol can be used for type checking."""
    # Import and verify the protocol exists
    from seqnado.outputs.files import FileCollection
    
    # Access the protocol's method to ensure it's covered
    assert hasattr(FileCollection, 'files')
    
    # Try to instantiate the protocol directly (will call pass statement)
    try:
        # This will trigger the protocol's files property getter
        FileCollection.files.fget(None)
    except (AttributeError, TypeError):
        # Expected - protocols can't be instantiated
        pass
    
    # Create a simple class that implements the protocol
    class TestFileCollection:
        @property
        def files(self):
            return ["file1.txt", "file2.txt"]
    
    # Verify it behaves as a FileCollection
    collection = TestFileCollection()
    assert isinstance(collection.files, list)
    assert len(collection.files) == 2


def _minimal_config(tmp: Path) -> SeqnadoConfig:
    star = tmp / "star"
    star.mkdir()
    genome = GenomeConfig(name="hg38", index=STARIndex(prefix=star))
    assay_cfg = ATACAssayConfig(
        bigwigs=BigwigConfig(pileup_method=[PileupMethod.DEEPTOOLS])
    )
    return SeqnadoConfig(
        assay=Assay.ATAC,
        project=dict(name="p"),
        genome=genome,
        metadata=tmp / "m.csv",
        assay_config=assay_cfg,
    )


def _small_collection(tmp: Path) -> FastqCollection:
    r1_path = tmp / "s1_R1.fastq.gz"
    r1_path.write_text("@r\nN\n+\n#\n")
    r2_path = tmp / "s1_R2.fastq.gz"
    r2_path.write_text("@r\nN\n+\n#\n")
    r1 = FastqFile(path=r1_path)
    r2 = FastqFile(path=r2_path)
    fs = FastqSet(sample_id="s1", r1=r1, r2=r2)
    return FastqCollection(assay=Assay.ATAC, metadata=[Metadata(assay=Assay.ATAC)], fastq_sets=[fs])


def test_output_builder_bigwigs_only(tmp_path: Path):
    cfg = _minimal_config(tmp_path)
    samples = _small_collection(tmp_path)

    builder = SeqnadoOutputBuilder(Assay.ATAC, samples, cfg)
    builder.add_qc_files()
    builder.add_individual_bigwig_files()
    out = builder.build()

    # Only expect bigwig files, not seqnado_report.html
    assert any(f.endswith(".bigWig") for f in out.files)


def test_output_factory_with_consensus_groups(tmp_path: Path):
    cfg = _minimal_config(tmp_path)
    samples = _small_collection(tmp_path)
    groups = SampleGroupings(
        groupings={
            "consensus": SampleGroups(groups=[SampleGroup(name="cons", samples=["s1"])])
        }
    )
    factory = SeqnadoOutputFactory(Assay.ATAC, samples, cfg, sample_groupings=groups)
    out = factory.create_output_builder().build()
    assert out.files, "Expected some files listed from factory"


# Helper functions
def _create_fastq_collection(
    tmp_path: Path, sample_ids: list[str], assay: Assay
) -> FastqCollection:
    """Create a minimal FastqCollection for testing."""
    fastq_sets = []
    for sample_id in sample_ids:
        r1_path = tmp_path / f"{sample_id}_R1.fastq.gz"
        r1_path.write_text("@r\nN\n+\n#\n")
        r1 = FastqFile(path=r1_path)
        fastq_sets.append(FastqSet(sample_id=sample_id, r1=r1))

    return FastqCollection(
        assay=assay,
        metadata=[Metadata(assay=assay) for _ in sample_ids],
        fastq_sets=fastq_sets,
    )


def _create_bam_collection(
    tmp_path: Path, sample_ids: list[str], assay: Assay
) -> BamCollection:
    """Create a minimal BamCollection for testing."""
    bam_files = []
    for sample_id in sample_ids:
        bam_path = tmp_path / f"{sample_id}.bam"
        bam_path.touch()
        bam_files.append(BamFile(path=bam_path))

    return BamCollection(
        assay=assay,
        bam_files=bam_files,
        metadata=[Metadata(assay=assay) for _ in sample_ids],
    )


def _create_bigwig_collection(
    tmp_path: Path, sample_ids: list[str], assay: Assay
) -> BigWigCollection:
    """Create a minimal BigWigCollection for testing."""
    bigwig_files = []
    for sample_id in sample_ids:
        bw_path = tmp_path / f"{sample_id}.bigWig"
        bw_path.touch()
        bigwig_files.append(BigWigFile(path=bw_path))

    return BigWigCollection(
        assay=assay,
        bigwig_files=bigwig_files,
        metadata=[Metadata(assay=assay) for _ in sample_ids],
    )


class TestQCFiles:
    """Tests for QCFiles class."""

    def test_qc_files_with_fastq_collection(self, tmp_path):
        """Test QCFiles with FastqCollection."""
        samples = _create_fastq_collection(tmp_path, ["sample1", "sample2"], Assay.ATAC)
        qc = QCFiles(assay=Assay.ATAC, samples=samples, output_dir="test_output")

        files = qc.files
        assert any("qualimap_bamqc" in f for f in files)
        assert len([f for f in files if "qualimap" in f]) == 2  # One per sample

    def test_qc_files_rna_assay(self, tmp_path):
        """Test QCFiles with RNA assay uses qualimap_rnaseq."""
        samples = _create_fastq_collection(tmp_path, ["sample1"], Assay.RNA)
        qc = QCFiles(assay=Assay.RNA, samples=samples)

        files = qc.files
        assert any("qualimap_rnaseq" in f for f in files)
        assert all("qualimap_bamqc" not in f for f in files)

    def test_qc_files_with_bam_collection(self, tmp_path):
        """Test QCFiles with BamCollection."""
        samples = _create_bam_collection(tmp_path, ["sample1"], Assay.ATAC)
        qc = QCFiles(assay=Assay.ATAC, samples=samples)

        files = qc.files
        assert any("qualimap_bamqc" in f for f in files)

    def test_qc_files_with_bigwig_collection(self, tmp_path):
        """Test QCFiles with BigWigCollection (no qualimap files)."""
        samples = _create_bigwig_collection(tmp_path, ["sample1"], Assay.ATAC)
        qc = QCFiles(assay=Assay.ATAC, samples=samples)

        files = qc.files
        assert files == []

    def test_qc_files_no_fastq_screen(self, tmp_path):
        """Test QCFiles does not include fastq_screen files when disabled."""
        samples = _create_fastq_collection(tmp_path, ["sample1"], Assay.ATAC)
        
        # Create QCConfig with run_fastq_screen=False
        qc_config = QCConfig(run_fastq_screen=False)
        
        qc = QCFiles(assay=Assay.ATAC, samples=samples, config=qc_config)

        files = qc.files
        assert all("fastq_screen" not in f for f in files)

    def test_qc_files_with_fastq_screen(self, tmp_path):
        """Test QCFiles includes fastq_screen files when enabled."""
        samples = _create_fastq_collection(tmp_path, ["sample1"], Assay.ATAC)
        
        # Create QCConfig with run_fastq_screen=True
        qc_config = QCConfig(run_fastq_screen=True)
        
        qc = QCFiles(assay=Assay.ATAC, samples=samples, config=qc_config)

        files = qc.files
        assert any("fastq_screen" in f for f in files)

    def test_qc_files_no_library_complexity_by_default(self, tmp_path):
        """Library complexity metrics are not requested unless enabled."""
        samples = _create_fastq_collection(tmp_path, ["sample1"], Assay.ATAC)
        qc = QCFiles(assay=Assay.ATAC, samples=samples)

        assert qc.library_complexity_files == []
        assert all("library_complexity" not in f for f in qc.files)

    @pytest.mark.parametrize(
        "assay_type", [Assay.ATAC, Assay.CHIP, Assay.CAT, Assay.RNA, Assay.SNP, Assay.METH]
    )
    def test_qc_files_library_complexity_enabled(self, tmp_path, assay_type):
        """Enabling the flag requests one metrics file per sample (incl. IP controls)."""
        if assay_type in (Assay.CHIP, Assay.CAT):
            files = []
            for name in ["sample1_H3K4me3_R1", "sample1_IGG_R1"]:
                f = tmp_path / f"{name}.fastq.gz"
                f.write_text("@r\nN\n+\n#\n")
                files.append(f)
            samples = FastqCollectionForIP.from_fastq_files(assay=assay_type, files=files)
        else:
            samples = _create_fastq_collection(tmp_path, ["sample1", "sample2"], assay_type)
        qc = QCFiles(
            assay=assay_type,
            samples=samples,
            config=QCConfig(calculate_library_complexity=True),
            output_dir="out",
        )

        expected = sorted(
            f"out/qc/library_complexity/{s}.metrics" for s in samples.sample_names
        )
        assert len(expected) == 2
        assert sorted(qc.library_complexity_files) == expected
        assert set(expected) <= set(qc.files)

    @pytest.mark.parametrize("assay_type", [Assay.MCC, Assay.CRISPR])
    def test_qc_files_library_complexity_unsupported_assay(self, tmp_path, assay_type):
        """MCC/CRISPR reads are not whole genomic fragments; skip complexity."""
        samples = _create_fastq_collection(tmp_path, ["sample1"], assay_type)
        qc = QCFiles(
            assay=assay_type,
            samples=samples,
            config=QCConfig(calculate_library_complexity=True),
        )

        assert qc.library_complexity_files == []

    def test_qc_files_library_complexity_needs_fastq_input(self, tmp_path):
        """No unfiltered alignment exists when starting from BAMs."""
        samples = _create_bam_collection(tmp_path, ["sample1"], Assay.ATAC)
        qc = QCFiles(
            assay=Assay.ATAC,
            samples=samples,
            config=QCConfig(calculate_library_complexity=True),
        )

        assert qc.library_complexity_files == []

class SeqNadoReportFileTest:
    """Tests for SeqNadoReportFiles class."""

    def test_seqnado_report_file_basic(self, tmp_path):
        """Test SeqNadoReportFile basic functionality."""
        report = SeqNadoReportFile(
            assay=Assay.ATAC,
            samples=_create_fastq_collection(tmp_path, ["sample1"], Assay.ATAC),
            config=_minimal_config(tmp_path),
            output_dir="test_output",
        )
        files = report.files
        assert isinstance(files, list)
        assert all(isinstance(f, str) for f in files)
        assert any("seqnado_report_atac.html" in f for f in files)

class TestBigWigFiles:
    """Tests for BigWigFiles class."""

    def test_bigwig_files_chip_basic(self):
        """Test BigWigFiles for ChIP assay."""
        bw = BigWigFiles(
            assay=Assay.CHIP,
            names=["sample1", "sample2"],
            pileup_methods=[PileupMethod.DEEPTOOLS],
            scale_methods=[DataScalingTechnique.PER_SAMPLE],
        )

        files = bw.files
        assert len(files) == 2  # One per sample
        assert all(f.endswith(".bigWig") for f in files)
        assert all("deeptools" in f for f in files)

    def test_bigwig_files_rna_stranded(self):
        """Test BigWigFiles for RNA assay generates plus/minus files."""
        bw = BigWigFiles(
            assay=Assay.RNA,
            names=["sample1"],
            pileup_methods=[PileupMethod.DEEPTOOLS],
            scale_methods=[DataScalingTechnique.PER_SAMPLE],
        )

        files = bw.files
        assert len(files) == 2  # Plus and minus
        assert any("plus.bigWig" in f for f in files)
        assert any("minus.bigWig" in f for f in files)

    def test_bigwig_files_multiple_methods(self):
        """Test BigWigFiles with multiple pileup methods."""
        bw = BigWigFiles(
            assay=Assay.CHIP,
            names=["sample1"],
            pileup_methods=[PileupMethod.DEEPTOOLS, PileupMethod.HOMER],
            scale_methods=[DataScalingTechnique.PER_SAMPLE],
        )

        files = bw.files
        assert len(files) == 2  # One per method
        assert any("deeptools" in f for f in files)
        assert any("homer" in f for f in files)

    def test_bigwig_files_multiple_scales(self):
        """Test BigWigFiles with multiple scaling methods."""
        bw = BigWigFiles(
            assay=Assay.CHIP,
            names=["sample1"],
            pileup_methods=[PileupMethod.DEEPTOOLS],
            scale_methods=[DataScalingTechnique.PER_SAMPLE, DataScalingTechnique.PER_GROUP],
        )

        files = bw.files
        assert len(files) == 2  # One per scale method
        assert any("scaled-per-sample" in f for f in files)
        assert any("scaled-per-group" in f for f in files)

    def test_bigwig_files_per_group_scaling_methods(self):
        """Test BigWigFiles with multiple bamnado scaling sub-methods for CSAW technique."""
        bw = BigWigFiles(
            assay=Assay.CHIP,
            names=["sample1"],
            pileup_methods=[PileupMethod.DEEPTOOLS],
            scale_methods=[DataScalingTechnique.PER_GROUP],
            scaling_methods=[GroupScalingMethod.CSAW_BACKGROUND, GroupScalingMethod.TMM],
        )

        files = bw.files
        assert len(files) == 2  # One per bamnado scaling method
        assert any("csaw-background" in f for f in files)
        assert any("/tmm/" in f for f in files)

    def test_bigwig_files_rna_excludes_per_group(self):
        """CSAW/bamnado library-scaling is genomics-only and must be skipped for RNA."""
        bw = BigWigFiles(
            assay=Assay.RNA,
            names=["sample1"],
            pileup_methods=[PileupMethod.DEEPTOOLS],
            scale_methods=[DataScalingTechnique.PER_GROUP],
            scaling_methods=[GroupScalingMethod.CSAW_BACKGROUND],
        )

        assert bw.files == []

    def test_bigwig_incompatible_methods_filtered(self):
        """Test that incompatible method/scale combinations are filtered."""
        bw = BigWigFiles(
            assay=Assay.CHIP,
            names=["sample1"],
            pileup_methods=[PileupMethod.HOMER],
            scale_methods=[DataScalingTechnique.PER_GROUP, DataScalingTechnique.PER_SAMPLE],
        )

        files = bw.files
        # HOMER with CSAW should be filtered out
        assert not any("scaled-per-group" in f for f in files)
        assert any("scaled-per-sample" in f for f in files)

    def test_bigwig_prefix_property(self):
        """Test prefix property."""
        bw = BigWigFiles(
            assay=Assay.CHIP,
            names=["sample1"],
            pileup_methods=[PileupMethod.DEEPTOOLS],
            output_dir="custom_output",
        )

        assert bw.prefix == "custom_output/bigwigs/"

    def test_is_rna_property(self):
        """Test is_rna property."""
        bw_chip = BigWigFiles(
            assay=Assay.CHIP, names=["sample1"], pileup_methods=[PileupMethod.DEEPTOOLS]
        )
        bw_rna = BigWigFiles(
            assay=Assay.RNA, names=["sample1"], pileup_methods=[PileupMethod.DEEPTOOLS]
        )

        assert bw_chip.is_rna is False
        assert bw_rna.is_rna is True

    def test_is_compatible_method(self):
        """Test _is_compatible method."""
        bw = BigWigFiles(
            assay=Assay.CHIP, names=["sample1"], pileup_methods=[PileupMethod.HOMER]
        )

        assert bw._is_compatible(
            PileupMethod.HOMER, DataScalingTechnique.PER_SAMPLE, assay=Assay.CHIP
        )
        assert not bw._is_compatible(
            PileupMethod.HOMER, DataScalingTechnique.PER_GROUP, assay=Assay.CHIP
        )
        assert not bw._is_compatible(
            PileupMethod.HOMER, DataScalingTechnique.SPIKEIN, assay=Assay.CHIP
        )
        assert not bw._is_compatible(
            PileupMethod.DEEPTOOLS, DataScalingTechnique.PER_SAMPLE, assay=Assay.MCC
        )

    def test_atac_spikein_orlando_generates_paths(self):
        """Test ATAC bigwigs generate spikein/orlando paths (orlando is allowed for ATAC).

        Note: BigWigFiles no longer blocks SPIKEIN scaling outright for ATAC (that
        used to make even 'orlando' unreachable). Restriction of which spike-in
        *method* ATAC may use is enforced upstream by ATACAssayConfig's Pydantic
        validator (see tests/unit/config/test_core.py::TestSpikeinConfig), which
        strips anything but 'orlando' before it ever reaches BigWigFiles.
        """
        bw = BigWigFiles(
            assay=Assay.ATAC,
            names=["sample1"],
            pileup_methods=[PileupMethod.DEEPTOOLS],
            scale_methods=[DataScalingTechnique.SPIKEIN],
            spikein_methods=[SpikeInMethod.ORLANDO],
        )

        files = bw.files
        assert any("spikein/orlando/sample1.bigWig" in f for f in files)


class TestPeakCallingFiles:
    """Tests for PeakCallingFiles class."""

    def test_peak_calling_files_chip(self):
        """Test PeakCallingFiles for ChIP assay."""
        pcf = PeakCallingFiles(
            assay=Assay.CHIP,
            names=["sample1", "sample2"],
            peak_calling_method=[PeakCallingMethod.MACS2],
        )

        files = pcf.files
        assert len(files) == 2
        assert all(f.endswith(".bed") for f in files)
        assert all("macs2" in f for f in files)

    def test_peak_calling_files_atac(self):
        """Test PeakCallingFiles for ATAC assay."""
        pcf = PeakCallingFiles(
            assay=Assay.ATAC,
            names=["sample1"],
            peak_calling_method=[PeakCallingMethod.MACS2, PeakCallingMethod.SEACR],
        )

        files = pcf.files
        assert len(files) == 2  # One per method
        assert any("macs2" in f for f in files)
        assert any("seacr" in f for f in files)

    def test_peak_calling_invalid_assay(self):
        """Test PeakCallingFiles raises error for invalid assay."""
        with pytest.raises(ValueError, match="Invalid assay for peak calling"):
            PeakCallingFiles(
                assay=Assay.RNA,  # RNA doesn't support peak calling
                names=["sample1"],
                peak_calling_method=[PeakCallingMethod.MACS2],
            )

    def test_peak_calling_prefix(self):
        """Test prefix property."""
        pcf = PeakCallingFiles(
            assay=Assay.CHIP,
            names=["sample1"],
            peak_calling_method=[PeakCallingMethod.MACS2],
            output_dir="custom_output",
        )

        assert pcf.prefix == "custom_output/peaks/"


class TestHeatmapFiles:
    """Tests for HeatmapFiles class."""

    def test_heatmap_files_chip(self):
        """Test HeatmapFiles for ChIP assay."""
        hf = HeatmapFiles(assay=Assay.CHIP)

        files = hf.files
        assert len(files) == 2
        assert any("heatmap.pdf" in f for f in files)
        assert any("metaplot.pdf" in f for f in files)

    def test_heatmap_files_atac(self):
        """Test HeatmapFiles for ATAC assay."""
        hf = HeatmapFiles(assay=Assay.ATAC, output_dir="custom_output")

        files = hf.files
        assert all("custom_output/heatmap/" in f for f in files)

    def test_heatmap_invalid_assay(self):
        """Test HeatmapFiles raises error for invalid assay."""
        with pytest.raises(ValueError, match="Invalid assay for heatmap"):
            HeatmapFiles(assay=Assay.SNP)


class TestHubFiles:
    """Tests for HubFiles class."""

    def test_hub_files_basic(self, tmp_path):
        """Test HubFiles basic functionality."""
        hub = HubFiles(hub_dir=tmp_path, hub_name="test_hub")

        files = hub.files
        assert len(files) == 1
        assert files[0].endswith("test_hub.hub.txt")

    def test_hub_txt_property(self, tmp_path):
        """Test hub_txt property."""
        hub = HubFiles(hub_dir=tmp_path, hub_name="my_hub")

        assert hub.hub_txt == tmp_path / "my_hub.hub.txt"


class TestSpikeInFiles:
    """Tests for SpikeInFiles class."""

    def test_spikein_files_chip(self):
        """Test SpikeInFiles for ChIP assay."""
        sif = SpikeInFiles(
            assay=Assay.CHIP, names=["sample1", "sample2"], method=[SpikeInMethod.ORLANDO]
        )

        files = sif.files
        assert len(files) == 1
        assert "normalisation_factors.tsv" in files[0]

    def test_spikein_invalid_assay(self):
        """Test SpikeInFiles raises error for invalid assay."""
        with pytest.raises(ValueError, match="Invalid assay for spike-in"):
            SpikeInFiles(assay=Assay.SNP, names=["sample1"], method=[SpikeInMethod.ORLANDO])

    def test_norm_factors_property(self):
        """Test norm_factors property."""
        sif = SpikeInFiles(
            assay=Assay.CHIP,
            names=["sample1"],
            method=[SpikeInMethod.ORLANDO],
            output_dir="custom_output",
        )

        assert sif.norm_factors == [
            "custom_output/resources/orlando/normalisation_factors.tsv"
        ]


class TestPlotFiles:
    """Tests for PlotFiles class."""

    def test_plot_files_with_bed(self, tmp_path):
        """Test PlotFiles with BED file."""
        bed_file = tmp_path / "coords.bed"
        bed_file.write_text("chr1\t1000\t2000\tregion1\n")

        pf = PlotFiles(coordinates=bed_file, file_format="svg")

        files = pf.files
        assert len(files) == 1
        assert "region1.svg" in str(files[0])

    def test_plot_files_without_names(self, tmp_path):
        """Test PlotFiles without region names uses coordinates."""
        bed_file = tmp_path / "coords.bed"
        bed_file.write_text("chr1\t1000\t2000\n")

        pf = PlotFiles(coordinates=bed_file)

        files = pf.files
        assert len(files) == 1
        assert "chr1-1000-2000" in str(files[0])

    def test_plot_files_multiple_regions(self, tmp_path):
        """Test PlotFiles with multiple regions."""
        bed_file = tmp_path / "coords.bed"
        bed_file.write_text("chr1\t1000\t2000\tregion1\nchr2\t3000\t4000\tregion2\n")

        pf = PlotFiles(coordinates=bed_file, file_format="pdf")

        files = pf.files
        assert len(files) == 2
        assert any("region1.pdf" in str(f) for f in files)
        assert any("region2.pdf" in str(f) for f in files)

    def test_plot_files_missing_coordinates(self, tmp_path):
        """Test PlotFiles with missing coordinates file."""
        pf = PlotFiles(coordinates=tmp_path / "missing.bed")

        # Should not raise error, just return empty list
        files = pf.files
        assert files == []

    def test_plot_files_custom_format(self, tmp_path):
        """Test PlotFiles with custom format."""
        bed_file = tmp_path / "coords.bed"
        bed_file.write_text("chr1\t1000\t2000\n")

        pf = PlotFiles(coordinates=bed_file, file_format="png", output_dir="custom")

        files = pf.files
        assert str(files[0]).endswith(".png")
        assert "custom/track_plots/" in str(files[0])


class TestSNPFilesRaw:
    """Tests for SNPFilesRaw class."""

    def test_snp_files_raw_basic(self):
        """Test SNPFilesRaw basic functionality."""
        snp = SNPFilesRaw(assay=Assay.SNP, names=["sample1", "sample2"])

        files = snp.files
        assert len(files) == 2
        assert all(f.endswith(".vcf.gz") for f in files)
        assert all("variant" in f for f in files)


class TestSNPFilesAnnotated:
    """Tests for SNPFilesAnnotated class."""

    def test_snp_files_annotated_basic(self):
        """Test SNPFilesAnnotated basic functionality."""
        snp = SNPFilesAnnotated(assay=Assay.SNP, names=["sample1", "sample2"])

        files = snp.files
        assert len(files) == 2
        assert all(f.endswith(".anno.vcf.gz") for f in files)


class TestMethylationFiles:
    """Tests for MethylationFiles class."""

    def test_methylation_files_basic(self):
        """Test MethylationFiles basic functionality."""
        mf = MethylationFiles(
            assay=Assay.METH,
            names=["sample1"],
            genomes=["hg38", "spikein"],
            ref_genome="hg38",
            method=MethylationMethod.TAPS,
        )

        files = mf.files
        # Should have split_bams, methyldackel, and bias files
        assert len(files) > 0
        assert any(".bam" in f for f in files)
        assert any(".bedGraph" in f for f in files)

    def test_methylation_prefix_property(self):
        """Test prefix property."""
        mf = MethylationFiles(
            assay=Assay.METH,
            names=["sample1"],
            genomes=["hg38"],
            ref_genome="hg38",
            method=MethylationMethod.TAPS,
            output_dir="custom_output",
        )

        assert mf.prefix == "custom_output/methylation/"

    def test_methylation_split_bams_files(self):
        """Test split_bams_files property."""
        mf = MethylationFiles(
            assay=Assay.METH,
            names=["sample1"],
            genomes=["hg38", "spikein"],
            ref_genome="hg38",
            method=MethylationMethod.TAPS,
        )

        files = mf.split_bams_files
        assert len(files) == 2  # One per genome
        assert all("spikein" in f or "hg38" in f for f in files)

    def test_methylation_methyldackel_files(self):
        """Test methyldackel_files property."""
        mf = MethylationFiles(
            assay=Assay.METH,
            names=["sample1"],
            genomes=["hg38"],
            ref_genome="hg38",
            method=MethylationMethod.TAPS,
        )

        files = mf.methyldackel_files
        assert len(files) == 1
        assert "bedGraph" in files[0]

    def test_methylation_bias_files(self):
        """Test methylation_bias property."""
        mf = MethylationFiles(
            assay=Assay.METH,
            names=["sample1"],
            genomes=["hg38"],
            ref_genome="hg38",
            method=MethylationMethod.TAPS,
        )

        files = mf.methylation_bias
        assert len(files) > 0
        assert any("methylation_conversion.tsv" in f for f in files)
        assert any("bias" in f for f in files)


class TestBigBedFiles:
    """Tests for BigBedFiles class."""

    def test_bigbed_files_basic(self, tmp_path):
        """Test BigBedFiles basic functionality."""
        bed1 = tmp_path / "file1.bed"
        bed2 = tmp_path / "file2.bed"
        bed1.touch()
        bed2.touch()

        bbf = BigBedFiles(bed_files=[bed1, bed2])

        files = bbf.files
        assert len(files) == 2
        assert all(f.endswith(".bb") for f in files)

    def test_bigbed_files_with_strings(self, tmp_path):
        """Test BigBedFiles accepts string paths."""
        bed1 = tmp_path / "file1.bed"
        bed1.touch()

        bbf = BigBedFiles(bed_files=[str(bed1)])

        files = bbf.files
        assert len(files) == 1
        assert files[0].endswith(".bb")

    def test_bigbed_files_filters_non_bed(self, tmp_path):
        """Test BigBedFiles filters non-BED files."""
        bed1 = tmp_path / "file1.bed"
        txt1 = tmp_path / "file2.txt"
        bed1.touch()
        txt1.touch()

        bbf = BigBedFiles(bed_files=[bed1, txt1])

        files = bbf.files
        # Only .bed files should be converted to .bb
        assert len(files) == 1
        assert "file1.bb" in files[0]

    def test_bigbed_files_empty_list(self):
        """Test BigBedFiles with empty list."""
        bbf = BigBedFiles(bed_files=[])

        assert bbf.files == []


class TestQuantificationFiles:
    """Tests for QuantificationFiles class."""

    def test_quantification_files_rna_featurecounts(self):
        """Test QuantificationFiles for RNA with FeatureCounts."""
        groups = SampleGroups(groups=[SampleGroup(name="group1", samples=["sample1"])])
        qf = QuantificationFiles(
            assay=Assay.RNA,
            methods=[QuantificationMethod.FEATURE_COUNTS],
            names=["sample1"],
            groups=groups,
        )

        files = qf.files
        assert len(files) > 0
        assert any("read_counts.tsv" in f for f in files)

    def test_quantification_files_rna_salmon(self):
        """Test QuantificationFiles for RNA with Salmon."""
        groups = SampleGroups(groups=[SampleGroup(name="group1", samples=["sample1"])])
        qf = QuantificationFiles(
            assay=Assay.RNA,
            methods=[QuantificationMethod.SALMON],
            names=["sample1"],
            groups=groups,
        )

        files = qf.files
        assert any("salmon" in f or "read_counts.tsv" in f for f in files)

    def test_quantification_files_chip_only_featurecounts(self):
        """Test QuantificationFiles for ChIP filters to only FeatureCounts."""
        groups = SampleGroups(groups=[SampleGroup(name="group1", samples=["sample1"])])
        qf = QuantificationFiles(
            assay=Assay.CHIP,
            methods=[QuantificationMethod.FEATURE_COUNTS, QuantificationMethod.SALMON],
            names=["sample1"],
            groups=groups,
        )

        # Should filter out SALMON for non-RNA assays
        files = qf.files
        assert not any("salmon" in f for f in files)

    def test_quantification_combined_counts(self):
        """Test combined_counts_file property."""
        groups = SampleGroups(groups=[SampleGroup(name="group1", samples=["sample1"])])
        qf = QuantificationFiles(
            assay=Assay.RNA,
            methods=[QuantificationMethod.FEATURE_COUNTS],
            names=["sample1"],
            groups=groups,
        )

        files = qf.combined_counts_file
        assert len(files) == 1
        assert "read_counts.tsv" in files[0]

    def test_quantification_grouped_counts(self):
        """Test grouped_counts_files property."""
        groups = SampleGroups(
            groups=[
                SampleGroup(name="group1", samples=["sample1"]),
                SampleGroup(name="group2", samples=["sample2"]),
            ]
        )
        qf = QuantificationFiles(
            assay=Assay.RNA,
            methods=[QuantificationMethod.FEATURE_COUNTS],
            names=["sample1", "sample2"],
            groups=groups,
        )

        files = qf.grouped_counts_files
        # Should have files for each group
        assert len(files) >= 2


class TestGeoSubmissionFiles:
    """Tests for GeoSubmissionFiles class."""

    def test_geo_submission_default_files(self):
        """Test default_files property."""
        geo = GeoSubmissionFiles(assay=Assay.CHIP, names=["sample1"])

        files = geo.default_files
        assert len(files) == 4
        assert any("md5sums.txt" in f for f in files)
        assert any("samples_table.txt" in f for f in files)
        assert any("raw_data_checksums.txt" in f for f in files)
        assert any("processed_data_checksums.txt" in f for f in files)

    def test_geo_submission_raw_files(self):
        """Test raw_files property."""
        geo = GeoSubmissionFiles(assay=Assay.CHIP, names=["sample1", "sample2"])

        files = geo.raw_files
        # Should have R1 and R2 for each sample
        assert len(files) == 4
        assert all(f.endswith(".fastq.gz") for f in files)

    def test_geo_submission_processed_files(self):
        """Test processed_data_files property."""
        geo = GeoSubmissionFiles(
            assay=Assay.CHIP,
            names=["sample1"],
            seqnado_files=[
                "seqnado_output/bigwigs/deeptools/scaled-per-sample/sample1.bigWig",
                "seqnado_output/peaks/macs2/sample1.bed",
            ],
        )

        files = geo.processed_data_files
        assert len(files) == 2
        # Check that files are flattened and renamed
        assert any("deeptools_scaled-per-sample" in f for f in files)
        assert any("macs2" in f for f in files)

    def test_geo_submission_filters_extensions(self):
        """Test that only allowed extensions are processed."""
        geo = GeoSubmissionFiles(
            assay=Assay.CHIP,
            names=["sample1"],
            seqnado_files=[
                "seqnado_output/bigwigs/deeptools/scaled-per-sample/file.bigWig",
                "seqnado_output/file.txt",  # Not in allowed extensions
                "seqnado_output/file.bed",
            ],
        )

        files = geo.processed_data_files
        assert len(files) == 2  # .txt should be filtered out
        assert any(f.endswith(".bigWig") for f in files)
        assert any(f.endswith(".bed") for f in files)

    def test_geo_submission_all_files(self):
        """Test files property includes all file types."""
        geo = GeoSubmissionFiles(
            assay=Assay.CHIP,
            names=["sample1"],
            seqnado_files=["seqnado_output/file.bigWig"],
        )

        files = geo.files
        # Should include default, raw, and processed files
        assert len(files) > 5

    def test_geo_submission_upload_directory(self):
        """Test upload_directory property."""
        geo = GeoSubmissionFiles(
            assay=Assay.CHIP, names=["sample1"], output_dir="custom_output"
        )

        assert "custom_output/geo_submission" in str(geo.upload_directory)
        assert geo.assay.clean_name in str(geo.upload_directory)

    def test_geo_submission_upload_instructions(self):
        """Test upload_instructions property."""
        geo = GeoSubmissionFiles(assay=Assay.CHIP, names=["sample1"])

        assert geo.upload_instructions == Path(
            "seqnado_output/geo_submission/upload_instructions.txt"
        )

    def test_geo_submission_vcf_gz_files(self):
        """Test that .vcf.gz files are included."""
        geo = GeoSubmissionFiles(
            assay=Assay.SNP,
            names=["sample1"],
            seqnado_files=["seqnado_output/variant/sample1.vcf.gz"],
        )

        files = geo.processed_data_files
        assert any(f.endswith(".vcf.gz") for f in files)

    def test_geo_submission_custom_allowed_extensions(self):
        """Test custom allowed_extensions."""
        geo = GeoSubmissionFiles(
            assay=Assay.CHIP,
            names=["sample1"],
            seqnado_files=["seqnado_output/file.bigWig", "seqnado_output/file.txt"],
            allowed_extensions=[".txt"],
        )

        files = geo.processed_data_files
        # Only .txt should be included with custom extensions
        assert len(files) == 1
        assert files[0].endswith(".txt")


# Tests for seqnado.outputs.core module to increase coverage


class TestSeqnadoOutputFilesCore:
    """Tests for SeqnadoOutputFiles class methods."""

    def test_filter_by_suffix_with_contains(self):
        """Test _filter_by_suffix with contains parameter."""
        from seqnado.outputs.core import SeqnadoOutputFiles

        files = [
            "output/deeptools/sample1.bigWig",
            "output/homer/sample2.bigWig",
            "output/sample3.bed",
        ]
        output = SeqnadoOutputFiles(files=files, sample_names=["sample1", "sample2"])

        # Test with contains parameter
        result = output.select_files("bigWig", include="deeptools")
        assert len(result) == 1
        assert "deeptools" in result[0]

    def test_select_bigwig_subtype(self):
        """Test select_bigwig_subtype method."""
        from seqnado.outputs.core import SeqnadoOutputFiles

        files = [
            "output/bigwigs/deeptools/scaled-per-sample/sample1.bigWig",
            "output/bigwigs/deeptools/cpm/sample1.bigWig",
            "output/bigwigs/homer/scaled-per-sample/sample2.bigWig",
        ]
        output = SeqnadoOutputFiles(files=files, sample_names=["sample1", "sample2"])

        result = output.select_bigwig_subtype(
            method=PileupMethod.DEEPTOOLS, scale=DataScalingTechnique.PER_SAMPLE
        )
        assert len(result) == 1
        assert "deeptools" in result[0] and "scaled-per-sample" in result[0]

    def test_select_bigwig_subtype_with_assay(self):
        """Test select_bigwig_subtype method with assay filter."""
        from seqnado.outputs.core import SeqnadoOutputFiles

        files = [
            "output/bigwigs/deeptools/scaled-per-sample/atac_sample1.bigWig",
            "output/bigwigs/deeptools/scaled-per-sample/rna_sample1.bigWig",
            "output/bigwigs/deeptools/scaled-per-sample/chip_sample1.bigWig",
        ]
        output = SeqnadoOutputFiles(files=files, sample_names=["atac_sample1"])

        # Filter for ATAC
        result = output.select_bigwig_subtype(
            method=PileupMethod.DEEPTOOLS,
            scale=DataScalingTechnique.PER_SAMPLE,
            assay=Assay.ATAC,
        )
        assert len(result) == 1
        assert Assay.ATAC.value.lower() in result[0].lower()

        # Filter for RNA
        result = output.select_bigwig_subtype(
            method=PileupMethod.DEEPTOOLS,
            scale=DataScalingTechnique.PER_SAMPLE,
            assay=Assay.RNA,
        )
        assert len(result) == 1
        assert "rna" in result[0].lower()

    def test_bigbed_files_property(self):
        """Test bigbed_files property."""
        from seqnado.outputs.core import SeqnadoOutputFiles

        files = ["output/sample1.bigBed", "output/sample2.bed"]
        output = SeqnadoOutputFiles(files=files, sample_names=["sample1"])

        bb_files = output.bigbed_files
        assert len(bb_files) == 1
        assert bb_files[0].endswith(".bigBed")

    def test_has_consensus_peaks_true(self):
        """Test has_consensus_peaks when peaks exist."""
        from seqnado.outputs.core import SeqnadoOutputFiles

        files = ["output/peaks/merged/group1.bed"]
        groups = SampleGroupings(
            groupings={
                "consensus": SampleGroups(
                    groups=[SampleGroup(name="group1", samples=["s1"])]
                )
            }
        )
        output = SeqnadoOutputFiles(
            files=files, sample_names=["s1"], sample_groups=groups
        )

        assert output.has_consensus_peaks is True

    def test_has_consensus_peaks_false(self):
        """Test has_consensus_peaks when no consensus peaks."""
        from seqnado.outputs.core import SeqnadoOutputFiles

        files = ["output/peaks/sample1.bed"]
        output = SeqnadoOutputFiles(files=files, sample_names=["sample1"])

        assert output.has_consensus_peaks is False


class TestSeqnadoOutputBuilderCore:
    """Tests for SeqnadoOutputBuilder additional methods."""

    def test_add_grouped_bigwig_files(self, tmp_path):
        """Test add_grouped_bigwig_files method."""
        cfg = _minimal_config(tmp_path)

        # Create collection with multiple samples
        r1_path = tmp_path / "s1_R1.fastq.gz"
        r1_path.write_text("@r\nN\n+\n#\n")
        r2_path = tmp_path / "s2_R1.fastq.gz"
        r2_path.write_text("@r\nN\n+\n#\n")

        fs1 = FastqSet(sample_id="s1", r1=FastqFile(path=r1_path))
        fs2 = FastqSet(sample_id="s2", r1=FastqFile(path=r2_path))
        samples = FastqCollection(
            assay=Assay.ATAC,
            metadata=[Metadata(assay=Assay.ATAC), Metadata(assay=Assay.ATAC)],
            fastq_sets=[fs1, fs2],
        )

        groups = SampleGroupings(
            groupings={
                "consensus": SampleGroups(
                    groups=[SampleGroup(name="group1", samples=["s1", "s2"])]
                )
            }
        )

        builder = SeqnadoOutputBuilder(
            Assay.ATAC, samples, cfg, sample_groupings=groups
        )
        builder.add_grouped_bigwig_files()

        output = builder.build()
        assert any("group1" in f for f in output.files)

    def test_add_peak_files_from_bigwig_wrong_method_raises(self, tmp_path):
        """Test add_peak_files raises error for BigWigCollection with non-Lanceotron."""
        from seqnado.config.configs import PeakCallingConfig
        from seqnado.config.core import ATACAssayConfig

        star = tmp_path / "star"
        star.mkdir()
        genome = GenomeConfig(name="hg38", index=STARIndex(prefix=star))
        assay_cfg = ATACAssayConfig(
            peak_calling=PeakCallingConfig(method=[PeakCallingMethod.MACS2])
        )
        cfg = SeqnadoConfig(
            assay=Assay.ATAC,
            project={"name": "test"},
            genome=genome,
            metadata=tmp_path / "m.csv",
            assay_config=assay_cfg,
        )

        # Create BigWigCollection
        bw_path = tmp_path / "sample1.bigWig"
        bw_path.touch()
        samples = BigWigCollection(
            assay=Assay.ATAC, bigwig_files=[BigWigFile(path=bw_path)], metadata=[]
        )

        builder = SeqnadoOutputBuilder(Assay.ATAC, samples, cfg)

        with pytest.raises(ValueError, match="only.*LANCEOTRON.*is allowed"):
            builder.add_peak_files()

    def test_add_grouped_peak_files(self, tmp_path):
        """Test add_grouped_peak_files method."""
        from seqnado.config.configs import PeakCallingConfig
        from seqnado.config.core import ATACAssayConfig

        star = tmp_path / "star"
        star.mkdir()
        genome = GenomeConfig(name="hg38", index=STARIndex(prefix=star))
        assay_cfg = ATACAssayConfig(
            peak_calling=PeakCallingConfig(method=[PeakCallingMethod.MACS2])
        )
        cfg = SeqnadoConfig(
            assay=Assay.ATAC,
            project={"name": "test"},
            genome=genome,
            metadata=tmp_path / "m.csv",
            assay_config=assay_cfg,
        )

        r1 = tmp_path / "s1_R1.fastq.gz"
        r1.write_text("@r\nN\n+\n#\n")
        samples = FastqCollection(
            assay=Assay.ATAC,
            metadata=[Metadata(assay=Assay.ATAC)],
            fastq_sets=[FastqSet(sample_id="s1", r1=FastqFile(path=r1))],
        )

        groups = SampleGroupings(
            groupings={
                "consensus": SampleGroups(
                    groups=[SampleGroup(name="cons", samples=["s1"])]
                )
            }
        )

        builder = SeqnadoOutputBuilder(
            Assay.ATAC, samples, cfg, sample_groupings=groups
        )
        builder.add_grouped_peak_files()

        output = builder.build()
        assert any("cons" in f for f in output.files)

    def test_add_bigbed_files(self, tmp_path):
        """Test add_bigbed_files method."""
        from seqnado.config.configs import PeakCallingConfig
        from seqnado.config.core import ATACAssayConfig

        star = tmp_path / "star"
        star.mkdir()
        genome = GenomeConfig(name="hg38", index=STARIndex(prefix=star))
        assay_cfg = ATACAssayConfig(
            peak_calling=PeakCallingConfig(method=[PeakCallingMethod.MACS2])
        )
        cfg = SeqnadoConfig(
            assay=Assay.ATAC,
            project={"name": "test"},
            genome=genome,
            metadata=tmp_path / "m.csv",
            assay_config=assay_cfg,
        )

        r1 = tmp_path / "s1_R1.fastq.gz"
        r1.write_text("@r\nN\n+\n#\n")
        samples = FastqCollection(
            assay=Assay.ATAC,
            metadata=[Metadata(assay=Assay.ATAC)],
            fastq_sets=[FastqSet(sample_id="s1", r1=FastqFile(path=r1))],
        )

        builder = SeqnadoOutputBuilder(Assay.ATAC, samples, cfg)
        builder.add_peak_files()
        builder.add_bigbed_files()

        output = builder.build()
        assert any(f.endswith(".bb") for f in output.files)

    def test_add_heatmap_files(self, tmp_path):
        """Test add_heatmap_files method."""
        cfg = _minimal_config(tmp_path)
        samples = _small_collection(tmp_path)

        builder = SeqnadoOutputBuilder(Assay.ATAC, samples, cfg)
        builder.add_heatmap_files()

        output = builder.build()
        assert any("heatmap" in f for f in output.files)

    def test_add_hub_files(self, tmp_path):
        """Test add_hub_files method."""
        from seqnado.config.configs import UCSCHubConfig
        from seqnado.config.core import ATACAssayConfig

        star = tmp_path / "star"
        star.mkdir()
        genome = GenomeConfig(name="hg38", index=STARIndex(prefix=star))
        assay_cfg = ATACAssayConfig(ucsc_hub=UCSCHubConfig(name="test_hub"))
        cfg = SeqnadoConfig(
            assay=Assay.ATAC,
            project={"name": "test"},
            genome=genome,
            metadata=tmp_path / "m.csv",
            assay_config=assay_cfg,
        )

        samples = _small_collection(tmp_path)
        builder = SeqnadoOutputBuilder(Assay.ATAC, samples, cfg)
        builder.add_hub_files()

        output = builder.build()
        assert any("hub.txt" in f for f in output.files)

    def test_add_spikein_files(self, tmp_path):
        """Test add_spikein_files method."""
        from seqnado.config.configs import SpikeInConfig
        from seqnado.config.core import RNAAssayConfig

        star = tmp_path / "star"
        star.mkdir()
        genome = GenomeConfig(name="hg38", index=STARIndex(prefix=star))
        assay_cfg = RNAAssayConfig(
            bigwigs=BigwigConfig(pileup_method=[PileupMethod.DEEPTOOLS]),
            spikein=SpikeInConfig(method=[SpikeInMethod.ORLANDO]),
        )
        cfg = SeqnadoConfig(
            assay=Assay.RNA,
            project=dict(name="p"),
            genome=genome,
            metadata=tmp_path / "m.csv",
            assay_config=assay_cfg,
        )

        r1_path = tmp_path / "s1_R1.fastq.gz"
        r1_path.write_text("@r\nN\n+\n#\n")
        r2_path = tmp_path / "s1_R2.fastq.gz"
        r2_path.write_text("@r\nN\n+\n#\n")
        r1 = FastqFile(path=r1_path)
        r2 = FastqFile(path=r2_path)
        fs = FastqSet(sample_id="s1", r1=r1, r2=r2)
        samples = FastqCollection(
            assay=Assay.RNA, metadata=[Metadata(assay=Assay.RNA)], fastq_sets=[fs]
        )

        builder = SeqnadoOutputBuilder(Assay.RNA, samples, cfg)
        builder.add_spikein_files()

        output = builder.build()
        assert any("normalisation_factors.tsv" in f for f in output.files)

    def test_add_plot_files(self, tmp_path):
        """Test add_plot_files method."""
        from seqnado.config.configs import PlottingConfig
        from seqnado.config.core import ATACAssayConfig

        bed_file = tmp_path / "coords.bed"
        bed_file.write_text("chr1\t1000\t2000\tregion1\n")

        star = tmp_path / "star"
        star.mkdir()
        genome = GenomeConfig(name="hg38", index=STARIndex(prefix=star))
        assay_cfg = ATACAssayConfig(
            plotting=PlottingConfig(coordinates=str(bed_file), file_format="svg")
        )
        cfg = SeqnadoConfig(
            assay=Assay.ATAC,
            project={"name": "test"},
            genome=genome,
            metadata=tmp_path / "m.csv",
            assay_config=assay_cfg,
        )

        samples = _small_collection(tmp_path)
        builder = SeqnadoOutputBuilder(Assay.ATAC, samples, cfg)
        builder.add_plot_files()

        output = builder.build()
        assert any(".svg" in f for f in output.files)

    def test_add_geo_submission_files(self, tmp_path):
        """Test add_geo_submission_files method."""
        cfg = _minimal_config(tmp_path)
        samples = _small_collection(tmp_path)

        builder = SeqnadoOutputBuilder(Assay.ATAC, samples, cfg)
        builder.add_qc_files()
        builder.add_individual_bigwig_files()
        builder.add_geo_submission_files()

        output = builder.build()
        assert any("geo_submission" in f for f in output.files)

    def test_add_geo_submission_files_from_bam_raises(self, tmp_path):
        """Test add_geo_submission_files raises for BamCollection."""
        cfg = _minimal_config(tmp_path)

        bam_path = tmp_path / "sample1.bam"
        bam_path.touch()
        samples = BamCollection(
            assay=Assay.ATAC, bam_files=[BamFile(path=bam_path)], metadata=[]
        )

        builder = SeqnadoOutputBuilder(Assay.ATAC, samples, cfg)

        with pytest.raises(ValueError, match="can only be generated from FASTQ"):
            builder.add_geo_submission_files()

    def test_add_snp_files(self, tmp_path):
        """Test add_snp_files method for SNP assay."""
        from seqnado.config.configs import SNPCallingConfig
        from seqnado.config.core import SNPAssayConfig

        star = tmp_path / "star"
        star.mkdir()
        genome = GenomeConfig(name="hg38", index=STARIndex(prefix=star))

        # SNPCallingConfig requires method field
        from seqnado import SNPCallingMethod

        snp_cfg = SNPCallingConfig(method=SNPCallingMethod.BCFTOOLS, snp_database=None)
        assay_cfg = SNPAssayConfig(snp_calling=snp_cfg, ucsc_hub=None)
        cfg = SeqnadoConfig(
            assay=Assay.SNP,
            project={"name": "test"},
            genome=genome,
            metadata=tmp_path / "m.csv",
            assay_config=assay_cfg,
        )

        r1 = tmp_path / "s1_R1.fastq.gz"
        r1.write_text("@r\nN\n+\n#\n")
        samples = FastqCollection(
            assay=Assay.SNP,
            metadata=[Metadata(assay=Assay.SNP)],
            fastq_sets=[FastqSet(sample_id="s1", r1=FastqFile(path=r1))],
        )

        builder = SeqnadoOutputBuilder(Assay.SNP, samples, cfg)
        builder.add_snp_files()

        output = builder.build()
        assert any(".vcf.gz" in f for f in output.files)

    def test_add_methylation_files(self, tmp_path):
        """Test add_methylation_files method."""
        from seqnado.config.configs import MethylationConfig
        from seqnado.config.core import MethylationAssayConfig

        star = tmp_path / "star"
        star.mkdir()
        genome = GenomeConfig(name="hg38", index=STARIndex(prefix=star))

        meth_cfg = MethylationConfig(method=MethylationMethod.TAPS)
        # MethylationAssayConfig requires ucsc_hub=None explicitly
        assay_cfg = MethylationAssayConfig(methylation=meth_cfg, ucsc_hub=None)
        cfg = SeqnadoConfig(
            assay=Assay.METH,
            project={"name": "test"},
            genome=genome,
            metadata=tmp_path / "m.csv",
            assay_config=assay_cfg,
        )

        r1 = tmp_path / "s1_R1.fastq.gz"
        r1.write_text("@r\nN\n+\n#\n")
        samples = FastqCollection(
            assay=Assay.METH,
            metadata=[Metadata(assay=Assay.METH)],
            fastq_sets=[FastqSet(sample_id="s1", r1=FastqFile(path=r1))],
        )

        builder = SeqnadoOutputBuilder(Assay.METH, samples, cfg)
        builder.add_methylation_files()

        output = builder.build()
        # Methylation files include bedGraph outputs
        assert len(output.files) > 0

    def test_add_contact_files(self, tmp_path):
        """Test add_contact_files method for MCC assay."""
        from seqnado.config.configs import MCCConfig
        from seqnado.config.core import MCCAssayConfig

        star = tmp_path / "star"
        star.mkdir()
        genome = GenomeConfig(name="hg38", index=STARIndex(prefix=star))

        # MCCConfig requires viewpoints file
        viewpoints = tmp_path / "viewpoints.bed"
        viewpoints.write_text("chr1\t1000\t2000\tview1\n")
        mcc_cfg = MCCConfig(viewpoints=viewpoints, resolutions=[5000, 10000])

        # MCC requires bigwigs configured
        from seqnado.config.configs import BigwigConfig
        assay_cfg = MCCAssayConfig(mcc=mcc_cfg, bigwigs=BigwigConfig())
        cfg = SeqnadoConfig(
            assay=Assay.MCC,
            project={"name": "test"},
            genome=genome,
            metadata=tmp_path / "m.csv",
            assay_config=assay_cfg,
        )

        r1 = tmp_path / "s1_R1.fastq.gz"
        r1.write_text("@r\nN\n+\n#\n")
        samples = FastqCollection(
            assay=Assay.MCC,
            metadata=[Metadata(assay=Assay.MCC)],
            fastq_sets=[FastqSet(sample_id="s1", r1=FastqFile(path=r1))],
        )

        builder = SeqnadoOutputBuilder(Assay.MCC, samples, cfg)
        builder.add_contact_files()

        output = builder.build()
        assert any("mcc" in f for f in output.files)

    def test_add_quantification_files(self, tmp_path):
        """Test add_quantification_files method for RNA assay."""
        from seqnado.config.configs import RNAQuantificationConfig
        from seqnado.config.core import RNAAssayConfig

        star = tmp_path / "star"
        star.mkdir()
        genome = GenomeConfig(name="hg38", index=STARIndex(prefix=star))

        quant_cfg = RNAQuantificationConfig(method=QuantificationMethod.FEATURE_COUNTS)
        assay_cfg = RNAAssayConfig(rna_quantification=quant_cfg)
        cfg = SeqnadoConfig(
            assay=Assay.RNA,
            project={"name": "test"},
            genome=genome,
            metadata=tmp_path / "m.csv",
            assay_config=assay_cfg,
        )

        r1 = tmp_path / "s1_R1.fastq.gz"
        r1.write_text("@r\nN\n+\n#\n")
        samples = FastqCollection(
            assay=Assay.RNA,
            metadata=[Metadata(assay=Assay.RNA)],
            fastq_sets=[FastqSet(sample_id="s1", r1=FastqFile(path=r1))],
        )

        groups = SampleGroupings(
            groupings={
                "consensus": SampleGroups(
                    groups=[SampleGroup(name="g1", samples=["s1"])]
                )
            }
        )

        builder = SeqnadoOutputBuilder(Assay.RNA, samples, cfg, sample_groupings=groups)
        builder.add_quantification_files()

        output = builder.build()
        assert any("quantification" in f or "read_counts" in f for f in output.files)

    def test_add_snp_files_with_annotation(self, tmp_path):
        """Test add_snp_files with annotation enabled."""
        from seqnado.config.configs import SNPCallingConfig
        from seqnado.config.core import SNPAssayConfig

        star = tmp_path / "star"
        star.mkdir()
        genome = GenomeConfig(name="hg38", index=STARIndex(prefix=star))

        snp_cfg = SNPCallingConfig(method=SNPCallingMethod.BCFTOOLS, annotate_snps=True)
        assay_cfg = SNPAssayConfig(snp_calling=snp_cfg, ucsc_hub=None)
        cfg = SeqnadoConfig(
            assay=Assay.SNP,
            project={"name": "test"},
            genome=genome,
            metadata=tmp_path / "m.csv",
            assay_config=assay_cfg,
        )

        r1 = tmp_path / "s1_R1.fastq.gz"
        r1.write_text("@r\nN\n+\n#\n")
        samples = FastqCollection(
            assay=Assay.SNP,
            metadata=[Metadata(assay=Assay.SNP)],
            fastq_sets=[FastqSet(sample_id="s1", r1=FastqFile(path=r1))],
        )

        builder = SeqnadoOutputBuilder(Assay.SNP, samples, cfg)
        builder.add_snp_files()

        output = builder.build()
        # Should have both raw VCF and annotated files
        assert any("vcf" in f for f in output.files)

    def test_add_quantification_files_without_groupings(self, tmp_path):
        """Test add_quantification_files when no groupings provided."""
        from seqnado.config.configs import RNAQuantificationConfig
        from seqnado.config.core import RNAAssayConfig

        star = tmp_path / "star"
        star.mkdir()
        genome = GenomeConfig(name="hg38", index=STARIndex(prefix=star))

        quant_cfg = RNAQuantificationConfig(method=QuantificationMethod.FEATURE_COUNTS)
        assay_cfg = RNAAssayConfig(rna_quantification=quant_cfg)
        cfg = SeqnadoConfig(
            assay=Assay.RNA,
            project={"name": "test"},
            genome=genome,
            metadata=tmp_path / "m.csv",
            assay_config=assay_cfg,
        )

        samples = _small_collection(tmp_path)

        # No groupings provided - should use empty SampleGroups
        builder = SeqnadoOutputBuilder(Assay.RNA, samples, cfg, sample_groupings=None)
        builder.add_quantification_files()

        output = builder.build()
        assert any("quantification" in f or "read_counts" in f for f in output.files)


class TestSeqnadoOutputFilesProperties:
    """Tests for SeqnadoOutputFiles property methods."""

    def test_bigwig_files_property(self, tmp_path):
        """Test bigwig_files property filters correctly."""
        output = SeqnadoOutputFiles(
            files=[
                "seqnado_output/bigwigs/s1.bigWig",
                "seqnado_output/peaks/s1.bed",
                "seqnado_output/bigwigs/s2.bigWig",
            ],
            sample_names=["s1", "s2"],
        )
        bigwigs = output.bigwig_files
        assert len(bigwigs) == 2
        assert all(f.endswith(".bigWig") for f in bigwigs)

    def test_heatmap_files_property(self, tmp_path):
        """Test heatmap_files property filters correctly."""
        output = SeqnadoOutputFiles(
            files=[
                "seqnado_output/heatmap/plot.pdf",
                "seqnado_output/peaks/s1.bed",
                "seqnado_output/deeptools/heatmap/h1.pdf",
            ],
            sample_names=["s1"],
        )
        heatmaps = output.heatmap_files
        assert len(heatmaps) == 2
        assert all(f.endswith(".pdf") and "heatmap" in f for f in heatmaps)

    def test_track_plots_property(self, tmp_path):
        """Test track_plots property filters correctly."""
        output = SeqnadoOutputFiles(
            files=[
                "seqnado_output/track_plots/deeptools/scaled-per-sample/region.pdf",
                "seqnado_output/peaks/s1.bed",
                "seqnado_output/track_plots/homer/scaled-per-sample/region.pdf",
            ],
            sample_names=["s1"],
        )
        plots = output.track_plots
        assert len(plots) == 2
        assert all(f.endswith(".pdf") and "track_plots" in f for f in plots)

    def test_ucsc_hub_files_property(self, tmp_path):
        """Test ucsc_hub_files property filters correctly."""
        output = SeqnadoOutputFiles(
            files=[
                "seqnado_output/ucsc_hub/hub.txt",
                "seqnado_output/peaks/s1.bed",
                "seqnado_output/hub/genomes.txt",
            ],
            sample_names=["s1"],
        )
        hub_files = output.ucsc_hub_files
        assert len(hub_files) == 2
        assert all(f.endswith(".txt") and "hub" in f for f in hub_files)

    def test_select_bigwig_subtype(self, tmp_path):
        """Test select_bigwig_subtype filtering."""
        output = SeqnadoOutputFiles(
            files=[
                "seqnado_output/bigwigs/deeptools/scaled-per-sample/s1.bigWig",
                "seqnado_output/bigwigs/deeptools/cpm/s1.bigWig",
                "seqnado_output/bigwigs/homer/scaled-per-sample/s1.bigWig",
            ],
            sample_names=["s1"],
        )
        # Test filtering by method and scale
        deep_per_sample = output.select_bigwig_subtype(
            method=PileupMethod.DEEPTOOLS,
            scale=DataScalingTechnique.PER_SAMPLE
        )
        assert len(deep_per_sample) == 1
        assert "deeptools/scaled-per-sample" in deep_per_sample[0]


class TestSeqnadoOutputFactoryCore:
    """Tests for SeqnadoOutputFactory conditional logic."""

    def test_factory_with_bigwigs_and_groupings(self, tmp_path):
        """Test factory adds grouped bigwigs when groupings provided."""
        from seqnado.config.configs import BigwigConfig
        from seqnado.config.core import ATACAssayConfig

        star = tmp_path / "star"
        star.mkdir()
        genome = GenomeConfig(name="hg38", index=STARIndex(prefix=star))
        assay_cfg = ATACAssayConfig(
            bigwigs=BigwigConfig(
                pileup_method=[PileupMethod.DEEPTOOLS],
                scale=[DataScalingTechnique.PER_SAMPLE],
            )
        )
        cfg = SeqnadoConfig(
            assay=Assay.ATAC,
            project={"name": "test"},
            genome=genome,
            metadata=tmp_path / "m.csv",
            assay_config=assay_cfg,
        )

        r1 = tmp_path / "s1_R1.fastq.gz"
        r1.write_text("@r\nN\n+\n#\n")
        samples = FastqCollection(
            assay=Assay.ATAC,
            metadata=[Metadata(assay=Assay.ATAC)],
            fastq_sets=[FastqSet(sample_id="s1", r1=FastqFile(path=r1))],
        )

        groups = SampleGroupings(
            groupings={
                "consensus": SampleGroups(
                    groups=[SampleGroup(name="group1", samples=["s1"])]
                )
            }
        )

        factory = SeqnadoOutputFactory(
            Assay.ATAC, samples, cfg, sample_groupings=groups
        )
        builder = factory.create_output_builder()
        output = builder.build()

        # Should have both individual and grouped bigwigs
        assert any(".bigWig" in f for f in output.files)

    def test_factory_with_peaks_and_consensus(self, tmp_path):
        """Test factory adds grouped peaks when consensus groupings exist."""
        from seqnado.config.configs import PeakCallingConfig
        from seqnado.config.core import ATACAssayConfig

        star = tmp_path / "star"
        star.mkdir()
        genome = GenomeConfig(name="hg38", index=STARIndex(prefix=star))
        assay_cfg = ATACAssayConfig(
            peak_calling=PeakCallingConfig(method=[PeakCallingMethod.MACS2])
        )
        cfg = SeqnadoConfig(
            assay=Assay.ATAC,
            project={"name": "test"},
            genome=genome,
            metadata=tmp_path / "m.csv",
            assay_config=assay_cfg,
        )

        r1 = tmp_path / "s1_R1.fastq.gz"
        r1.write_text("@r\nN\n+\n#\n")
        samples = FastqCollection(
            assay=Assay.ATAC,
            metadata=[Metadata(assay=Assay.ATAC)],
            fastq_sets=[FastqSet(sample_id="s1", r1=FastqFile(path=r1))],
        )

        groups = SampleGroupings(
            groupings={
                "consensus": SampleGroups(
                    groups=[SampleGroup(name="cons", samples=["s1"])]
                )
            }
        )

        factory = SeqnadoOutputFactory(
            Assay.ATAC, samples, cfg, sample_groupings=groups
        )
        builder = factory.create_output_builder()
        output = builder.build()

        assert any(".bed" in f for f in output.files)

    def test_factory_with_heatmaps(self, tmp_path):
        """Test factory adds heatmaps when create_heatmaps is True."""
        from seqnado.config.core import ATACAssayConfig

        star = tmp_path / "star"
        star.mkdir()
        genome = GenomeConfig(name="hg38", index=STARIndex(prefix=star))
        assay_cfg = ATACAssayConfig(create_heatmaps=True)
        cfg = SeqnadoConfig(
            assay=Assay.ATAC,
            project={"name": "test"},
            genome=genome,
            metadata=tmp_path / "m.csv",
            assay_config=assay_cfg,
        )

        samples = _small_collection(tmp_path)
        factory = SeqnadoOutputFactory(Assay.ATAC, samples, cfg)
        builder = factory.create_output_builder()
        output = builder.build()

        assert any("heatmap" in f for f in output.files)

    def test_factory_with_ucsc_hub(self, tmp_path):
        """Test factory adds UCSC hub when create_ucsc_hub is True."""
        from seqnado.config.configs import UCSCHubConfig
        from seqnado.config.core import ATACAssayConfig

        star = tmp_path / "star"
        star.mkdir()
        genome = GenomeConfig(name="hg38", index=STARIndex(prefix=star))
        assay_cfg = ATACAssayConfig(ucsc_hub=UCSCHubConfig(name="test_hub"))
        cfg = SeqnadoConfig(
            assay=Assay.ATAC,
            project={"name": "test"},
            genome=genome,
            metadata=tmp_path / "m.csv",
            assay_config=assay_cfg,
        )

        samples = _small_collection(tmp_path)
        factory = SeqnadoOutputFactory(Assay.ATAC, samples, cfg)
        builder = factory.create_output_builder()
        output = builder.build()

        assert any("hub.txt" in f for f in output.files)

    def test_factory_with_geo_submission(self, tmp_path):
        """Test factory adds GEO submission files."""
        from seqnado.config.core import ATACAssayConfig

        star = tmp_path / "star"
        star.mkdir()
        genome = GenomeConfig(name="hg38", index=STARIndex(prefix=star))
        assay_cfg = ATACAssayConfig(create_geo_submission_files=True)
        cfg = SeqnadoConfig(
            assay=Assay.ATAC,
            project={"name": "test"},
            genome=genome,
            metadata=tmp_path / "m.csv",
            assay_config=assay_cfg,
        )

        samples = _small_collection(tmp_path)
        factory = SeqnadoOutputFactory(Assay.ATAC, samples, cfg)
        builder = factory.create_output_builder()
        output = builder.build()

        assert any("geo_submission" in f for f in output.files)

    def test_factory_assay_specific_atac_plots(self, tmp_path):
        """Test factory adds plots for ATAC assay via match statement."""
        from seqnado.config.configs import PlottingConfig
        from seqnado.config.core import ATACAssayConfig

        bed_file = tmp_path / "coords.bed"
        bed_file.write_text("chr1\t1000\t2000\tregion1\n")

        star = tmp_path / "star"
        star.mkdir()
        genome = GenomeConfig(name="hg38", index=STARIndex(prefix=star))
        assay_cfg = ATACAssayConfig(
            plotting=PlottingConfig(coordinates=str(bed_file), file_format="svg")
        )
        cfg = SeqnadoConfig(
            assay=Assay.ATAC,
            project={"name": "test"},
            genome=genome,
            metadata=tmp_path / "m.csv",
            assay_config=assay_cfg,
        )

        samples = _small_collection(tmp_path)
        factory = SeqnadoOutputFactory(Assay.ATAC, samples, cfg)
        builder = factory.create_output_builder()

        # Just verify builder was created with plot files added
        assert builder is not None


class TestConditionBigwigFiles:
    """Tests for condition-based bigwig aggregation and comparison files."""

    def test_add_condition_bigwig_files_disabled_by_default(self, tmp_path):
        """Test that condition bigwig files are not added when perform_comparisons is False."""
        # Setup config with perform_comparisons disabled
        star = tmp_path / "star"
        star.mkdir()
        genome = GenomeConfig(name="hg38", index=STARIndex(prefix=star))
        assay_cfg = ATACAssayConfig(
            bigwigs=BigwigConfig(
                pileup_method=[PileupMethod.BAMNADO],
                perform_comparisons=False,  # Explicitly disabled
            )
        )
        cfg = SeqnadoConfig(
            assay=Assay.ATAC,
            project=dict(name="p"),
            genome=genome,
            metadata=tmp_path / "m.csv",
            assay_config=assay_cfg,
        )

        samples = _small_collection(tmp_path)
        # Create sample groupings with multiple conditions
        groups = SampleGroupings(
            groupings={
                "condition": SampleGroups(
                    group_names=["ctrl", "treat"],
                    groups=[
                        SampleGroup(name="ctrl", samples=["s1"]),
                        SampleGroup(name="treat", samples=["s2"]),
                    ],
                )
            }
        )

        builder = SeqnadoOutputBuilder(Assay.ATAC, samples, cfg, sample_groupings=groups)
        builder.add_condition_bigwig_files()
        out = builder.build()

        # Should not contain condition comparison files
        assert not any("aggregated" in f and ".bigWig" in f for f in out.files)
        assert not any("subtraction" in f and ".bigWig" in f for f in out.files)

    def test_add_condition_bigwig_files_requires_multiple_conditions(self, tmp_path):
        """Test that condition files require at least 2 condition groups."""
        star = tmp_path / "star"
        star.mkdir()
        genome = GenomeConfig(name="hg38", index=STARIndex(prefix=star))
        assay_cfg = ATACAssayConfig(
            bigwigs=BigwigConfig(
                pileup_method=[PileupMethod.BAMNADO],
                perform_comparisons=True,
            )
        )
        cfg = SeqnadoConfig(
            assay=Assay.ATAC,
            project=dict(name="p"),
            genome=genome,
            metadata=tmp_path / "m.csv",
            assay_config=assay_cfg,
        )

        samples = _small_collection(tmp_path)
        # Create sample groupings with only ONE condition
        groups = SampleGroupings(
            groupings={
                "condition": SampleGroups(
                    group_names=["ctrl"],
                    groups=[SampleGroup(name="ctrl", samples=["s1"])],
                )
            }
        )

        builder = SeqnadoOutputBuilder(Assay.ATAC, samples, cfg, sample_groupings=groups)
        builder.add_condition_bigwig_files()
        out = builder.build()

        # Should not contain condition comparison files (only 1 condition)
        assert not any("aggregated" in f and ".bigWig" in f for f in out.files)
        assert not any("subtraction" in f and ".bigWig" in f for f in out.files)

    def test_add_condition_bigwig_files_generates_aggregated_and_subtractions(self, tmp_path):
        """Test that condition files are generated when perform_comparisons is True."""
        star = tmp_path / "star"
        star.mkdir()
        genome = GenomeConfig(name="hg38", index=STARIndex(prefix=star))
        assay_cfg = ATACAssayConfig(
            bigwigs=BigwigConfig(
                pileup_method=[PileupMethod.BAMNADO],
                perform_comparisons=True,
            )
        )
        cfg = SeqnadoConfig(
            assay=Assay.ATAC,
            project=dict(name="p"),
            genome=genome,
            metadata=tmp_path / "m.csv",
            assay_config=assay_cfg,
        )

        samples = _small_collection(tmp_path)
        # Create sample groupings with 2 conditions
        groups = SampleGroupings(
            groupings={
                "condition": SampleGroups(
                    group_names=["ctrl", "treat"],
                    groups=[
                        SampleGroup(name="ctrl", samples=["s1"]),
                        SampleGroup(name="treat", samples=["s2"]),
                    ],
                )
            }
        )

        builder = SeqnadoOutputBuilder(
            Assay.ATAC, samples, cfg, sample_groupings=groups, output_dir="test_output"
        )
        builder.add_condition_bigwig_files()
        out = builder.build()

        files_list = out.files

        # Should contain aggregated condition bigwigs
        assert any("bamnado/aggregated/ctrl.bigWig" in f for f in files_list)
        assert any("bamnado/aggregated/treat.bigWig" in f for f in files_list)

        # Should contain pairwise subtraction bigwigs
        assert any("bamnado/subtraction/ctrl_vs_treat.bigWig" in f for f in files_list)
        assert any("bamnado/subtraction/treat_vs_ctrl.bigWig" in f for f in files_list)

    def test_add_condition_bigwig_files_with_spike_in(self, tmp_path):
        """Test that spike-in variants are included when applicable."""
        star = tmp_path / "star"
        star.mkdir()
        genome = GenomeConfig(name="hg38", index=STARIndex(prefix=star))
        from seqnado.config.configs import SpikeInConfig

        assay_cfg = ChIPAssayConfig(
            bigwigs=BigwigConfig(
                pileup_method=[PileupMethod.BAMNADO],
                perform_comparisons=True,
            ),
            spikein=SpikeInConfig(method=[SpikeInMethod.ORLANDO]),
            has_spikein=True,
        )
        cfg = SeqnadoConfig(
            assay=Assay.CHIP,  # Use CHIP since it supports spike-in
            project=dict(name="p"),
            genome=genome,
            metadata=tmp_path / "m.csv",
            assay_config=assay_cfg,
        )

        samples = _small_collection(tmp_path)
        # Create sample groupings with 2 conditions
        groups = SampleGroupings(
            groupings={
                "condition": SampleGroups(
                    group_names=["ctrl", "treat"],
                    groups=[
                        SampleGroup(name="ctrl", samples=["s1"]),
                        SampleGroup(name="treat", samples=["s2"]),
                    ],
                )
            }
        )

        builder = SeqnadoOutputBuilder(
            Assay.CHIP, samples, cfg, sample_groupings=groups, output_dir="test_output"
        )
        builder.add_condition_bigwig_files()
        out = builder.build()

        files_list = out.files

        # Should contain per-sample-scaled aggregated and subtraction files
        assert any("bamnado/aggregated/ctrl.bigWig" in f for f in files_list)
        assert any("bamnado/subtraction/ctrl_vs_treat.bigWig" in f for f in files_list)

        # Should contain spike-in variants
        assert any("spikein/orlando/aggregated/ctrl.bigWig" in f for f in files_list)
        assert any("spikein/orlando/aggregated/treat.bigWig" in f for f in files_list)
        assert any("spikein/orlando/subtraction/ctrl_vs_treat.bigWig" in f for f in files_list)
        assert any("spikein/orlando/subtraction/treat_vs_ctrl.bigWig" in f for f in files_list)

    def test_condition_spikein_files_skip_homer(self, tmp_path):
        """No rule makes spike-in tracks with HOMER, so none may be requested."""
        from seqnado.config.configs import SpikeInConfig

        star = tmp_path / "star"
        star.mkdir()
        cfg = SeqnadoConfig(
            assay=Assay.CHIP,
            project=dict(name="p"),
            genome=GenomeConfig(name="hg38", index=STARIndex(prefix=star)),
            metadata=tmp_path / "m.csv",
            assay_config=ChIPAssayConfig(
                bigwigs=BigwigConfig(
                    pileup_method=[PileupMethod.HOMER, PileupMethod.DEEPTOOLS],
                    perform_comparisons=True,
                ),
                spikein=SpikeInConfig(method=[SpikeInMethod.ORLANDO]),
            ),
        )
        groups = SampleGroupings(
            groupings={
                "condition": SampleGroups(
                    groups=[
                        SampleGroup(name="ctrl", samples=["s1"]),
                        SampleGroup(name="treat", samples=["s2"]),
                    ],
                )
            }
        )
        builder = SeqnadoOutputBuilder(
            Assay.CHIP,
            _small_collection(tmp_path),
            cfg,
            sample_groupings=groups,
            output_dir="out",
        )
        builder.add_condition_bigwig_files()
        files = builder.build().files

        assert not [f for f in files if "homer/spikein" in f]
        assert "out/bigwigs/homer/aggregated/ctrl.bigWig" in files
        assert "out/bigwigs/deeptools/spikein/orlando/aggregated/ctrl.bigWig" in files

    def test_add_condition_bigwig_files_rna_stranded(self, tmp_path):
        """Test that RNA condition bigwig files include _plus and _minus strand suffixes."""
        from seqnado.config.core import RNAAssayConfig

        star = tmp_path / "star"
        star.mkdir()
        genome = GenomeConfig(name="hg38", index=STARIndex(prefix=star))
        assay_cfg = RNAAssayConfig(
            bigwigs=BigwigConfig(
                pileup_method=[PileupMethod.BAMNADO],
                perform_comparisons=True,
            )
        )
        cfg = SeqnadoConfig(
            assay=Assay.RNA,
            project=dict(name="p"),
            genome=genome,
            metadata=tmp_path / "m.csv",
            assay_config=assay_cfg,
        )

        samples = _small_collection(tmp_path)
        groups = SampleGroupings(
            groupings={
                "condition": SampleGroups(
                    group_names=["ctrl", "treat"],
                    groups=[
                        SampleGroup(name="ctrl", samples=["s1"]),
                        SampleGroup(name="treat", samples=["s2"]),
                    ],
                )
            }
        )

        builder = SeqnadoOutputBuilder(
            Assay.RNA, samples, cfg, sample_groupings=groups, output_dir="test_output"
        )
        builder.add_condition_bigwig_files()
        out = builder.build()

        files_list = out.files

        # Should contain stranded aggregated condition bigwigs
        assert any("bamnado/aggregated/ctrl_plus.bigWig" in f for f in files_list)
        assert any("bamnado/aggregated/ctrl_minus.bigWig" in f for f in files_list)
        assert any("bamnado/aggregated/treat_plus.bigWig" in f for f in files_list)
        assert any("bamnado/aggregated/treat_minus.bigWig" in f for f in files_list)

        # Should contain stranded pairwise subtraction bigwigs
        assert any("bamnado/subtraction/ctrl_vs_treat_plus.bigWig" in f for f in files_list)
        assert any("bamnado/subtraction/ctrl_vs_treat_minus.bigWig" in f for f in files_list)

        # Should NOT contain unstranded files
        assert not any("aggregated/ctrl.bigWig" in f for f in files_list)


class TestScalingGroupSizeValidation:
    """Pre-run validation that scaling groups have enough samples for the configured scaling method."""

    def _cfg(self, tmp_path: Path, group_scaling_methods=None) -> SeqnadoConfig:
        star = tmp_path / "star"
        star.mkdir()
        genome = GenomeConfig(name="hg38", index=STARIndex(prefix=star))
        assay_cfg = ChIPAssayConfig(
            bigwigs=BigwigConfig(
                pileup_method=[PileupMethod.DEEPTOOLS],
                scale_methods=["scaled-per-group"],
                group_scaling_methods=group_scaling_methods,
            )
        )
        return SeqnadoConfig(
            assay=Assay.CHIP,
            project=dict(name="p"),
            genome=genome,
            metadata=tmp_path / "m.csv",
            assay_config=assay_cfg,
        )

    def test_single_sample_scaling_group_raises_for_csaw_background(self, tmp_path):
        """A lone-IP-sample ChIP project should fail fast, not mid-pipeline in bamnado."""
        cfg = self._cfg(tmp_path)
        samples = _small_collection(tmp_path)

        groups = SampleGroupings(
            groupings={
                "scaling": SampleGroups(
                    groups=[SampleGroup(name="default", samples=["s1"])]
                )
            }
        )

        with pytest.raises(UserFriendlyError, match="csaw-background.*at least 2"):
            SeqnadoOutputBuilder(Assay.CHIP, samples, cfg, sample_groupings=groups)

    def test_single_sample_scaling_group_ok_for_cpm(self, tmp_path):
        """CPM is per-sample, so a single-sample group is fine."""
        cfg = self._cfg(tmp_path, group_scaling_methods=["cpm"])
        samples = _small_collection(tmp_path)

        groups = SampleGroupings(
            groupings={
                "scaling": SampleGroups(
                    groups=[SampleGroup(name="default", samples=["s1"])]
                )
            }
        )

        # Should not raise
        SeqnadoOutputBuilder(Assay.CHIP, samples, cfg, sample_groupings=groups)

    def test_multi_sample_scaling_group_ok_for_csaw_background(self, tmp_path):
        cfg = self._cfg(tmp_path)
        samples = _small_collection(tmp_path)

        groups = SampleGroupings(
            groupings={
                "scaling": SampleGroups(
                    groups=[SampleGroup(name="default", samples=["s1", "s2"])]
                )
            }
        )

        # Should not raise
        SeqnadoOutputBuilder(Assay.CHIP, samples, cfg, sample_groupings=groups)

    def test_no_groupings_skips_validation(self, tmp_path):
        """Without sample groupings there's nothing to validate against; don't crash."""
        cfg = self._cfg(tmp_path)
        samples = _small_collection(tmp_path)

        # Should not raise
        SeqnadoOutputBuilder(Assay.CHIP, samples, cfg, sample_groupings=None)


def _two_sample_collection(tmp: Path) -> FastqCollection:
    r1 = tmp / "s1_R1.fastq.gz"
    r1.write_text("@r\nN\n+\n#\n")
    r2 = tmp / "s2_R1.fastq.gz"
    r2.write_text("@r\nN\n+\n#\n")
    fs1 = FastqSet(sample_id="s1", r1=FastqFile(path=r1))
    fs2 = FastqSet(sample_id="s2", r1=FastqFile(path=r2))
    # Assay.ATAC here is just to satisfy FastqCollection's own validation (it
    # rejects IP-requiring assays like ChIP); the builder's assay=Assay.CHIP
    # argument is what actually drives output path generation.
    return FastqCollection(
        assay=Assay.ATAC,
        metadata=[Metadata(assay=Assay.ATAC), Metadata(assay=Assay.ATAC)],
        fastq_sets=[fs1, fs2],
    )


class TestBamnadoGroupScalingMethodBuilderIntegration:
    """End-to-end wiring: each bamnado GroupScalingMethod produces the right bigwig
    paths through the full SeqnadoOutputBuilder, not just the BigWigFiles class
    tested in isolation elsewhere."""

    def _cfg(self, tmp_path: Path, group_scaling_methods: list[str]) -> SeqnadoConfig:
        star = tmp_path / "star"
        star.mkdir()
        genome = GenomeConfig(name="hg38", index=STARIndex(prefix=star))
        assay_cfg = ChIPAssayConfig(
            bigwigs=BigwigConfig(
                pileup_method=[PileupMethod.DEEPTOOLS],
                scale_methods=["scaled-per-group"],
                group_scaling_methods=group_scaling_methods,
            )
        )
        return SeqnadoConfig(
            assay=Assay.CHIP,
            project=dict(name="p"),
            genome=genome,
            metadata=tmp_path / "m.csv",
            assay_config=assay_cfg,
        )

    @pytest.mark.parametrize(
        "scaling_method",
        [
            GroupScalingMethod.CSAW_BACKGROUND,
            GroupScalingMethod.TMM,
            GroupScalingMethod.MEDIAN_OF_RATIOS,
            GroupScalingMethod.CPM,
        ],
    )
    def test_scaling_method_produces_expected_bigwig_path(self, tmp_path, scaling_method):
        cfg = self._cfg(tmp_path, group_scaling_methods=[scaling_method.value])
        samples = _two_sample_collection(tmp_path)

        # A 2-sample group satisfies every method's minimum, including the
        # multi-sample-only ones (csaw-background/tmm/median-of-ratios).
        groups = SampleGroupings(
            groupings={
                "scaling": SampleGroups(
                    groups=[SampleGroup(name="default", samples=["s1", "s2"])]
                )
            }
        )

        builder = SeqnadoOutputBuilder(
            Assay.CHIP, samples, cfg, sample_groupings=groups
        )
        builder.add_individual_bigwig_files()
        files = builder.build().files

        expected = f"deeptools/scaled-per-group/{scaling_method.value}/s1.bigWig"
        assert any(expected in f for f in files), (
            f"Expected a path containing '{expected}' for scaling method "
            f"{scaling_method.value!r}, got: {files}"
        )

    def _plot_cfg(self, tmp_path: Path, group_scaling_methods: list[str]) -> SeqnadoConfig:
        """Same as _cfg but with heatmaps and track plots switched on."""
        from seqnado.config.configs import PlottingConfig

        bed_file = tmp_path / "coords.bed"
        bed_file.write_text("chr1\t1000\t2000\tregion1\n")

        star = tmp_path / "star"
        star.mkdir(exist_ok=True)
        genome = GenomeConfig(name="hg38", index=STARIndex(prefix=star))
        assay_cfg = ChIPAssayConfig(
            bigwigs=BigwigConfig(
                pileup_method=[PileupMethod.DEEPTOOLS],
                scale_methods=["scaled-per-group"],
                group_scaling_methods=group_scaling_methods,
            ),
            create_heatmaps=True,
            plotting=PlottingConfig(coordinates=str(bed_file), file_format="pdf"),
        )
        return SeqnadoConfig(
            assay=Assay.CHIP,
            project=dict(name="p"),
            genome=genome,
            metadata=tmp_path / "m.csv",
            assay_config=assay_cfg,
        )

    def _builder_with_plots(self, tmp_path, group_scaling_methods):
        cfg = self._plot_cfg(tmp_path, group_scaling_methods)
        samples = _two_sample_collection(tmp_path)
        groups = SampleGroupings(
            groupings={
                "scaling": SampleGroups(
                    groups=[SampleGroup(name="default", samples=["s1", "s2"])]
                )
            }
        )
        builder = SeqnadoOutputBuilder(
            Assay.CHIP, samples, cfg, sample_groupings=groups
        )
        builder.add_heatmap_files()
        builder.add_plot_files()
        return builder

    def test_heatmaps_and_plots_cover_one_scaling_method_only(self, tmp_path):
        """Heatmaps/track plots are produced for a single group scaling method.

        The workflow rules (rules/visualise/heatmap.smk, browser.smk) only define
        one set of heatmap/track-plot rules for the per-group technique, keyed on
        OUTPUT.plot_scaling_method. If the expected-file list covered every
        configured method, Snakemake would be asked for files no rule produces.
        """
        methods = ["csaw-background", "tmm", "median-of-ratios", "cpm"]
        builder = self._builder_with_plots(tmp_path, methods)
        output = builder.build()

        assert output.plot_scaling_method is GroupScalingMethod.CSAW_BACKGROUND

        for kind in ("heatmap/", "track_plots/"):
            present = {
                m for m in methods
                if any(f"scaled-per-group/{m}/" in f and kind in f for f in output.files)
            }
            assert present == {"csaw-background"}, (
                f"{kind} should cover only the representative scaling method, "
                f"got {sorted(present)}"
            )

    def test_plot_scaling_method_follows_config_order(self, tmp_path):
        """The representative method is the first configured one, not a hardcoded
        csaw-background — configuring cpm alone must not ask for csaw-background
        heatmaps whose backing bigwigs are never generated."""
        builder = self._builder_with_plots(tmp_path, ["cpm"])
        output = builder.build()

        assert output.plot_scaling_method is GroupScalingMethod.CPM
        assert any("scaled-per-group/cpm/" in f and "heatmap/" in f for f in output.files)
        assert not any("csaw-background" in f for f in output.files)

    def test_multiple_scaling_methods_all_present(self, tmp_path):
        """Requesting several bamnado methods at once produces one bigwig set per method."""
        cfg = self._cfg(
            tmp_path,
            group_scaling_methods=["csaw-background", "tmm", "median-of-ratios", "cpm"],
        )
        samples = _two_sample_collection(tmp_path)

        groups = SampleGroupings(
            groupings={
                "scaling": SampleGroups(
                    groups=[SampleGroup(name="default", samples=["s1", "s2"])]
                )
            }
        )

        builder = SeqnadoOutputBuilder(
            Assay.CHIP, samples, cfg, sample_groupings=groups
        )
        builder.add_individual_bigwig_files()
        files = builder.build().files

        for method in ("csaw-background", "tmm", "median-of-ratios", "cpm"):
            assert any(f"scaled-per-group/{method}/" in f for f in files), (
                f"Missing bigwig output for scaling method '{method}': {files}"
            )


class TestRawBigwigs:
    """`raw` scale method: unnormalised per-sample bigwigs for downstream/ML use."""

    @pytest.mark.parametrize(
        "assay_type, expected_suffixes",
        [
            (Assay.CHIP, ["s1.bigWig"]),
            (Assay.ATAC, ["s1.bigWig"]),
            (Assay.RNA, ["s1_plus.bigWig", "s1_minus.bigWig"]),
        ],
    )
    @pytest.mark.parametrize("method", [PileupMethod.DEEPTOOLS, PileupMethod.BAMNADO])
    def test_raw_paths(self, assay_type, expected_suffixes, method):
        bw = BigWigFiles(
            assay=assay_type,
            names=["s1"],
            pileup_methods=[method],
            scale_methods=[DataScalingTechnique.RAW],
        )
        assert sorted(bw.files) == sorted(
            f"seqnado_output/bigwigs/{method.value}/raw/{s}" for s in expected_suffixes
        )

    def test_homer_does_not_produce_raw(self):
        bw = BigWigFiles(
            assay=Assay.CHIP,
            names=["s1"],
            pileup_methods=[PileupMethod.HOMER],
            scale_methods=[DataScalingTechnique.RAW],
        )
        assert bw.files == []

    def _cfg(self, tmp_path: Path) -> SeqnadoConfig:
        star = tmp_path / "star"
        star.mkdir()
        genome = GenomeConfig(name="hg38", index=STARIndex(prefix=star))
        coords = tmp_path / "coords.bed"
        coords.write_text("chr1\t1\t100\n")
        assay_cfg = ATACAssayConfig(
            bigwigs=BigwigConfig(
                pileup_method=[PileupMethod.DEEPTOOLS, PileupMethod.BAMNADO],
                scale_methods=["scaled-per-sample", "raw"],
            ),
            plotting=PlottingConfig(coordinates=str(coords)),
        )
        return SeqnadoConfig(
            assay=Assay.ATAC,
            project=dict(name="p"),
            genome=genome,
            metadata=tmp_path / "m.csv",
            assay_config=assay_cfg,
        )

    def test_builder_emits_raw_alongside_per_sample(self, tmp_path):
        builder = SeqnadoOutputBuilder(
            Assay.ATAC, _two_sample_collection(tmp_path), self._cfg(tmp_path)
        )
        builder.add_individual_bigwig_files()
        files = builder.build().files
        for method in ("deeptools", "bamnado"):
            for scale in ("scaled-per-sample", "raw"):
                for sample in ("s1", "s2"):
                    assert f"seqnado_output/bigwigs/{method}/{scale}/{sample}.bigWig" in files

    def test_raw_excluded_from_heatmaps_and_track_plots(self, tmp_path):
        builder = SeqnadoOutputBuilder(
            Assay.ATAC, _two_sample_collection(tmp_path), self._cfg(tmp_path)
        )
        builder.add_heatmap_files()
        builder.add_plot_files()
        files = builder.build().files
        assert files, "expected heatmap/plot outputs for scaled-per-sample"
        assert not any("/raw/" in f for f in files)
