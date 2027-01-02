"""Fusion-only pipeline selection, checkpointing and failure handling."""

from pathlib import Path
from unittest.mock import patch

import pytest

import isoquant
from isoquant_lib.utils.error_codes import IsoQuantExitCode


def fusion_args(tmp_path, *analyses, mode="bulk"):
    data = Path(__file__).parent
    args, _ = isoquant.parse_args([
        "--mode", mode, "--data_type", "nanopore", "--analysis", *analyses,
        "--bam", str(data / "simple_data/chr9.4M.ont.sim.polya.bam"),
        "--reference", str(data / "simple_data/chr9.4M.fa.gz"),
        "--genedb", str(data / "toy_data/synth.db"), "--output", str(tmp_path),
    ])
    args.needs_reference = False
    return args


def test_fusion_requires_annotation(tmp_path):
    args = fusion_args(tmp_path, "fusion")
    args.genedb = None
    with pytest.raises(SystemExit) as exc:
        isoquant.check_input_params(args)
    assert exc.value.code == IsoQuantExitCode.INCOMPATIBLE_OPTIONS


def test_fusion_only_skips_barcode_and_isoform_stages_and_resumes(tmp_path):
    args = fusion_args(tmp_path, "fusion", mode="tenX_v3")
    assert isoquant.check_input_params(args)
    with patch("isoquant.call_barcodes") as barcodes, patch("isoquant.DatasetProcessor") as processor, \
            patch("isoquant_lib.fusion.fusion_detector.FusionDetector") as detector:
        isoquant.run_pipeline(args)
        args.resume = True
        isoquant.run_pipeline(args)
        barcodes.assert_not_called()
        processor.assert_not_called()
        detector.assert_called_once()
        detector.return_value.report.assert_called_once()


def test_fusion_failure_remains_retryable(tmp_path):
    args = fusion_args(tmp_path, "fusion")
    assert isoquant.check_input_params(args)
    with patch("isoquant_lib.fusion.fusion_detector.FusionDetector") as detector:
        detector.return_value.detect_fusions.side_effect = [RuntimeError("bad BAM"), None]
        with pytest.raises(SystemExit) as exc:
            isoquant.run_pipeline(args)
        assert exc.value.code == IsoQuantExitCode.STANDARD_ERROR
        args.resume = True
        isoquant.run_pipeline(args)
        detector.return_value.report.assert_called_once()


def test_combined_analysis_runs_quantification_before_fusion(tmp_path):
    args = fusion_args(tmp_path, "quant", "fusion")
    assert isoquant.check_input_params(args)
    stages = []
    with patch("isoquant.DatasetProcessor") as processor, patch("isoquant.run_fusion_detection") as fusion:
        processor.return_value.process_all_samples.side_effect = lambda *_: stages.append("quant")
        fusion.side_effect = lambda *_: stages.append("fusion")
        isoquant.run_pipeline(args)
    assert stages == ["quant", "fusion"]
