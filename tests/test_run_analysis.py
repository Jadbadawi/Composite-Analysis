"""End-to-end test for the reproducible entry point.

Checks that run_analysis.py loads the sample data and completes, so the documented
reproduction command cannot silently rot.
"""

from __future__ import annotations

import pytest

import run_analysis


def test_sample_data_loads_with_expected_groups():
    data = run_analysis.load_sample()
    assert set(data) == set(run_analysis.GROUP_ORDER)
    for name, entry in data.items():
        assert len(entry["failure_stress_MPa"]) == 5, name
        assert len(entry["failure_strain_pct"]) == 5, name


def test_sample_data_comment_header_is_skipped():
    """The provenance header must not be parsed as data."""
    data = run_analysis.load_sample()
    for entry in data.values():
        for value in entry["failure_stress_MPa"]:
            assert 400.0 < value < 700.0


def test_missing_sample_file_raises():
    from pathlib import Path

    with pytest.raises(FileNotFoundError):
        run_analysis.load_sample(Path("does-not-exist.csv"))


def test_main_runs_without_figures(capsys):
    assert run_analysis.main(["--no-figures"]) == 0
    out = capsys.readouterr().out
    assert "SYNTHETIC" in out
    assert "LAMINATE MECHANICS" in out
    assert "STATISTICAL COMPARISON" in out


def test_main_accepts_stress_quantity(capsys):
    assert run_analysis.main(["--no-figures", "--quantity", "failure_stress_MPa"]) == 0
    assert "failure_stress_MPa" in capsys.readouterr().out


def test_figures_are_written(tmp_path, monkeypatch, capsys):
    pytest.importorskip("matplotlib")
    monkeypatch.setattr(run_analysis, "OUTPUT_DIR", tmp_path / "reproduced")
    assert run_analysis.main([]) == 0
    written = sorted(p.name for p in (tmp_path / "reproduced").glob("*.png"))
    assert written == ["group_means.png", "holm_pvalue_heatmap.png", "laminate_stiffness.png"]
