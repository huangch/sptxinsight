"""Behavioral tests for spatial-transcriptomics IED-Profiling border labels."""

from __future__ import annotations

import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from click.testing import CliRunner

from sptxinsight.cli.cli import cli
from sptxinsight.insightlib.iedp_generation import IedpSettings
from sptxinsight.mcp import schema


def test_outside_path_is_unlimited_by_default():
    assert IedpSettings().outside_um is None
    assert IedpSettings(outside_um=100).outside_um == 100
    outside_option = next(
        option for option in cli.commands["iedp"].params if option.name == "outside_um"
    )
    assert outside_option.default is None


@pytest.fixture()
def hplot_results(tmp_path: Path) -> Path:
    """Tumour on the right; CD8 cells stay in the stroma (lower half) or enter it (upper half)."""
    samples = tmp_path / "samples"
    samples.mkdir()
    result = tmp_path / "results"
    x, y = np.meshgrid(np.arange(0, 301, 5), np.arange(0, 301, 5))
    grid = np.column_stack((x.ravel(), y.ravel()))
    centers = grid + np.random.default_rng(14).uniform(-0.3, 0.3, size=grid.shape)
    labels = np.where(grid[:, 0] >= 150, "tumor", "other").astype(object)
    lower, upper = grid[:, 1] < 140, grid[:, 1] > 160
    stroma_band = (grid[:, 0] >= 100) & (grid[:, 0] < 150)
    tumour_band = (grid[:, 0] >= 150) & (grid[:, 0] < 200) & (grid[:, 0] % 10 == 0)
    labels[lower & stroma_band & (grid[:, 0] % 10 == 0)] = "cd8_t"
    labels[upper & tumour_band] = "cd8_t"
    labels[upper & stroma_band & (grid[:, 0] % 20 == 0)] = "cd8_t"
    labels[(grid[:, 0] < 100) & (grid[:, 1] % 20 == 0)] = "cd4_t"
    sample = ad.AnnData(
        X=(grid[:, 0] >= 150).astype(np.float32)[:, None],
        obs=pd.DataFrame(
            {"cell_type": pd.Categorical(labels)},
            index=[f"cell_{i}" for i in range(len(grid))],
        ),
        var=pd.DataFrame(index=["EPCAM"]),
    )
    sample.obsm["spatial"] = centers
    sample.write_h5ad(samples / "synthetic.h5ad")
    run = CliRunner().invoke(
        cli,
        [
            "run",
            "-s",
            str(samples),
            "-o",
            str(result),
            "--base-type",
            "tumor",
            "--target-type",
            "cd8_t",
            "--num-workers",
            "1",
        ],
    )
    assert run.exit_code == 0, (run.output, run.exception)
    return result


def _invoke(result: Path, *options: str):
    return CliRunner().invoke(
        cli,
        ["iedp", "-o", str(result), *options],
        env={"SPTXINSIGHT_EXPERIMENTAL": "1"},
    )


def test_iedp_end_to_end_in_microns(hplot_results, tmp_path):
    result = hplot_results
    run = _invoke(result, "--n-boot", "20")
    assert run.exit_code == 0, (run.output, run.exception)
    output = result / "iedp-outputs-csv"
    anchors = pd.read_csv(output / "anchors" / "synthetic.csv")
    cells = pd.read_csv(result / "hplot-outputs-csv" / "cells" / "synthetic.csv")
    assert len(anchors) > 10
    assert (
        cells["signed_distance_to_border_hops"].iloc[anchors["cell_index"]] == 0
    ).all()
    np.testing.assert_allclose(
        anchors["x_um"], cells["center_x_um"].iloc[anchors["cell_index"]]
    )
    labelled = pd.read_csv(output / "anchor_labels.csv")
    assert set(labelled["label"]) <= set("IEDMU")
    upper, lower = labelled["y_um"] > 170, labelled["y_um"] < 130
    assert labelled.loc[lower, "E_score"].mean() > labelled.loc[upper, "E_score"].mean()
    assert labelled.loc[upper, "I_score"].mean() > labelled.loc[lower, "I_score"].mean()
    assert json.loads((output / "thresholds.json").read_text())["source"] == "null"

    # Pooling T-cell classes changes the target counts, so the cached profile is rejected.
    pooled = _invoke(result, "--target-types", "cd8_t", "--target-types", "cd4_t")
    assert pooled.exit_code != 0 and "--overwrite" in pooled.output
    pooled = _invoke(
        result, "--target-types", "cd8_t", "--target-types", "cd4_t", "--overwrite"
    )
    assert pooled.exit_code == 0, (pooled.output, pooled.exception)
    widened = pd.read_csv(output / "anchors" / "synthetic.csv")
    assert (widened["k_out"] >= anchors["k_out"]).all()
    assert (widened["k_out"] > anchors["k_out"]).any()

    unknown = _invoke(result, "--target-types", "cd8", "--overwrite")
    assert unknown.exit_code != 0 and "cd8" in unknown.output


def test_iedp_is_experimental_background_mcp_tool(tmp_path, monkeypatch):
    monkeypatch.delenv("SPTXINSIGHT_EXPERIMENTAL", raising=False)
    run = CliRunner().invoke(cli, ["iedp", "-o", str(tmp_path)])
    assert run.exit_code != 0 and "experimental" in run.output.lower()
    assert "iedp" not in schema.discover_commands(experimental=False)
    assert "iedp" in schema.discover_commands(experimental=True)
    assert schema.is_long_running("iedp")
