"""Behavioral tests for spatial-transcriptomics ICPP trajectories."""

from __future__ import annotations

import json
import os
import shlex
import subprocess
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import pytest
from click.testing import CliRunner
from scipy.spatial import Delaunay

from sptxinsight import cancel
from sptxinsight.cli.cli import cli
from sptxinsight.insightlib import icpp_generation
from sptxinsight.insightlib.icpp_generation import DensityField
from sptxinsight.insightlib.icpp_generation import IcppSettings
from sptxinsight.insightlib.icpp_generation import VirtualHplot
from sptxinsight.insightlib.icpp_generation import _triangulation_edges
from sptxinsight.insightlib.icpp_generation import prepare_hplot
from sptxinsight.insightlib.icpp_generation import trace_path
from sptxinsight.insightlib.insight_helpers import k_hop_neighbors
from sptxinsight.mcp import adapters
from sptxinsight.mcp import schema


def _graph(points: np.ndarray, settings: IcppSettings) -> VirtualHplot:
    triangulation = Delaunay(points)
    edges = _triangulation_edges(
        triangulation, points, settings.max_neighbor_distance_um
    )
    _, adjacency, _ = k_hop_neighbors(len(points), edges, settings.k)
    return VirtualHplot(
        points,
        np.arange(len(points)) % 3 == 0,
        triangulation,
        adjacency,
        settings,
    )


@pytest.mark.parametrize("hops", [1, 2, 3])
def test_virtual_neighborhood_matches_explicit_delaunay_insertion(monkeypatch, hops):
    rng = np.random.default_rng(7)
    points = rng.uniform(0, 100, size=(65, 2))
    settings = IcppSettings(max_neighbor_distance_um=32, k=hops)
    graph = _graph(points, settings)
    samples = [
        points[triangle].T @ np.array([0.2, 0.3, 0.5])
        for triangle in graph.triangulation.simplices[:30]
    ]
    for point in samples:
        actual, reason = graph.neighborhood(point)
        augmented = np.vstack((points, point))
        triangulation = Delaunay(augmented)
        edges = _triangulation_edges(
            triangulation, augmented, settings.max_neighbor_distance_um
        )
        neighbors, _, _ = k_hop_neighbors(len(augmented), edges, settings.k)
        expected = set(neighbors[-1]) - {len(points)}
        if expected:
            assert reason == ""
            assert set(actual) == expected
        else:
            assert actual is None

    point = samples[0]
    expected, reason = graph.neighborhood(point)
    assert reason == ""
    monkeypatch.setattr(graph, "_cavity", lambda *_args: None)
    fallback, reason = graph.neighborhood(point)
    assert reason == ""
    np.testing.assert_array_equal(fallback, expected)


def test_support_stagnation_and_duplicate_origins():
    support_points = np.array([[0, 0], [100, 0], [0, 10], [100, 10]], dtype=float)
    support_graph = _graph(support_points, IcppSettings(support_um=10))
    assert support_graph.supports(support_points[0], support_points[2])
    assert not support_graph.supports(support_points[0], support_points[1])

    points = np.array(
        [[0, 0], [10, 0], [0, 10], [10, 10], [20, 10], [20, 0]], dtype=float
    )
    settings = IcppSettings(n=8)
    graph = _graph(points, settings)
    flat = np.zeros((20, 20))
    field = DensityField(np.array([-20.0, -20.0]), 5.0, flat, flat)
    stalled = trace_path(points[0], graph, field)
    assert stalled.termination == "gradient_stagnation"
    assert stalled.entry_arc_um is None

    duplicate_graph = _graph(np.vstack((points, points[0])), settings)
    duplicate = trace_path(points[0], duplicate_graph, field)
    assert duplicate.termination == "invalid_neighborhood"
    assert duplicate.detail == "duplicate_cell_centers"
    assert duplicate.entry_arc_um is None


def test_invalid_neighborhood_is_recorded_without_composition(tmp_path: Path):
    points = np.array(
        [[0, 0], [10, 0], [0, 10], [10, 10], [20, 10], [20, 0], [0, 0]],
        dtype=float,
    )
    graph = _graph(points, IcppSettings())
    target = np.zeros(len(points), dtype=bool)
    target[0] = True
    counts = icpp_generation._write_sample(
        tmp_path,
        "sample",
        graph,
        np.zeros(len(points), dtype=bool),
        target,
        ["tumor", "immune"],
        np.arange(len(points)) % 2,
    )
    path = pd.read_csv(tmp_path / "paths.csv").iloc[0]
    profile = pd.read_csv(tmp_path / "profiles.csv").iloc[0]
    assert counts["entered"] == 0
    assert path["termination"] == "invalid_neighborhood"
    assert path["termination_detail"] == "duplicate_cell_centers"
    assert not profile["neighborhood_valid"]
    assert not profile["neighborhood_reliable"]
    assert profile["neighborhood_failure"] == "duplicate_cell_centers"
    assert pd.isna(profile["prop_tumor"]) and pd.isna(profile["prop_immune"])


@pytest.fixture()
def hplot_results(tmp_path: Path) -> tuple[Path, set[int], int, np.ndarray]:
    samples = tmp_path / "samples"
    samples.mkdir()
    result = tmp_path / "results"
    x, y = np.meshgrid(np.arange(0, 301, 5), np.arange(0, 201, 5))
    grid = np.column_stack((x.ravel(), y.ravel()))
    centers = grid + np.random.default_rng(14).uniform(-0.3, 0.3, size=grid.shape)
    labels = np.where(grid[:, 0] >= 120, "tumor", "other").astype(object)
    outside = {
        int(np.flatnonzero((grid[:, 0] == px) & (grid[:, 1] == 100))[0])
        for px in (0, 60)
    }
    inside = int(np.flatnonzero((grid[:, 0] == 180) & (grid[:, 1] == 100))[0])
    labels[list(outside) + [inside]] = "immune"
    sample = ad.AnnData(
        X=(grid[:, 0] >= 120).astype(np.float32)[:, None],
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
            "immune",
            "--num-workers",
            "1",
        ],
    )
    assert run.exit_code == 0, (run.output, run.exception)
    assert (result / "hplot-outputs-csv" / "cells" / "synthetic.csv").exists()
    return result, outside, inside, centers


def _invoke_icpp(result: Path, *options: str):
    return CliRunner().invoke(
        cli,
        ["icpp", "-o", str(result), *options],
        env={"SPTXINSIGHT_EXPERIMENTAL": "1"},
    )


def test_anndata_to_icpp_preserves_microns_and_full_profile(hplot_results):
    result, outside, inside, centers = hplot_results
    run = _invoke_icpp(result)
    assert run.exit_code == 0, (run.output, run.exception)
    output = result / "icpp-outputs-csv"
    paths = pd.read_csv(output / "paths" / "synthetic.csv")
    nodes = pd.read_csv(output / "nodes" / "synthetic.csv")
    profiles = pd.read_csv(output / "profiles" / "synthetic.csv")

    assert set(paths["cell_index"]) == outside
    assert inside not in set(paths["cell_index"])
    assert paths["slide_id"].eq("synthetic").all()
    assert paths["fate"].eq("entered_base_region").all()
    assert paths["termination"].eq("post_entry_target").all()
    np.testing.assert_allclose(paths["post_entry_arc_um"], 50, atol=1e-6)
    for index, path_nodes in nodes.groupby("cell_index"):
        assert np.all(np.diff(path_nodes["arc_um"]) > 0)
        np.testing.assert_allclose(
            path_nodes.iloc[0][["x_um", "y_um"]].to_numpy(dtype=float),
            centers[index],
            atol=1e-12,
        )
    longest = paths.sort_values("boundary_crossing_arc_um").iloc[-1]
    selected = profiles.loc[profiles["cell_index"] == longest["cell_index"]]
    signed = selected["signed_boundary_arc_um"].to_numpy()
    for distance in np.arange(-50, 101, 10):
        matching = np.flatnonzero(np.isclose(signed, distance, atol=1e-6))
        assert len(matching) == 1
        assert selected.iloc[matching[0]]["neighborhood_valid"]
    np.testing.assert_allclose(selected.filter(like="prop_").to_numpy().sum(axis=1), 1)
    reliable = profiles["neighborhood_valid"] & (
        profiles["neighborhood_size"] >= IcppSettings().n
    )
    assert profiles["neighborhood_reliable"].eq(reliable).all()


def test_gene_defined_hplot_marks_drive_icpp(hplot_results):
    result, outside, inside, _ = hplot_results
    run = CliRunner().invoke(
        cli,
        [
            "run",
            "-s",
            str(result.parent / "samples"),
            "-o",
            str(result),
            "--base-type",
            "EPCAM",
            "--base-type-by",
            "gene",
            "--target-type",
            "immune",
            "--num-workers",
            "1",
            "--overwrite",
        ],
    )
    assert run.exit_code == 0, (run.output, run.exception)
    traced = _invoke_icpp(result)
    assert traced.exit_code == 0, (traced.output, traced.exception)
    output = result / "icpp-outputs-csv"
    paths = pd.read_csv(output / "paths" / "synthetic.csv")
    profiles = pd.read_csv(output / "profiles" / "synthetic.csv")
    assert set(paths["cell_index"]) == outside
    assert inside not in set(paths["cell_index"])
    assert {"prop_tumor", "prop_immune", "prop_other"} <= set(profiles.columns)
    assert "prop_epcam" not in profiles


def test_reuse_rejects_changed_inputs_settings_and_corrupted_outputs(
    hplot_results, monkeypatch
):
    result, _, _, _ = hplot_results
    assert _invoke_icpp(result).exit_code == 0
    output = result / "icpp-outputs-csv"
    with monkeypatch.context() as patch:

        def unexpected_prepare(*_args):
            raise AssertionError("A matching output should be reused")

        patch.setattr(icpp_generation, "prepare_hplot", unexpected_prepare)
        repeated = _invoke_icpp(result)
        assert repeated.exit_code == 0, (repeated.output, repeated.exception)

    metadata_file = output / "metadata" / "synthetic.json"
    original_metadata = metadata_file.read_text()
    for key, value in (("paths", "invalid"), ("entered", True)):
        broken_metadata = json.loads(original_metadata)
        broken_metadata["counts"][key] = value
        metadata_file.write_text(json.dumps(broken_metadata))
        invalid_metadata = _invoke_icpp(result)
        assert invalid_metadata.exit_code != 0
        assert "--overwrite" in invalid_metadata.output
    metadata_file.write_text("{bad json")
    malformed = _invoke_icpp(result)
    assert malformed.exit_code != 0
    assert "--overwrite" in malformed.output
    metadata_file.write_text(original_metadata)

    hplot_file = result / "hplot-outputs-csv" / "cells" / "synthetic.csv"
    original_hplot = hplot_file.read_text()
    hplot_file.write_text(original_hplot + "\n")
    changed_input = _invoke_icpp(result)
    assert changed_input.exit_code != 0
    assert "--overwrite" in changed_input.output
    hplot_file.write_text(original_hplot)
    changed_setting = _invoke_icpp(result, "--step-um", "7")
    assert changed_setting.exit_code != 0
    assert "--overwrite" in changed_setting.output
    mismatch = _invoke_icpp(result, "--r", "0.9", "--overwrite")
    assert mismatch.exit_code != 0
    assert "must match" in mismatch.output or "does not match" in mismatch.output
    with (output / "nodes" / "synthetic.csv").open("a") as stream:
        stream.write("corrupt\n")
    corrupt = _invoke_icpp(result)
    assert corrupt.exit_code != 0
    assert "--overwrite" in corrupt.output
    assert _invoke_icpp(result, "--overwrite").exit_code == 0


@pytest.mark.parametrize(
    "column",
    ["signed_distance_to_border_hops", "signed_distance_to_border", "hplot_layer"],
)
def test_each_available_hplot_layer_must_match(hplot_results, column):
    result, _, _, _ = hplot_results
    cells = pd.read_csv(
        result / "hplot-outputs-csv" / "cells" / "synthetic.csv",
        float_precision="round_trip",
    )
    cells.loc[0, column] += 1
    with pytest.raises(ValueError, match="does not match"):
        prepare_hplot(cells, IcppSettings())


def test_sampling_is_reproducible_and_precedes_tracing(hplot_results):
    result, outside, _, _ = hplot_results
    options = ("--max-origins", "1", "--seed", "7")
    run = _invoke_icpp(result, *options)
    assert run.exit_code == 0, (run.output, run.exception)
    output = result / "icpp-outputs-csv"
    paths_file = output / "paths" / "synthetic.csv"
    first = pd.read_csv(paths_file)
    counts = json.loads((output / "metadata" / "synthetic.json").read_text())["counts"]
    assert counts["eligible_origins"] == len(outside)
    assert len(first) == 1
    assert int(first.iloc[0]["cell_index"]) in outside
    repeated = _invoke_icpp(result, *options, "--overwrite")
    assert repeated.exit_code == 0, (repeated.output, repeated.exception)
    pd.testing.assert_frame_equal(pd.read_csv(paths_file), first)


def test_cancellation_before_publication_does_not_report_success(
    hplot_results, monkeypatch
):
    result, _, _, _ = hplot_results
    write_sample = icpp_generation._write_sample

    def cancel_after_tracing(*args, **kwargs):
        counts = write_sample(*args, **kwargs)
        cancel.request_cancel()
        return counts

    monkeypatch.setattr(icpp_generation, "_write_sample", cancel_after_tracing)
    try:
        run = _invoke_icpp(result)
    finally:
        cancel.clear_cancel()
    assert run.exit_code != 0
    assert not (result / "icpp-outputs-csv" / "metadata" / "synthetic.json").exists()


def test_icpp_rebuilds_graph_instead_of_trusting_cached_coordinates(hplot_results):
    result, outside, _, _ = hplot_results
    with h5py.File(result / "graphs" / "synthetic.h5", "a") as graph:
        graph["edges_length"][:] = np.inf
    run = _invoke_icpp(result)
    assert run.exit_code == 0, (run.output, run.exception)
    paths = pd.read_csv(result / "icpp-outputs-csv" / "paths" / "synthetic.csv")
    assert set(paths["cell_index"]) == outside


def test_icpp_requires_experimental_opt_in(tmp_path: Path, monkeypatch):
    monkeypatch.delenv("SPTXINSIGHT_EXPERIMENTAL", raising=False)
    run = CliRunner().invoke(cli, ["icpp", "-o", str(tmp_path)])
    assert run.exit_code != 0
    assert "experimental" in run.output.lower()


def test_icpp_is_experimental_background_mcp_tool():
    assert "icpp" not in schema.discover_commands(experimental=False)
    command = schema.discover_commands(experimental=True)["icpp"]
    assert schema.is_long_running("icpp")
    argv = adapters.args_to_argv(command, {"results_dir": "/results", "step_um": 3.0})
    assert argv == ["icpp", "--results-dir", "/results", "--step-um", "3.0"]


def test_wrapper_recognizes_icpp_with_a_stale_command_cache(tmp_path: Path):
    cache = tmp_path / ".cache" / "sptxinsight" / "commands.txt"
    cache.parent.mkdir(parents=True)
    cache.write_text("run\nhplot\n", encoding="utf-8")
    env = os.environ.copy()
    env["HOME"] = str(tmp_path)
    wrapper = Path(__file__).resolve().parents[1] / "sptxinsight.sh"
    result = subprocess.run(
        ["bash", str(wrapper), "--dry-run", "icpp", "--help"],
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr
    assert "icpp" in result.stdout


@pytest.mark.parametrize("experimental", [None, "1", "0"])
def test_docker_wrapper_forwards_experimental_opt_in(tmp_path: Path, experimental):
    cache = tmp_path / ".cache" / "sptxinsight" / "commands.txt"
    cache.parent.mkdir(parents=True)
    cache.write_text("run\nhplot\n", encoding="utf-8")
    docker = tmp_path / "docker"
    docker.write_text('#!/bin/sh\nprintf "%s\\n" "$@"\n', encoding="utf-8")
    docker.chmod(0o755)
    env = os.environ.copy()
    env["HOME"] = str(tmp_path)
    env["PATH"] = f"{tmp_path}{os.pathsep}{env['PATH']}"
    if experimental is None:
        env.pop("SPTXINSIGHT_EXPERIMENTAL", None)
    else:
        env["SPTXINSIGHT_EXPERIMENTAL"] = experimental
    wrapper = Path(__file__).resolve().parents[1] / "sptxinsight.sh"
    for dry_run in (False, True):
        args = [
            "bash",
            str(wrapper),
            "--runner",
            "docker",
            "-d",
            str(tmp_path),
            "--no-pull",
        ]
        if dry_run:
            args.append("--dry-run")
        result = subprocess.run(
            [*args, "icpp", "--help"],
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )
        assert result.returncode == 0, result.stderr
        argv = shlex.split(result.stdout) if dry_run else result.stdout.splitlines()
        if experimental is None:
            assert "SPTXINSIGHT_EXPERIMENTAL" not in argv
        else:
            index = argv.index("SPTXINSIGHT_EXPERIMENTAL")
            assert argv[index - 1] == "-e"
