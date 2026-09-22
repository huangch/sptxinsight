"""Tests for the niche region merger's cell-centre contract.

``vorononi_niche_region_helper`` was copied from wsinsight, whose model-output
CSV describes a cell by its pixel bounding box (``minx``/``miny``/``width``/
``height``). sptxinsight writes micron centres instead (``center_x_um`` /
``center_y_um``, see :mod:`sptxinsight.adapt`), and nothing in this repository
ever adds bounding-box columns — so reading them raised ``KeyError`` and
``sptxinsight niche --regions`` could not complete.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

shapely = pytest.importorskip("shapely")
pytest.importorskip("geopandas")

from sptxinsight.insightlib.vorononi_niche_region_helper import (  # noqa: E402
    _cell_centers,
)
from sptxinsight.insightlib.vorononi_niche_region_helper import (  # noqa: E402
    merge_same_label_by_shared_edges_iterative,
)


def _sptx_cells(n_side: int = 4, spacing_um: float = 10.0) -> pd.DataFrame:
    """A grid of cells shaped like ``model-outputs-csv/<sample>.csv``."""
    xs, ys = np.meshgrid(np.arange(n_side) * spacing_um, np.arange(n_side) * spacing_um)
    df = pd.DataFrame(
        {
            "center_x_um": xs.ravel().astype(float),
            "center_y_um": ys.ravel().astype(float),
        }
    )
    # Left half is niche 0, right half niche 1, as a one-hot pair.
    right = df["center_x_um"] > (n_side - 1) * spacing_um / 2.0
    df["niche_0"] = (~right).astype(float)
    df["niche_1"] = right.astype(float)
    return df


def _delaunay_edges(df: pd.DataFrame, max_len_um: float) -> pd.DataFrame:
    from scipy.spatial import Delaunay

    pts = df[["center_x_um", "center_y_um"]].to_numpy(float)
    tri = Delaunay(pts)
    edges = set()
    for simplex in tri.simplices:
        for a, b in ((0, 1), (1, 2), (0, 2)):
            i, j = sorted((int(simplex[a]), int(simplex[b])))
            if np.linalg.norm(pts[i] - pts[j]) <= max_len_um:
                edges.add((i, j))
    return pd.DataFrame(sorted(edges), columns=["source", "target"])


def test_cell_centers_prefers_the_micron_columns_sptxinsight_writes():
    df = pd.DataFrame({"center_x_um": [1.0, 3.0], "center_y_um": [2.0, 4.0]})
    assert _cell_centers(df).tolist() == [[1.0, 2.0], [3.0, 4.0]]


def test_cell_centers_still_accepts_the_wsinsight_bounding_box():
    # The fallback keeps this module usable from the pixel-path pipeline it
    # was copied from, where a cell is described by its bounding box.
    df = pd.DataFrame({"minx": [0.0], "miny": [10.0], "width": [4.0], "height": [6.0]})
    assert _cell_centers(df).tolist() == [[2.0, 13.0]]


def test_cell_centers_names_both_accepted_spellings_when_neither_is_present():
    df = pd.DataFrame({"prob_tumor": [1.0]})
    with pytest.raises(KeyError, match="center_x_um"):
        _cell_centers(df)


def test_region_merge_runs_on_sptxinsight_cells_and_emits_polygons():
    df = _sptx_cells()
    edges = _delaunay_edges(df, max_len_um=15.0)

    out = merge_same_label_by_shared_edges_iterative(
        df, edges, niche_clustering_k=2, mpp=1.0, max_radius_um=15.0
    )

    # One row per merged region, carrying geometry the QuPath importer reads.
    assert not out.empty
    assert {"niche_0", "niche_1", "polygon_wkt", "area"}.issubset(out.columns)
    assert (out[["niche_0", "niche_1"]].to_numpy().sum(axis=1) == 1.0).all()
    for wkt in out["polygon_wkt"]:
        geom = shapely.from_wkt(wkt)
        assert geom.geom_type in {"Polygon", "MultiPolygon"}
        assert geom.area > 0
    assert (out["area"] > 0).all()


def test_region_merge_keeps_both_labels_apart():
    df = _sptx_cells()
    edges = _delaunay_edges(df, max_len_um=15.0)

    out = merge_same_label_by_shared_edges_iterative(
        df, edges, niche_clustering_k=2, mpp=1.0, max_radius_um=15.0
    )

    # Cells only merge with same-label neighbours, so both niches survive.
    assert out["niche_0"].sum() >= 1.0
    assert out["niche_1"].sum() >= 1.0
