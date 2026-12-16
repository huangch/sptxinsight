"""Experimental ICPP trajectories from existing H-Plot cell outputs."""

from __future__ import annotations

import click

from ..insightlib.icpp_generation import IcppSettings
from ..insightlib.icpp_generation import icpp_sample
from ..uri_path import URIPath
from ..uri_path import URIPathType
from ._common import _STORAGE_KWARGS
from ._paths import ensure_input_directory
from .hplot import _slide_paths_from_results


@click.command()
@click.option(
    "-o",
    "--results-dir",
    type=URIPathType(exists=True, **_STORAGE_KWARGS),
    required=True,
    help="Results directory containing model and H-Plot cell outputs.",
)
@click.option(
    "--max-neighbor-distance",
    default=26.0,
    type=click.FloatRange(min=0, min_open=True),
    show_default=True,
    help="Maximum Delaunay edge length in µm; must match H-Plot.",
)
@click.option(
    "--k",
    default=2,
    type=click.IntRange(min=1),
    show_default=True,
    help="Neighborhood hops; must match H-Plot.",
)
@click.option(
    "--n",
    default=12,
    type=click.IntRange(min=1),
    show_default=True,
    help="Minimum number of neighborhood cells; must match H-Plot.",
)
@click.option(
    "--r",
    default=0.59,
    type=click.FloatRange(min=0, max=1),
    show_default=True,
    help="Minimum base-cell fraction; must match H-Plot.",
)
@click.option(
    "--bandwidth-um",
    default=30.0,
    type=click.FloatRange(min=0, min_open=True),
    show_default=True,
    help="Gaussian KDE bandwidth in µm.",
)
@click.option(
    "--grid-spacing-um",
    default=5.0,
    type=click.FloatRange(min=0, min_open=True),
    show_default=True,
    help="KDE grid spacing in µm.",
)
@click.option(
    "--step-um",
    default=5.0,
    type=click.FloatRange(min=0, min_open=True),
    show_default=True,
    help="RK4 integration step in µm.",
)
@click.option(
    "--support-um",
    default=40.0,
    type=click.FloatRange(min=0, min_open=True),
    show_default=True,
    help="Maximum distance to a detected cell along a path segment, in µm.",
)
@click.option(
    "--max-length-um",
    default=500.0,
    type=click.FloatRange(min=0, min_open=True),
    show_default=True,
    help="Maximum total path length in µm, including the post-entry segment.",
)
@click.option(
    "--post-entry-um",
    default=50.0,
    type=click.FloatRange(min=0),
    show_default=True,
    help="Path length to trace after first entering the base region, in µm.",
)
@click.option(
    "--profile-spacing-um",
    default=10.0,
    type=click.FloatRange(min=0, min_open=True),
    show_default=True,
    help="Spacing in µm of the neighborhood profiles along each path.",
)
@click.option(
    "--max-origins",
    default=None,
    type=click.IntRange(min=1),
    help="Optionally sample this many outside target cells per sample before tracing.",
)
@click.option(
    "--seed",
    default=42,
    type=click.IntRange(min=0),
    show_default=True,
    help="Random seed for optional per-sample origin sampling.",
)
@click.option(
    "--overwrite",
    is_flag=True,
    default=False,
    show_default=True,
    help="Recompute existing ICPP outputs.",
)
def icpp(
    *,
    results_dir: URIPath,
    max_neighbor_distance: float,
    k: int,
    n: int,
    r: float,
    bandwidth_um: float,
    grid_spacing_um: float,
    step_um: float,
    support_um: float,
    max_length_um: float,
    post_entry_um: float,
    profile_spacing_um: float,
    max_origins: int | None,
    seed: int,
    overwrite: bool,
) -> None:
    """Infer KDE-guided paths from target cells outside an H-Plot base region.

    Run H-Plot first and supply the same graph/region settings. Paths are
    inferred from a static sample, not observed cell migrations.

    \b
    Outputs under icpp-outputs-csv/:
      paths/<sample>.csv      per-path fate, termination and entry distance
      nodes/<sample>.csv      path coordinates in microns
      profiles/<sample>.csv   virtual-neighborhood compositions along paths
      metadata/<sample>.json  input/settings and output checksums
    """
    ensure_input_directory(results_dir, "--results-dir")
    hplot_cells = results_dir / "hplot-outputs-csv" / "cells"
    if not hplot_cells.exists():
        raise click.ClickException(
            "H-Plot cell outputs were not found. Run `sptxinsight run` "
            "or `sptxinsight hplot` first."
        )
    samples, _ = _slide_paths_from_results(results_dir)
    if len({sample.stem for sample in samples}) != len(samples):
        raise click.ClickException(
            "Sample names must be unique within the results directory."
        )
    try:
        settings = IcppSettings(
            max_neighbor_distance_um=max_neighbor_distance,
            k=k,
            n=n,
            r=r,
            bandwidth_um=bandwidth_um,
            grid_spacing_um=grid_spacing_um,
            step_um=step_um,
            support_um=support_um,
            max_length_um=max_length_um,
            post_entry_um=post_entry_um,
            profile_spacing_um=profile_spacing_um,
            max_origins=max_origins,
            seed=seed,
        )
        for sample in samples:
            counts = icpp_sample(
                results_dir, sample.stem, settings, overwrite=overwrite
            )
            click.echo(
                f"{sample.stem}: {counts['eligible_origins']} outside target cells; "
                f"{counts['paths']} paths, {counts['entered']} entered the base region."
            )
    except (ValueError, KeyError, OSError) as exc:
        raise click.ClickException(str(exc)) from exc
    click.secho("\nICPP completed successfully.\n", fg="green")
