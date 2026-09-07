Command-line interface
======================

The ``sptxinsight`` script is a Click group. The ``--backend`` flag selects
the sample loader (``anndata``, ``zarr``, ``spatialdata``); ``--log-level``
sets the loudness of logging. Both are global and apply before the
subcommand. Use ``sptxinsight --help`` to print the live command list, or
``sptxinsight schema --commands-only`` for the same list as JSON.

Visibility matrix
-----------------

.. list-table::
   :header-rows: 1
   :widths: 22 32 30

   * - Command
     - Visible by default?
     - Purpose
   * - ``run``
     - yes
     - Ingest samples and write aggregated H-Plot outputs.
   * - ``verify``
     - yes
     - Confirm samples are cell-typed; report per-type counts.
   * - ``export``
     - yes
     - Print the path to the aggregated H-Plot table if present.
   * - ``schema``
     - yes
     - Emit JSON schema of every (registered) subcommand.
   * - ``niche``
     - yes
     - Discover cell-type / gene-expression / hybrid niches.
   * - ``niche-profile``
     - yes
     - Summarize each niche's cell types and enriched markers.
   * - ``annotate``
     - Requires ``[kurtorank]`` extra
     - Run KurtoRank annotation on the inputs.
   * - ``marker-init``
     - Requires ``[kurtorank]`` extra
     - Build a skeleton marker panel (KurtoRank ``build-panel``).
   * - ``marker-rerank``
     - Requires ``[kurtorank]`` extra
     - Rerank marker genes against CELLxGENE Census.
   * - ``hplot``
     - Needs ``SPTXINSIGHT_EXPERIMENTAL=1``
     - Compute H-Plot layer curves from already-ingested CSVs.
   * - ``hplot-finalize``
     - Needs ``SPTXINSIGHT_EXPERIMENTAL=1``
     - Aggregate per-sample H-Plot outputs (``hplot-outputs.csv``).
   * - ``cci``
     - Needs ``SPTXINSIGHT_EXPERIMENTAL=1``
     - Per-cell ligand-receptor scoring over distance-pruned graph.
   * - ``agg``
     - Needs ``SPTXINSIGHT_EXPERIMENTAL=1``
     - Density-gated cell-type aggregate detection (e.g. TLS).

``ingest`` is intentionally not exposed as a subcommand:
``wsinsight import --platform xenium-h5ad`` consumes the sptxinsight
``annotated.h5ad`` files directly without the intermediate
``model-outputs-csv/`` conversion step. The ``ingest`` module is shipped for
internal / programmatic use.

``run``
-------

.. code-block:: bash

   sptxinsight run \
     -s ./samples                   # dir of .h5ad/.zarr, or sptx-list:///list.txt
     -o ./results                   # local dir or s3://bucket/prefix
     --base-type tumor --target-type lymphocyte

Required:
  ``-s/--sptx-dir``  input directory of spatial samples (``*.h5ad`` or
  ``*.zarr``) or an ``sptx-list:///path/to/list.txt`` URI with one sample
  path per line; an optional TAB/comma-separated 2nd column overrides the
  default sample id.

  ``-o/--results-dir``  output directory (local, or ``s3://``/``gs://``).

Common options:

* ``--cell-type-key`` (default ``cell_type``) and
  ``--spatial-key`` (default ``spatial``) — keys into ``adata.obs`` and
  ``adata.obsm``.
* ``--base-type`` / ``--target-type`` — base region and target quantity.
  By default these name **cell types**; the H-Plot y-value is then the
  target-type proportion per layer.
* ``--base-type-by {celltype,gene}`` /
  ``--target-type-by {celltype,gene}`` — switch either axis to **genes**;
  ``--target-type-by gene`` makes the y-value the target gene's mean
  expression and ``target_count`` the count of expressing cells.
* ``--expression-matrix`` — ``X`` (default), ``raw`` (``adata.raw.X``), or
  a layer name in ``adata.layers``. Only used in gene mode.
* ``--base-gene-threshold`` — minimum mean ``base_type`` expression for a
  cell to count as base-positive in gene mode (default ``0.0``).
* ``--hplot-max-neighbor-distance``, ``--hplot-k``, ``--hplot-n``,
  ``--hplot-r``, ``--hplot-range-min``/``--hplot-range-max`` — control the
  H-Plot layer window and the Delaunay / neighborhood parameters used to
  build the spatial graph.
* ``--hplot-samples-with-valid-range-only`` — keep only samples whose
  H-Plot range is fully populated.
* ``--num-workers`` (default ``8``, ``>= 1``) — process N samples (each in
  its own thread) concurrently.
* ``--overwrite`` — re-process samples whose ``model-outputs-csv/<id>.csv``
  is already on disk (otherwise they are skipped).

When ``--*-type-by gene`` is active the per-sample contract CSV also
carries ``expr_<gene>`` columns. Cell-type mode is unchanged and produces
byte-identical results to before.

``verify``
----------

.. code-block:: bash

   sptxinsight verify -s ./samples
   sptxinsight verify -s ./samples -v             # list per-sample cell types
   sptxinsight verify -s ./samples -vv            # also list the gene panel (gene mode)

Reports how many cells of each type appear in each sample. ``-v`` makes the
output verbose; ``-vv`` additionally lists the gene panel when used with
``--*-type-by gene`` workflows. Useful as a sanity check before running
``run`` on new data — a sample that has zero cells of the requested
``--base-type`` will silently produce empty region outputs.

``export``
----------

.. code-block:: bash

   sptxinsight export -o ./results

Prints the absolute path of the aggregated ``hplot-outputs.csv`` produced by
``run`` (or ``hplot-finalize`` once that command has been run) so that
downstream tooling can pipe it directly without re-discovering it. Returns
non-zero if the table does not exist.

``schema``
----------

.. code-block:: bash

   sptxinsight schema                              # full schema to stdout
   sptxinsight schema --output ./schema.json       # write to file
   sptxinsight schema --commands-only              # flat command list

Serialises the runtime CLI to JSON (``schema_version: 1``). The full schema
includes every flag's type (``string``/``int``/``float``/``bool``/``choice``/
``path``), default, help text, required flag, multiple-flag, and (for
``choice`` / ``path``) the permitted values or path-class. Used by:

* ``sptxinsight.sh`` (caches ``--commands-only`` output in
  ``~/.cache/sptxinsight/commands.txt``, TTL controlled by
  ``SPTXINSIGHT_COMMANDS_TTL_SECONDS``).
* ``sptxinsight-mcp`` (registers each registered subcommand as an MCP tool
  on server startup, so the tool surface never drifts from the CLI).

``schema`` itself is excluded from the schema output so adding new options
to it (such as ``--commands-only``) never changes the schema body.

``niche``
---------

See :doc:`niche` for the full reference — modes, k-hop composition,
shared PCA, DGI encoder, profiling, and using niches as an H-Plot axis.

``niche-profile``
-----------------

.. code-block:: bash

   sptxinsight niche-profile -o ./results --top-types 5 --top-genes 10
   sptxinsight niche-profile -o ./results --mode expression           # gene niches
   sptxinsight niche-profile -o ./results --mode both                # hybrid niches
   sptxinsight niche-profile -o ./results --agreement                # always emit agreement CSV

Summarises each niche's dominant cell types plus top enriched marker genes
(gene modes only) and emits the celltype-vs-gene niche agreement CSV when
both families exist. ``--mode`` must match the matching ``niche --mode`` run
(default ``celltype``). ``--agreement / --no-agreement`` (default: emit only
when both families exist) forces the agreement CSV on/off; ``--top-types``
(default 5) and ``--top-genes`` (default 10) cap the per-niche summaries.

Writes ``niche-profile-composition.csv`` (and ``niche-profile-markers.csv``
in gene modes; suffix ``-gex`` / ``-hybrid``) plus ``niche-agreement.csv``
under the results directory.

``annotate`` (requires ``[kurtorank]``)
---------------------------------------

.. code-block:: bash

   pip install -e '.[kurtorank]'

   sptxinsight annotate \
     -i ./sample_outs \
     --tissue-type breast \
     -o ./annotate_results

Optional flags include:

* ``-i/--input-path`` — exact Xenium directory (``cells.csv.gz``,
  ``cell_by_feature_matrix.h5``), AnnData (``.h5ad`` / ``.zarr``), or an
  ``sptx-list:///manifest.txt`` URI. **Not** modified to add ``/outs``.
* ``--tissue-type`` (required) — tissue label for the marker panel.
* ``--markers-csv`` — custom KurtoRank marker panel; the default
  ``markers-v6.csv`` ships with the package.
* ``--include-immune`` / ``--no-include-immune`` (default include) — add or
  omit shared ``immune`` / ``circulating`` marker rows.
* ``--normal-only`` / ``--include-cancer`` (default include cancer) —
  restrict or extend to cancer markers in the bundled panel.
* ``--common-only`` / ``--no-common-only`` (default common) — restrict to
  markers present across the bundled reference atlases.
* ``--chosen-leiden-res``, ``--use-graphclust`` / ``--use-leiden``,
  ``--n-top-genes``, ``--upper-percentile``, ``--lower-percentile``,
  ``--min-cells``, ``--min-genes``, ``--n-perm``, ``--n-jobs``,
  ``--allow-cuda-parallel`` / ``--no-allow-cuda-parallel`` — KurtoRank
  algorithm knobs (defaults match the upstream Kurtorank CLI).
* ``--plot-dpi``, ``--plot-format png|svg``, ``--generate-plots`` /
  ``--no-generate-plots``, ``--regenerate-plots`` / ``--no-regenerate-plots``
  — output plots.
* ``--cell-type-key`` / ``--spatial-key`` (default ``cell_type``,
  ``spatial``) — output keys when the input is AnnData.

``marker-init`` / ``marker-rerank`` (requires ``[kurtorank]``)
---------------------------------------------------------------

.. code-block:: bash

   sptxinsight marker-init    --help
   sptxinsight marker-rerank  --help

Thin KurtoRank wrappers — ``marker-init`` builds a skeleton marker panel
from DISCO atlases; ``marker-rerank`` reranks marker genes against
CELLxGENE Census. Both inherit the same marker-panel defaults as
``annotate``.

``hplot`` (experimental — needs ``SPTXINSIGHT_EXPERIMENTAL=1``)
------------------------------------------------------------------------------------------------------

.. code-block:: bash

   SPTXINSIGHT_EXPERIMENTAL=1 sptxinsight hplot -o ./results \
     --base-type tumor --target-type lymphocyte      # cell-type axis (default)

   SPTXINSIGHT_EXPERIMENTAL=1 sptxinsight hplot -o ./results \
     --base-type EPCAM --base-by gene --base-gene-threshold 1.0 \
     --target-type CD8A --target-type-by gene         # gene axis

   SPTXINSIGHT_EXPERIMENTAL=1 sptxinsight hplot -o ./results \
     --base-type 3 --base-by nichegex \
     --target-type 0 --target-by nichegex             # niche axis

Recomputes H-Plot layer curves from a previously-ingested
``model-outputs-csv/``. Same neighborhood flags as ``run``
(``--max-neighbor-distance``, ``--k``, ``--n``, ``-r``, etc.), but with a
richer set of axes: ``--base-by`` / ``--target-by`` accept ``celltype``
(default), ``gene``, ``niche`` / ``nichegex`` / ``nichehybrid`` (run
``sptxinsight niche --mode …`` first), ``cci`` (run ``sptxinsight cci``
first), or ``aggregate`` (run ``sptxinsight agg --name <name>`` first).
Niche families on both axes must match.

``hplot-finalize`` (experimental — needs ``SPTXINSIGHT_EXPERIMENTAL=1``)
----------------------------------------------------------------------------

Aggregates per-sample H-Plot outputs into ``hplot-outputs.csv``. Reads from
``hplot-outputs/`` (newer path) when present, falls back to
``hplot-outputs-csv/hplots/`` (legacy path) so existing downstream tooling
keeps working.

``cci`` (experimental — needs ``SPTXINSIGHT_EXPERIMENTAL=1``)
-----------------------------------------------------------------

.. code-block:: bash

   SPTXINSIGHT_EXPERIMENTAL=1 sptxinsight cci -o ./results -d-max 50 --lambda 0.05

Scores per-cell ligand-receptor signalling over the Delaunay cell graph
pruned to ``--d-max`` microns and distance-weighted by ``--lambda``. Reads
``data/human_lr_pair.csv`` for the LR pair list. Each pair yields four
per-cell columns (``cci_<LIG>_<REC>_{out,in}_{mean,sum}``); the summary table
``cci-outputs.csv`` aggregates per (sample × LR pair). Use
``sptxinsight hplot --base-by cci --target-by cci …`` to plot a chosen
pair's score as an H-Plot axis.

``agg`` (experimental — needs ``SPTXINSIGHT_EXPERIMENTAL=1``)
-------------------------------------------------------------

.. code-block:: bash

   SPTXINSIGHT_EXPERIMENTAL=1 sptxinsight agg \
     --name tls \
     --types t_cell,b_cell \
     -o ./results

Detects connected, density-gated aggregates of the named ingredient cell
types using the cached Delaunay graph. Produces namespaced artifacts:

* ``model-outputs-csv/<id>.csv`` gains an ``object_<name>_prob_<name>``
  column.
* ``agg-<name>-outputs-csv/<id>.csv`` is per-aggregate (suitable as the
  ``--base-by aggregate`` axis in ``sptxinsight hplot``).
* ``graphs/<id>.h5`` carries a ``agg/<name>/`` quotient-graph group.

``--name`` must match ``^[a-z0-9_]+$`` so the artifact names stay valid
identifiers / CSV column stems.

Outputs
-------

After ``sptxinsight run``:

.. code-block:: text

   results/
     model-outputs-csv/<id>.csv       # center_x, center_y, prob_<type>, expr_<gene> …
     graphs/<id>.h5                   # cached Delaunay graph (shared across niche modes)

After ``sptxinsight niche`` (one or more modes):

.. code-block:: text

     niche-outputs-csv/cells/<id>.csv      # per-cell niche_<n>  (--mode celltype)
     niche-gex-outputs-csv/cells/<id>.csv  # per-cell gexniche_<n>
     niche-hybrid-outputs-csv/cells/<id>.csv # per-cell hniche_<n> (mode both)

After ``sptxinsight niche-profile``:

.. code-block:: text

     niche-profile-composition.csv
     niche-profile-markers.csv             # gene modes only
     niche-profile-composition-<mode>.csv  # one per profiled mode (multi-mode runs)
     niche-profile-markers-<mode>.csv
     niche-agreement.csv                   # when both celltype + expression niches exist

After ``sptxinsight run`` + experimental ``hplot-finalize``:

.. code-block:: text

     hplot-outputs.csv                     # aggregated, gap-filled layer table
     hplot-outputs-csv/hplots/<id>.csv     # per-sample curves (legacy path)
     hplot-outputs/<id>/…                  # per-sample curves (newer path)

H-Plot distances follow the WSInsight contract: ``layer`` is the signed
graph-hop index from the base-region border, ``distance_um`` is the
cumulative physical distance in microns derived from Delaunay edge
lengths. Per-cell outputs also carry explicit hop columns
(``hplot_layer``, ``signed_distance_to_border_hops``); legacy
``signed_distance_to_border`` is kept as a hop-distance alias.

Environment variables
---------------------

* ``S3_STORAGE_OPTIONS`` / ``GS_STORAGE_OPTIONS`` — JSON dict handed to
  ``fsspec`` when reading ``s3://`` / ``gs://`` URIs.
* ``SPTXINSIGHT_REMOTE_CACHE_DIR`` — local read-through cache directory for
  remote URIs.
* ``SPTXINSIGHT_BACKEND`` / ``SPTXINSIGHT_IMAGE`` /
  ``SPTXINSIGHT_DATA_DIR`` / ``SPTXINSIGHT_HF_CACHE_VOLUME`` —
  ``./sptxinsight.sh`` wrapper.
* ``SPTXINSIGHT_COMMANDS_TTL_SECONDS`` — CLI cache TTL for the wrapper
  (default ``86400`` seconds).
* ``SPTXINSIGHT_EXPERIMENTAL`` — set to ``1``/``true``/``yes``/``on`` to
  expose experimental subcommands.

``sptxinsight.sh`` wrapper
--------------------------

The unified native-or-docker runner. Equivalent to ``wsinsight.sh`` /
``hplot.sh``. The wrapper's own runner-selector flag is ``--runner`` (NOT
``-b`` / ``--backend``) so it does not collide with ``sptxinsight``'s own
``--backend {anndata,zarr,spatialdata}`` flag.

.. code-block:: bash

   ./sptxinsight.sh where           # absolute path of the wrapper
   ./sptxinsight.sh status          # current effective config
   ./sptxinsight.sh doctor          # preflight

   ./sptxinsight.sh run --runner native \
     -s ./samples -o ./results --base-type tumor --target-type lymphocyte

   ./sptxinsight.sh run --runner docker \
     -s ./samples -o ./results --base-type tumor --target-type lymphocyte

   SPTXINSIGHT_RUNNER=docker ./sptxinsight.sh -d /workspace run \
     --base-type tumor --target-type lymphocyte

The wrapper auto-discovers sptxinsight subcommand names (cached at
``~/.cache/sptxinsight/commands.txt``, TTL
``SPTXINSIGHT_COMMANDS_TTL_SECONDS``) so the first positional argument
that names a sptxinsight subcommand switches the wrapper into
passthrough. ``--`` forces passthrough explicitly. ``-d DIR`` (or
``SPTXINSIGHT_DATA_DIR``) is required when ``--runner docker`` is in
effect — it names the host directory that gets bind-mounted to
``/workspace`` inside the ``huangchtw/sptxinsight:latest`` container.
