Niches
======

A **niche** is a recurring local cell mixture — e.g. a tumor core, an
immune-infiltrated rim, or a stromal band. ``sptxinsight niche`` discovers
them unsupervised: it builds per-sample Delaunay cell graphs, gathers k-hop
composition (or expression) features, trains a global DGI encoder, clusters
the embeddings, and writes a one-hot ``niche_<n>`` label per cell. Run it
**after** ``sptxinsight run`` so a ``model-outputs-csv/`` directory (and
its cached Delaunay graph in ``graphs/``) is on disk.

.. code-block:: bash

   # Cell-type niches, fix KMeans k = 8 and widen the neighbourhood:
   sptxinsight niche -o ./results --clusters 8 --k-hops 3
   sptxinsight niche -o ./results --clusters 8 --k-hops 3 --regions

   # Gene-expression niches (k-hop mean expression) with center correction:
   sptxinsight niche -o ./results --mode expression --batch-correct center

   # Same mode, feed every gene into the encoder instead of PCA-reduced features:
   sptxinsight niche -o ./results --mode expression --disable-pca

Modes
-----

``--mode`` selects what drives the niches and namespaces the outputs so the
three families coexist on the same cells:

.. list-table::
   :header-rows: 1
   :widths: 18 32 25 25

   * - ``--mode``
     - features
     - output folder
     - one-hot columns
   * - ``celltype`` (default)
     - k-hop cell-type composition
     - ``niche-outputs-csv/``
     - ``niche_<n>``
   * - ``expression``
     - k-hop mean gene expression (``expr_``)
     - ``niche-gex-outputs-csv/``
     - ``gexniche_<n>``
   * - ``both``
     - composition + expression (fused)
     - ``niche-hybrid-outputs-csv/``
     - ``hniche_<n>``

Run the command once per mode to get **parallel** cell-type and gene
niches on the same cells; ``celltype`` stays byte-identical to earlier
releases. Use ``sptxinsight niche-profile --mode {celltype,expression,both}``
to profile any one or all three.

Shared PCA of expression features (default on)
----------------------------------------------

For ``expression`` / ``both`` modes the per-cell gene panel is reduced to
a shared set of principal components before the k-hop aggregation
(default ``--pca-components 50``). The basis is fit **once on the pooled
cohort** with an ``IncrementalPCA`` and applied identically to every
sample, which:

- denoises the sparse gene panel,
- shrinks the encoder input (``50 · hops`` instead of ``n_genes · hops``), and
- keeps niches comparable across samples.

PCA only affects the **encoder input** — the interpretable ``expr_`` columns
are kept for ``niche-profile`` markers. Cached checkpoints are tagged with
the PCA setting (e.g. ``slide-graphs-gex-pca50.joblib``) so toggling PCA
never reuses a stale cache.

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Option
     - Effect
   * - ``--pca-components N``
     - Number of shared components (min 2; default 50). The effective
       dimension is ``min(N, n_genes)``.
   * - ``--disable-pca``
     - Feed all genes to the encoder instead of the PCA-reduced features.

DGI encoder and early stopping
------------------------------

The DGI encoder is trained per run across the concatenated cohort
embeddings, with early stopping on the **mean** loss. Training is bounded
by ``--epochs`` (default ``300``) but typically finishes much sooner
because of the early-stopping triplet:

.. list-table::
   :header-rows: 1
   :widths: 18 70

   * - Flag
     - Effect
   * - ``--min-epochs N`` (default ``50``)
     - Never stop before this many epochs have elapsed.
   * - ``--patience N`` (default ``20``)
     - Stop after this many consecutive epochs without a mean-loss
       improvement greater than ``--min-delta``.
   * - ``--min-delta R`` (default ``1e-4``)
     - Minimum relative mean-loss improvement to reset the early-stopping
       patience counter.

``--amp`` enables CUDA automatic mixed precision for DGI training — faster,
lower GPU memory, off by default; no effect on CPU/MPS.

Other key options
-----------------

* ``--clusters N`` — fix KMeans k; omit for an automatic Leiden sweep that
  picks the best silhouette.
* ``--k-hops`` (default ``2``) — neighbourhood depth used for composition
  features.
* ``--max-edge-len-um`` (default ``25.0``) — maximum Delaunay edge length
  when building the cell graph.
* ``--max-cell-radius-um`` (default ``15.0``) — only relevant with
  ``--regions`` (merges the per-cell labels into annotation-level regions).
* ``--soft`` — use soft (probability) composition features instead of hard
  argmax labels.
* ``--batch-correct {none,center,harmony}`` — cross-sample correction of
  the embeddings. Use a **technical** unit such as sample or run as the
  batch — applying it on a biological condition hides the same condition's
  effect. ``harmony`` needs the optional ``harmonypy`` package (already a
  core dep of ``sptxinsight``).
* ``--regions`` — also merge cells into annotation-level regions via
  geopandas + shapely.
* ``--expression`` — a deprecated alias for ``--mode both``. Prefer
  ``--mode``.
* ``--overwrite`` — delete cached checkpoints and recompute all niche
  outputs.

Naming niches
-------------

.. code-block:: bash

   sptxinsight niche-profile -o ./results --top-types 5 --top-genes 10
   sptxinsight niche-profile -o ./results --mode expression            # gene niches
   sptxinsight niche-profile -o ./results --mode both                 # hybrid niches
   sptxinsight niche-profile -o ./results --agreement                 # always emit agreement

``niche-profile`` writes ``niche-profile-composition.csv`` (per-niche
cell-type fractions; the ``expression`` and ``both`` modes append a
``-gex`` / ``-hybrid`` suffix) and, when ``expr_`` columns are present,
``niche-profile-markers.csv``. When both cell-type and gene-expression
niches exist, it also emits ``niche-agreement.csv`` with the **normalized
mutual information plus cross-tab** showing where the two definitions of
"niche" diverge.

Niches as an H-Plot axis
------------------------

Once niches exist on disk, the experimental ``sptxinsight hplot`` command
can use them as the **base** region or the **target** quantity — the
y-value is then the per-layer **fraction of cells belonging to that
niche**:

.. code-block:: bash

   SPTXINSIGHT_EXPERIMENTAL=1 sptxinsight hplot -o ./results \
     --base-type tumor --base-by celltype \
     --target-type 7 --target-by niche                 # fraction of cells in niche_7

   SPTXINSIGHT_EXPERIMENTAL=1 sptxinsight hplot -o ./results \
     --base-type tumor --base-by celltype \
     --target-type 3 --target-by nichegex              # fraction of cells in gexniche_3

   SPTXINSIGHT_EXPERIMENTAL=1 sptxinsight hplot -o ./results \
     --base-type 0 --base-by nichehybrid \
     --target-type 5 --target-by nichehybrid            # hybrid niches

``--base-by`` / ``--target-by`` accept ``celltype`` (default), ``gene``, a
niche family (``niche`` = cell-type, ``nichegex`` = gene expression,
``nichehybrid`` = fused), ``cci`` (ligand-receptor columns from
``sptxinsight cci``), or ``aggregate`` (``object_<name>_prob_<name>``
columns from ``sptxinsight agg``). When both axes are niche families they
must match; otherwise they're independent. ``--base-gene-threshold``
applies only to ``--base-by gene``. Niche ids may be given as bare
integers (``7``) or with the family prefix (``niche_7`` / ``gexniche_7``).

H-Plot distances follow the WSInsight contract: ``layer`` is the signed
graph-hop index from the base-region border, ``distance_um`` is the
cumulative physical distance in microns derived from Delaunay edge
lengths.
