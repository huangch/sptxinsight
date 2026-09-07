sptxinsight
===========

Spatial-transcriptomics analysis built on the `H-Plot
<https://github.com/huangch/wsinsight>`__ engine. ``sptxinsight`` consumes
AnnData (``adata.obsm["spatial"]`` in microns, plus a categorical
``adata.obs["cell_type"]``) and produces per-sample layer-wise composition
tables, cell-clustered niche labels with profile summaries, ligand-receptor
scores, and density-gated cell-type aggregates.

Where WSInsight ingests whole-slide images, ``sptxinsight`` ingests spatial
samples whose coordinates are already in microns. It vendors the WSInsight
H-Plot engine under ``sptxinsight.insightlib`` and adds the spatial-graph
niche discovery path (``torch`` + ``torch_geometric``), the shared PCA of
expression features, and a CLI that talks to ``h5ad`` / ``zarr`` / cloud
URIs (``s3://``, ``gs://``) via the same ``URIPath`` layer as WSInsight.

- **Repository:** https://github.com/huangch/sptxinsight
- **License:** Apache-2.0
- **Python:** 3.11+
- **Status:** Alpha

.. toctree::
   :maxdepth: 2
   :caption: Contents

   installing
   cli
   niche

Quick start
-----------

.. code-block:: bash

   pip install -e .                   # standalone (fresh env)
   pip install -e '.[kurtorank]'      # enables `annotate`, `marker-*`
   pip install --no-deps -e .         # inside the shared wsinsight conda env

   sptxinsight run \
     -s ./samples \
     -o ./results \
     --base-type tumor --target-type lymphocyte

   sptxinsight niche -o ./results --clusters 8 --k-hops 3

Indices and tables
------------------

* :ref:`genindex`
* :ref:`search`
