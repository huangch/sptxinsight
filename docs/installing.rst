Installing
==========

Standalone
----------

A fresh conda environment is fine:

.. code-block:: bash

   pip install -e .

This installs the core runtime stack (``click``, ``anndata>=0.11,<0.13``,
``scanpy<1.11``, ``numpy<2``, ``pandas>=2``, ``scipy>=1.10``, ``h5py``,
``tqdm``, ``torch``, ``torch_geometric``, ``igraph``, ``leidenalg``,
``pynndescent``, ``joblib``, ``geopandas``, ``shapely``, ``pyogrio``,
``harmonypy``, ``fsspec`` and the ``boto3`` / ``s3fs`` / ``gcsfs`` storage
stack, ``zarr<3``).

Inside the shared ``wsinsight`` conda env
-----------------------------------------

The version caps in ``pyproject.toml`` (notably ``numpy<2``, ``zarr<3``,
``fsspec<2026``) keep ``sptxinsight`` co-installable with WSInsight, which
pins the same generation for ``tiffslide`` / ``large-image`` /
``histomicstk``. In that env, install **without dependencies** so ``pip``
cannot silently upgrade those caps; every runtime dependency is already
present:

.. code-block:: bash

   pip install --no-deps -e .

Optional extras
---------------

.. list-table::
   :header-rows: 1
   :widths: 15 50 35

   * - Extra
     - Adds
     - Note
   * - ``mcp``
     - ``fastmcp>=4.0,<5``
     - Installs the ``sptxinsight-mcp`` console script
       (Model Context Protocol server).
   * - ``kurtorank``
     - ``kurtorank>=3.1.0``, ``scikit-misc>=0.3``, plus
       ``numpy<2``/``zarr<3``/``squidpy<1.7``/``spatialdata<0.5``/
       ``spatialdata-io<0.7``/``xarray<2025``/``dask``/
       ``distributed`` caps
     - Enables ``annotate``, ``marker-init``, ``marker-rerank``.
   * - ``spatialdata``
     - ``spatialdata``
     - Needs ``numpy>=2`` + ``zarr>=3`` — incompatible with the shared
       ``wsinsight`` env (use a dedicated numpy-2 env).
   * - ``docs``
     - ``sphinx``, ``pydata-sphinx-theme``, ``sphinx-autoapi``,
       ``sphinx-click``, ``sphinx-copybutton``
     - Builds the Sphinx docs under ``docs/``.
   * - ``dev``
     - ``pytest``, ``pytest-cov``, ``ruff``, ``pre_commit``
     - Run the test suite and pre-commit hooks.

There is **no** ``scanpy`` or ``harmony`` extra — both are already pulled in
as core dependencies (``scanpy<1.11`` and ``harmonypy>=0.0.9``).

Install with KurtoRank-powered annotation enabled:

.. code-block:: bash

   pip install -e '.[kurtorank]'

Install just the MCP server (no KurtoRank annotation):

.. code-block:: bash

   pip install -e '.[mcp]'

Contributors typically install:

.. code-block:: bash

   pip install -e '.[docs,dev]'

Annotation input behavior
-------------------------

``sptxinsight annotate`` accepts either:

* an exact Xenium directory containing files such as
  ``cell_by_feature_matrix.h5`` and ``cells.csv.gz``
* or AnnData inputs (``.h5ad``, ``.zarr``, or an ``sptx-list://`` manifest)

It does **not** auto-append ``/outs``. If your Xenium export lives in
``sample/outs/``, pass ``-i sample/outs`` explicitly.

When ``--markers-csv`` is omitted, the annotation path uses Kurtorank's bundled
default panel, ``markers-v6.csv``. ``--include-immune`` (default) adds shared
``immune`` / ``circulating`` marker rows alongside the chosen
``--tissue-type``; ``--no-include-immune`` restricts annotation to tissue-only
markers. ``--normal-only`` excludes cancer markers from the default panel.

Building these docs
-------------------

.. code-block:: bash

   pip install -e '.[docs]'
   cd docs
   make html                            # output in docs/_build/html

The project is configured with ``alabaster`` and only stdlib Sphinx
extensions (``sphinx.ext.intersphinx``, ``numpy.napoleon``, ``viewcode``),
so the docs build against any Python environment with ``sphinx`` installed.

Verifying your install
----------------------

A 10-line smoke test that loads each subcommand:

.. code-block:: bash

   sptxinsight --help                  # top-level groups
   sptxinsight schema --commands-only  # machine-readable command list
   sptxinsight run --help              # ingest flags
   sptxinsight niche --help            # niche-discovery flags
