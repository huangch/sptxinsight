# sptxinsight

Spatial-transcriptomics companion of [WSInsight](https://github.com/huangch/wsinsight).
Where WSInsight ingests whole-slide images and runs cell detection, `sptxinsight`
starts from pre-segmented AnnData (`adata.obsm["spatial"]` in microns + a
categorical `adata.obs["cell_type"]`) and runs H-Plot layer-wise composition,
inferred cellular path profiling (ICPP), inflamed / excluded / desert
border profiling (IED-Profiling), unsupervised niche discovery,
ligand-receptor scoring, and density-gated cell-type aggregate detection.

`sptxinsight` runs end-to-end on a CPU — no WSI / torch / GPU stack required at
runtime. The niche-discovery encoder (`sptxinsight niche`) does use `torch` +
`torch_geometric`; an NVIDIA GPU speeds it up via `--amp`, but CPU training is
supported.
`sptxinsight iedp` uses `torch` on the CPU by default (`--device cuda:N` optional).

- **Python:** 3.11+
- **License:** Apache-2.0
- **Status:** Alpha

## Install

### Fresh env

```bash
pip install -e .
```

### Inside the shared `wsinsight` conda env

```bash
pip install --no-deps -e .
```

The version caps in `pyproject.toml` (`numpy<2`, `zarr<3`, `fsspec<2026`) keep
`sptxinsight` *co-installable* with `wsinsight` (which pins the same generation
for `tiffslide` / `large-image` / `histomicstk`). Installing with `--no-deps`
prevents `pip` from silently upgrading those caps; every runtime dependency is
already present in that env.

### Optional extras

| Extra | Adds | Note |
|---|---|---|
| `mcp` | `fastmcp>=4.0,<5` | `sptxinsight-mcp` console script — Model Context Protocol server. |
| `kurtorank` | `kurtorank>=3.1.0`, `scikit-misc>=0.3`, plus numpy/zarr/squidpy/spatialdata caps | Enables `annotate`, `marker-init`, `marker-rerank`. |
| `spatialdata` | `spatialdata` | Needs `numpy>=2` + `zarr>=3` — incompatible with the shared `wsinsight` env. |
| `docs` | `sphinx`, `pydata-sphinx-theme`, `sphinx-autoapi`, `sphinx-click`, `sphinx-copybutton` | Builds the docs under `docs/`. |
| `dev` | `pytest`, `pytest-cov`, `ruff`, `pre_commit` | Test suite + lint. |

```bash
pip install -e '.[kurtorank]'      # KurtoRank-backed annotation
pip install -e '.[mcp]'            # MCP server
pip install -e '.[docs,dev]'       # contributors
```

There is no `scanpy` extra — `scanpy<1.11` is a core dependency.
`harmonypy` (used by `niche --batch-correct harmony`) is also a core
dependency.

## CLI quick start

```bash
sptxinsight run \
  -s ./samples \                     # dir of .h5ad/.zarr, or sptx-list:///list.txt
  -o ./results \                     # local dir or s3://bucket/prefix
  --base-type tumor --target-type lymphocyte
```

Each sample must carry `adata.obsm["spatial"]` (N×2 microns) and a categorical
`adata.obs["cell_type"]`. Cloud locations (`s3://`, `gs://`) work with the same
flag; set `S3_STORAGE_OPTIONS` / `GS_STORAGE_OPTIONS` env JSON for credentials
and `SPTXINSIGHT_REMOTE_CACHE_DIR` for the local read-through cache.

Run all subcommands from `./sptxinsight.sh` instead of `sptxinsight` directly
when you want a unified native-or-docker runner:

```bash
./sptxinsight.sh run -s ./samples -o ./results --base-type tumor --target-type lymphocyte
./sptxinsight.sh --runner docker -d ./project run \
  -s ./samples -o ./results --base-type tumor --target-type lymphocyte
```

`./sptxinsight.sh` mirrors the same pattern as `wsinsight.sh`. See `sptxinsight.sh --help`.

For a private registry, authenticate with `docker login <registry-host>` and
set `SPTXINSIGHT_IMAGE` to the full image reference. Pass `--dry-run` before the
SPTxInsight subcommand to check the selected image and mounts without pulling
or starting a container.

### `sptx-list://` manifest

One sample path per line; blank lines and `#` comments are ignored. An optional
second column (TAB- or comma-separated) sets an explicit **sample id** — use it
when files share a stem (e.g. every Xenium export is named `cells.h5ad`).
Without a 2nd column the id defaults to the file stem.

```text
# path                          TAB    sample_id
/data/projX/cells.h5ad      	TAB    XENIUM_X01
/data/projY/cells.h5ad      	TAB    XENIUM_Y02
/data/other/sample_C.h5ad         # no 2nd column -> id = "sample_C"
```

```bash
sptxinsight run -s sptx-list:///data/manifest.txt -o ./results \
  --base-type tumor --target-type lymphocyte
```

## Subcommands

`sptxinsight` exposes the following subcommands. Hidden commands require an
explicit opt-in (env var or extra install). Hidden commands still appear in
`sptxinsight schema` so the schema is complete.

| Command | Visible by default? | Purpose |
|---|---|---|
| `run` | yes | Ingest samples + compute aggregated H-Plot outputs. |
| `verify` | yes | Confirm samples are cell-typed; report per-type counts. |
| `export` | yes | Print the path to the aggregated H-Plot table. |
| `schema` | yes | Emit JSON schema of every (registered) subcommand. |
| `niche` | yes | Discover cell-type / gene-expression / hybrid niches. |
| `niche-profile` | yes | Summarize each niche's cell types + enriched markers. |
| `annotate` | `[kurtorank]` extra | Run KurtoRank annotation on the inputs. |
| `marker-init` | `[kurtorank]` extra | Build a skeleton marker panel (KurtoRank `build-panel`). |
| `marker-rerank` | `[kurtorank]` extra | Rerank markers against CELLxGENE Census. |
| `hplot` | `SPTXINSIGHT_EXPERIMENTAL=1` | Compute H-Plot curves from already-ingested CSVs (cell type / gene / niche / cci / aggregate axes). |
| `hplot-finalize` | `SPTXINSIGHT_EXPERIMENTAL=1` | Aggregate per-sample H-Plot outputs into `hplot-outputs.csv`. |
| `icpp` | `SPTXINSIGHT_EXPERIMENTAL=1` | Infer KDE-guided paths and neighborhood profiles from H-Plot cells. |
| `iedp` | `SPTXINSIGHT_EXPERIMENTAL=1` | Label H-Plot border points as inflamed / excluded / desert (IED-Profiling). |
| `cci` | `SPTXINSIGHT_EXPERIMENTAL=1` | Per-cell ligand-receptor scoring over distance-pruned Delaunay graph. |
| `agg` | `SPTXINSIGHT_EXPERIMENTAL=1` | Density-gated cell-type aggregate detection (e.g. TLS). |

`ingest` is intentionally not a subcommand: `wsinsight import --platform xenium-h5ad`
consumes the sptxinsight `annotated.h5ad` files directly without the intermediate
`model-outputs-csv/` conversion step. The `ingest` module remains in the codebase
for callers who need it programmatically.

### Inferred Cellular Path Profiling (ICPP)

Run H-Plot first, then trace target cells outside its base region:

```bash
sptxinsight run -s ./samples -o ./results \
  --base-type tumor --target-type lymphocyte
SPTXINSIGHT_EXPERIMENTAL=1 sptxinsight icpp -o ./results \
  --max-origins 500 --seed 42
```

Coordinates in `adata.obsm["spatial"]` and all ICPP distances are in microns;
no pixel-size conversion is applied. ICPP uses the base/target marks saved by
H-Plot (including gene, niche, CCI, or aggregate marks). It follows the
Gaussian KDE gradient of base cells using RK4, and records cell-type
compositions in virtual H-Plot neighborhoods along each inferred path.
The profile cell types are the argmax of the available `prob_*` columns.

Use the **same H-Plot graph and region settings** for ICPP:
`--max-neighbor-distance` (default 26 µm), `--k` (2), `--n` (12), and `--r`
(0.59). For `run`, these correspond to the `--hplot-*` options. ICPP rebuilds
the region and checks the saved hop layers; matching layers cannot prove that
the original parameters were identical. Other defaults are KDE bandwidth
30 µm, KDE grid spacing 5 µm, RK4 step 5 µm, total length at most 500 µm,
50 µm after first entry, and 10 µm between profile points.

Outputs are written under `icpp-outputs-csv/`:

- `paths/<sample>.csv`: path fate, termination reason and entry/arc lengths.
- `nodes/<sample>.csv`: sampled path coordinates in microns.
- `profiles/<sample>.csv`: neighborhood validity, size and cell-type proportions.
- `metadata/<sample>.json`: settings, counts, and input/output checksums for safe reuse.

For compatibility with WSInsight, the `slide_id` column holds the **sample
ID**, and `cell_index` is the zero-based row of the H-Plot cells CSV. In
`signed_boundary_arc_um`, distance to first entry is positive before entry and
negative afterward; it is empty if the path never enters. A value of −50 µm
means 50 µm traveled after entry, not that the path remained inside the region.
`--max-origins 500` randomly selects at most 500 eligible starting cells
**per sample before tracing**; it does not guarantee 500 complete paths or
enforce a per-patient limit. Select paths covering the desired window downstream.
Existing output is reused only when its input, settings, and checksums match;
use `--overwrite` to recompute.

These are inferred paths from a static spatial snapshot, not observed cell
migration. The default 40 µm observation-support test checks distances to
nearby cells along each segment; it is **not** a tissue mask. Discrete steps may
miss a narrow region, and paths may terminate before reaching it or stop after
leaving it.

### IED-Profiling (inflamed / excluded / desert)

`iedp` reuses the ICPP path engine but starts from the H-Plot border (hop
layer 0), thinned to one anchor per `--anchor-spacing-um` grid cell (at most
`--max-anchors` per sample). From each anchor the base-cell KDE is ascended
into the base region to its density maximum (no length limit unless `--inside-um`
is given) and descended out of it to a natural endpoint (no length limit unless
`--outside-um` is given; `--outside-coast-ratio r` keeps the previous heading where
the KDE gradient falls below `r` times its value at the anchor, until a hard limit or
another base-cell cluster ahead); virtual H-Plot neighborhoods are sampled every 10 µm and
pooled per side into target (`k`), non-base (`nb`) and total (`n`) counts.

```bash
SPTXINSIGHT_EXPERIMENTAL=1 sptxinsight iedp -o ./results \
  --target-types cd8_t --patient-map patients.csv
```

The H-Plot, ICPP and IEDP graph defaults (`--max-neighbor-distance 26`, `--k 2`,
`--n 12`, `--r 0.59`) and the IEDP KDE bandwidth (10 µm) match WSInsight. They were
selected by held-out tumour-border agreement on TIGER H&E ROIs and have not been
recalibrated on spatial-transcriptomics segmentations. Earlier releases used 25 µm,
`n 8`, `r 0.5` and a 30 µm IEDP bandwidth; pass those options to reproduce older
results. ICPP keeps its 30 µm bandwidth.

Each anchor gets local scores, with `p~ = (k + 0.5) / (n + 1)`:
`I_score = p~(k_in, n_in)` (target / all cells inside),
`E_score = p~_out / (p~_in + p~_out)` and `D_score = 1 - max(p~_in, p~_out)`
(target / non-base cells). Labels, in order (IED rule v2): **U** if either side
has fewer than `--min-cells` non-base cells; **I** if `I_score > tau_I`; **E**
if `E_score > tau_E` and the outside is not target-scarce
(`D_score <= tau_D`); **D** if `D_score > tau_D`; **M** otherwise.
`tau_I` and `tau_E` are `--q-high` quantiles and `tau_D` the `--q-mid` quantile
of a label-permutation null (`--n-permutations` per sample; all labels permuted
within inside/outside for `tau_I`, target labels over all non-base cells for
`tau_E`/`tau_D`) that uses only cell positions and labels, never outcomes.
Every patient has equal weight; pass `--patient-map` (CSV with
`slide_id,patient`, `slide_id` = sample ID) when a patient has several samples, otherwise each
sample is its own patient. CIs come from a patient bootstrap (`--n-boot`). To
apply thresholds from another cohort, pass `--thresholds thresholds.json`
(keys `tau_I`, `tau_E`, `tau_D`).

Each sample is summarised as **Global-IED** in `slide_summary.csv`:
`global_I_score` and `global_D_score` are the mean local scores of determinate
(non-U) anchors; `global_E_score` is the mean over determinate non-D anchors
(empty if none), because without target cells on either side the smoothed E
score carries no gradient; `global_{I,E,D,M}_label` is the fraction of
determinate anchors with that label and `global_label` the most frequent label.
`patient_summary.csv` averages these over each patient's samples with equal
weight.

`--target-types` replaces H-Plot's target marks with one or more cell types
(for example several T-cell classes); without it the H-Plot target marks are
used. The excluded phenotype is defined by CD8 T cells, so prefer a CD8 class
when the panel resolves one. Use the same H-Plot graph and region settings as
for ICPP. `--device cuda:N` runs tracing and the null on a GPU (torch).

Outputs under `iedp-outputs-csv/`: per-sample `anchors/`, `null/`, `profiles/`
and `metadata/` (cached and reused like ICPP; `--overwrite` to recompute), plus
cohort-level `thresholds.json`, `anchor_labels.csv` (local scores and labels),
`slide_summary.csv` and `patient_summary.csv` (Global-IED), which are
recomputed on every run.

### Gene-expression H-Plots

`--base-type` / `--target-type` default to **cell types**; the H-Plot y-value
is then the target-type proportion per layer. Switch either axis to **genes**
with `--base-type-by gene` / `--target-type-by gene`; the named lists then
become gene symbols and the y-value switches to the target gene's mean
expression per layer (`target_count` becomes the count of expressing cells).
`--expression-matrix` selects the source (`X` default, `raw`, or any layer in
`adata.layers`). With `--base-type-by gene`, `--base-gene-threshold` controls
membership:

```bash
# Tumor regions by cell type; plot CD8A expression across the layers:
sptxinsight run -s ./samples -o ./results \
  --base-type tumor \
  --target-type CD8A --target-type-by gene \
  --expression-matrix X

# Define the region by gene too (EPCAM-high):
sptxinsight run -s ./samples -o ./results \
  --base-type EPCAM --base-type-by gene --base-gene-threshold 1.0 \
  --target-type CD8A --target-type-by gene
```

When `--*-type-by gene` is active the per-sample contract CSV also carries
`expr_<gene>` columns. Cell-type mode is unchanged and produces byte-identical
results to before.

## Niches

A **niche** is a recurring local cell mixture — e.g. a tumor core, an
immune-infiltrated rim, or a stromal band. `sptxinsight niche` discovers them
unsupervised: it builds per-sample Delaunay cell graphs, gathers k-hop
composition (or expression) features, trains a global DGI encoder, clusters the
embeddings, and writes a one-hot `niche_<n>` label per cell. Run it **after**
`run`.

```bash
# Cell-type niches, fix KMeans k = 8 and widen the neighbourhood:
sptxinsight niche -o ./results --clusters 8 --k-hops 3
sptxinsight niche -o ./results --clusters 8 --k-hops 3 --regions

# Gene-expression niches with cross-sample center correction:
sptxinsight niche -o ./results --mode expression --batch-correct center

# Same mode, feed every gene to the encoder instead of PCA-reduced features:
sptxinsight niche -o ./results --mode expression --disable-pca
```

`--mode` selects what drives the niches and namespaces the outputs so the three
families coexist on the same cells:

| `--mode` | features | output folder | one-hot columns |
| --- | --- | --- | --- |
| `celltype` (default) | k-hop cell-type composition | `niche-outputs-csv/` | `niche_<n>` |
| `expression` | k-hop mean gene expression (`expr_`) | `niche-gex-outputs-csv/` | `gexniche_<n>` |
| `both` | composition + expression (fused) | `niche-hybrid-outputs-csv/` | `hniche_<n>` |

Run the command once per mode to get **parallel** cell-type and gene-expression
niches on the same cells; `celltype` stays byte-identical to earlier releases.

For `expression` / `both` modes the per-cell gene panel is reduced to a shared
set of principal components before the k-hop aggregation (default
`--pca-components 50`). The basis is fit once on the pooled cohort with
`IncrementalPCA` and applied identically to every sample, which denoises the
sparse panel, shrinks the encoder input, and keeps niches comparable across
samples. `--disable-pca` feeds every gene in. PCA only affects the encoder
input — the interpretable `expr_` columns are kept for `niche-profile` markers.
Cached checkpoints are tagged with the PCA setting (e.g.
`slide-graphs-gex-pca50.joblib`) so toggling PCA never reuses a stale cache.

Key options:
- `--clusters` (KMeans k; omit for an automatic Leiden sweep)
- `--k-hops`, `--max-edge-len-um`, `--soft` (probability instead of argmax composition)
- `--epochs` (upper bound on DGI training epochs — early stopping is always active; `--patience`, `--min-delta`, `--min-epochs` control when it triggers)
- `--amp` (CUDA automatic mixed precision for DGI training — faster, lower GPU memory; off by default; no effect on CPU/MPS)
- `--batch-correct` (`none` / `center` / `harmony` cross-sample correction of the embeddings — `harmony` needs the optional `harmonypy` extra; use a **technical** unit such as sample/run as the batch, never a biological condition)
- `--regions` (merge cells into annotation-level regions — needs the `geopandas` / `shapely` extra)
- `--pca-components N` / `--disable-pca` (PCA of expression features)
- `--overwrite` (delete cached checkpoints and recompute)

`--expression` is a deprecated alias for `--mode both`.

### Naming niches

`sptxinsight niche-profile` turns bare niche ids into interpretable profiles —
dominant cell types per niche plus, for gene-mode runs, the top enriched marker
genes — and reports the agreement between cell-type and gene niches when both
families exist:

```bash
sptxinsight niche-profile -o ./results --top-types 5 --top-genes 10
sptxinsight niche-profile -o ./results --mode expression                          # gene niches
sptxinsight niche-profile -o ./results --mode both                               # hybrid niches
sptxinsight niche-profile -o ./results --agreement   # always emit agreement CSV
```

Writes `niche-profile-composition.csv` (per-niche cell-type fractions; the
expression and `both` modes append a `-gex` / `-hybrid` suffix) and, when `expr_`
columns are present, `niche-profile-markers.csv`. When both cell-type and
gene-expression niches exist, also writes `niche-agreement.csv` with the
**normalized mutual information plus cross-tab** showing where the two
definitions of "niche" diverge.

### Niches as an H-Plot axis

Once niches exist, the experimental `sptxinsight hplot --base-by niche …`
command can use a niche as the **base** region or the **target** quantity.
The y-value is then the per-layer **fraction of cells belonging to that
niche**:

```bash
SPTXINSIGHT_EXPERIMENTAL=1 sptxinsight hplot -o ./results \
  --base-type tumor --base-by celltype \
  --target-type 7 --target-by niche                 # fraction of cells in niche_7

SPTXINSIGHT_EXPERIMENTAL=1 sptxinsight hplot -o ./results \
  --base-type tumor --base-by celltype \
  --target-type 3 --target-by nichegex              # fraction of cells in gexniche_3
```

`--base-by` / `--target-by` accept `celltype` (default), `gene`, a niche family
(`niche` = cell-type, `nichegex` = gene expression, `nichehybrid` = fused),
`cci` (ligand-receptor columns from `sptxinsight cci`), or `aggregate`
(`object_<name>_prob_<name>` columns from `sptxinsight agg`). When both axes
are niche families they must match. `--base-gene-threshold` applies only to
`--base-by gene`. Niche ids may be given as `7` or `niche_7` / `gexniche_7`.

## Annotation inputs (`sptxinsight annotate`)

`annotate` (KurtoRank extra) accepts either:

- an exact Xenium directory with files like `cell_by_feature_matrix.h5` and
  `cells.csv.gz`
- or AnnData inputs (`.h5ad`, `.zarr`, or an `sptx-list://` manifest)

It does **not** auto-append `/outs`. If your Xenium data live in `sample/outs/`,
pass `-i sample/outs` explicitly.

```bash
pip install -e '.[kurtorank]'
sptxinsight annotate \
  -i ./sample_outs \
  --tissue-type breast \
  -o ./annotate_results
```

When `--markers-csv` is omitted, annotation uses Kurtorank's bundled default
panel (`markers-v6.csv`). `--include-immune` (default) adds shared `immune` /
`circulating` marker rows alongside the chosen `--tissue-type`;
`--no-include-immune` restricts annotation to tissue-only markers. `--normal-only`
excludes cancer markers from the default panel.

## MCP server

With the `mcp` extra installed:

```bash
pip install -e '.[mcp]'
sptxinsight-mcp                 # stdio (default — Claude Desktop, VS Code Copilot, Cursor, …)
sptxinsight-mcp --http 127.0.0.1:8766
sptxinsight-mcp --experimental --max-concurrent 1
```

Tools are derived from the live `sptxinsight` CLI schema at startup, so the
tool surface never drifts from the CLI. Long-running commands (`run`, `niche`)
return a `job_id`; poll `job_status` / `job_logs` / `cancel_job` /
`list_jobs`. Short commands (`export`, `niche-profile`, `verify`) run
synchronously. `--experimental` exposes `hplot` / `hplot-finalize` / `cci`;
`annotate` / `marker-*` are exposed automatically when the `kurtorank` extra
is installed.

Recommended `port` is **8766** (after WSInsight 8765).

## Outputs (default mode)

```
results/
  model-outputs-csv/<id>.csv       # center_x, center_y, prob_<type>, expr_<gene> ...
  graphs/<id>.h5                   # cached Delaunay graph (shared across niche modes)
  niche-outputs-csv/cells/<id>.csv # per-cell niche_<n> labels (--mode celltype)
  niche-gex-outputs-csv/cells/<id>.csv   # per-cell gexniche_<n> labels
  niche-hybrid-outputs-csv/cells/<id>.csv # per-cell hniche_<n> labels
  niche-profile-composition.csv    # per-niche cell-type fractions
  niche-profile-markers.csv        # per-niche marker genes (gene modes)
  niche-agreement.csv              # celltype-vs-gene cross-tab (when both exist)
  hplot-outputs.csv                # aggregated, gap-filled layer table
```

H-Plot distances: `layer` is the signed graph-hop index from the base-region
border; `distance_um` is the cumulative physical distance in microns derived
from Delaunay edge lengths. Per-cell H-Plot outputs also include explicit
hop columns (`hplot_layer`, `signed_distance_to_border_hops`); legacy
`signed_distance_to_border` is kept as a hop-distance alias.

## Documentation

The full reference (CLI, niches, niche-profile, experimental commands) is built
from `docs/` via Sphinx:

```bash
pip install -e '.[docs]'
cd docs && make html          # output in docs/_build/html
```

The rendered site is published to [Read the Docs](https://sptxinsight.readthedocs.io)
on every tagged release.

## License

Apache License, Version 2.0.
