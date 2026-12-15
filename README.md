# Awkward Array for Biology — OS4LS demo

Explore irregular tumour-cell neighbourhoods without zero-padding, using
Awkward Array, AnnData, and real breast-cancer imaging mass cytometry data.

## Try it locally

Use Python 3.12 or 3.13:

```sh
git clone https://github.com/ianna/awkward-os4ls-demo.git
cd awkward-os4ls-demo
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python download_imc.py
marimo edit spatial_biology_notebook.py
```

The notebook opens with why variable-length biological relationships fit Awkward
Array, then runs visible, reactive examples of `ak.zip` / `ak.unflatten`, array
types, `ak.num`, nested filtering, `ak.min`, and `ak.combinations` on real cell
neighbourhoods.

The notebook includes:

- Searchable tumour-cell selectors for two neighbourhoods and an immune-pair view.
- A live radius slider, cell-type legends, hover details, zoom, pan, and reset.
- T-cell counts, nearest-T-cell distances, and T-cell–macrophage pairs.
- A conceptual patient → biopsy → cell hierarchy.
- Standard AnnData Zarr round-trip verification and PNG/SVG exports.

Drag a rectangle or scroll to zoom. Use the toolbar to pan, double-click to reset,
and click legend entries to hide/show groups. Radius changes preserve zoom;
choosing another focal cell recentres the relevant view.

## Data and interpretation

`download_imc.py` retrieves the public Squidpy IMC subset from Jackson et al.,
[*The single-cell pathology landscape of breast cancer*](https://www.nature.com/articles/s41586-019-1876-x):
4,668 cells × 34 markers. It verifies the SHA-256 published in the
[Squidpy registry](https://github.com/scverse/squidpy/blob/main/src/squidpy/datasets/datasets.yaml).
The data are downloaded separately and are not included in this repository.

Original `cell type` annotations are retained. The analysis groups labels
containing `tumor` as `Tumour` and standardises `macrophages` to `Macrophages`.
The file has no sample/patient ID column; `imc-example-field` is a locally assigned
coordinate-field identifier, not patient metadata. Physical calibration is
unverified: radii use native dataset units, not micrometres. Results describe
spatial relationships and do not establish immune activity or treatment response.
Figure 3 is conceptual and does not represent a patient cohort in this file.

## Standalone scope

This repository uses public PyPI packages, with no private repositories or wheels.
It demonstrates standard AnnData Zarr storage with eager reads. Experimental
aligned Awkward storage and partial ragged reads are not included.

For the small synthetic command-line example:

```sh
python spatial_biology_demo.py
python -m unittest -v test_spatial_biology_demo
```

Existing output directories are preserved by choosing a new numbered directory.
The padding comparison counts unused slots; it does not claim measured speedups.

## Authors

Ianna Osborne and Tai Sakuma · OS4LS Track 1

## Acknowledgements

Thank you to [Lu Luque](https://www.lmluque.com/) for her demo suggestions and
guidance. Learn more about her work in computational cancer biology and
immuno-oncology on her [research and resources page](https://www.lmluque.com/resources.html).

Demo code is distributed under the MIT license. Third-party packages and the
external dataset retain their own licenses and terms.

## Separate cohort browser demo

The original IMC demo remains intact. A second notebook explores real HTAN
participant → specimen → assay metadata and matched Orion CRC tissue previews.
Awkward builds patients → specimens → focal cells → neighbours and computes
cell-, specimen-, and patient-level neighbourhood comparisons:

```sh
python -m pip install -r requirements-cohort.txt
python download_cohort.py
marimo edit cohort_browser_notebook.py
```

See [COHORT_DEMO.md](COHORT_DEMO.md) for the two layers, provenance, exact HTAN
links, download scope, and the limitations of partial tissue previews.

The cohort downloader now adds two real Xenium serial sections from the same
published breast-cancer tissue block. Default patient specimen counts are
**[1, 1, 2]**, with different measured cell counts per section and ragged neighbours.
Rerun `python download_cohort.py` to update an existing cache. RNA and protein
modalities remain explicit; platform plots are separate because coordinate units
and signals differ. Details and source evidence are in [COHORT_DEMO.md](COHORT_DEMO.md).

The cohort notebook opens with a live Awkward walkthrough: inspect list lengths,
filter nested neighbours with missing measurements, and reduce cell counts into
specimen and equally weighted patient summaries. Examples update with the tissue
selection, radius, and threshold.

The cohort hierarchy is expandable down to individual neighbour records, with
per-branch paging, focal-cell ID search, and two-way tissue selection. Clicking a
tissue cell expands its hierarchy branch, opens the correct page, and highlights
the cell there. The
original notebook includes a link to this separate demo.
