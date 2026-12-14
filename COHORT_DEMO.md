# From tissue to multimodal cohorts

This is a **separate demo**. The original IMC notebook and its supporting files
are unchanged.

## Run

From the repository directory, with the existing virtual environment active:

```sh
python -m pip install -r requirements-cohort.txt
python download_cohort.py
marimo edit cohort_browser_notebook.py
```

The downloader transfers about 22 MB in total and retains about 10 MB of
metadata and partial cell tables, not the large whole-slide images. Downloads require no account. They are cached in the
ignored `cohort-data/` directory and are not committed to this repository.

## Awkward is the analysis engine

The notebook builds a single real nested array:

```text
patients → variable specimens → variable focal cells → variable neighbours
```

Every loaded cell in each selected preview becomes a focal cell. SciPy performs
one radius search independently per specimen. Awkward constructs typed neighbour
records using `ak.zip` / `ak.unflatten`, assembles the patient/specimen hierarchy,
and performs the analysis without padding or flattening tissue boundaries.

Choose tissues, a radius interpreted in each source's units, CD3e/CD68 or
total transcript counts, a raw-value threshold, and the
comparison statistic. Nested boolean filtering selects marker-high neighbours;
`ak.num`, `ak.min`, and `ak.mean` calculate, for every focal cell:

- neighbour count and marker-high neighbour count;
- fraction of neighbours above the threshold;
- mean neighbour marker intensity;
- nearest marker-high neighbour distance.

Further Awkward reductions produce specimen summaries, then equally weighted
specimen means per patient. A box plot compares focal-cell distributions across
tissues, with specimen and patient tables underneath. Only final reports are
flattened for display; record IDs and hierarchy are preserved throughout.

Empty neighbourhoods have count zero and missing fractions, marker means, and
nearest distances. Means omit missing values, not zero counts. Empty specimens
retain their IDs and missing means. Patients average available specimen means;
cells are never treated as independent patients. The real default previews cover
three patient groups with 1, 1, and 2 specimens; the Xenium patient summary averages
the two serial sections equally. Weighting is also checked with hand-calculated fixtures.

The single-cell tissue inspector reads neighbour records from this same computed
cohort, using the shared radius. It does not calculate a separate analysis.

**Interpretation:** marker-high is an illustrative numerical filter, not a
cell-type assignment. Raw intensities are not cross-tissue calibrated, and
spatially biased previews are unsuitable for biological cohort inference. These
comparisons demonstrate nested computation, not statistically independent
replicates or treatment-response conclusions.

## Layer 1: cohort and specimen browser

Choose an HTAN atlas, participant, and assayed specimen. An assay availability
heatmap, source metadata table, nested Awkward representation, and per-file links
show participant → specimen → assay/file relationships. Parent and originating
biospecimen IDs are retained: sections and derivatives must not be counted as
independent biopsies. No modality is inferred to exist merely because another
specimen from the same participant has it.

The browser uses **HTAN Phase 1 release 7**, as redistributed in the public
[versioned Parquet snapshot](https://huggingface.co/datasets/seandavis/htan/tree/r7)
from `isb-cgc-bq.HTAN_versioned`. It checks each table against the SHA-256 in the
snapshot manifest. Tables: `biospecimen`, `id_provenance`,
`imaging_level2_metadata`, and `imaging_level4_metadata`.

Only files with one explicit participant ID and one explicit assayed-specimen ID
are included in the hierarchy; records without those links and pooled/ambiguous
links are omitted. File IDs are deduplicated. Grey heatmap cells mean **no file
registered in this snapshot**, not necessarily that an assay was never performed.
Assay families follow HTAN component names with processing levels removed.
Clinical diagnoses and clinical outcome predictions are not inferred.

## Layer 2: matched tissue previews

Two public **Orion CRC** cell tables have exact filename matches in the HTAN
lineage table:

| Orion sample | Participant | Assayed specimen | Registered cell table |
|---|---|---|---|
| CRC01 | HTA7_926 | HTA7_926_8 | HTA7_926_1015 / syn51613759 |
| CRC02 | HTA7_927 | HTA7_927_9 | HTA7_927_1016 / syn51613760 |

Choose `HTAN HMS` and one of these participants/specimens for a working tissue
view. Other specimens retain their genuine metadata view and explicitly report
that no cell-table preview is available.

Each preview contains the first complete CSV rows within the first **1 MiB** of
the source object (approximately 2,100 cells). This is a deliberately bounded,
spatially biased preview, **not a whole tissue or a random sample**. Neighbourhoods
are truncated by which cells were loaded; use them to explore the representation,
not estimate whole-tissue biological statistics.

Search cell IDs, choose a protein/morphology colour, change the radius, and
zoom/pan/hover. Cell centroids, protein intensities, and morphology are directly
measured in the same cell table. Awkward neighbour records preserve cell IDs,
distances, CD3e/CD68 intensities, and area. Source centroid units are retained;
physical calibration is not assumed. Intensity values are not cell-type labels.
No RNA detections or polygon vertices are fabricated, and cross-assay cells are
not assumed to match.

## Sources and attribution

- [HTAN portal](https://data.humantumoratlas.org/explore) and
  [data access documentation](https://docs.humantumoratlas.org/data_access/portal/).
- [Metadata snapshot and provenance](https://huggingface.co/datasets/seandavis/htan).
- Lin et al., *High-plex immunofluorescence imaging and traditional histology of
  the same tissue section for discovering image-based biomarkers*:
  [publication/data availability](https://pmc.ncbi.nlm.nih.gov/articles/mid/NIHMS1912215/).
- [Orion CRC repository and anonymous data access instructions](https://github.com/labsyspharm/orion-crc/blob/main/datarelease-README.md).
- [Lu Luque](https://www.lmluque.com/): demo suggestions and guidance.

Dataset and snapshot terms remain those of their respective sources. The
repository distributes demo code and download instructions, not the datasets.

## Real multi-specimen patient (current default)

The comparison now includes two **real Xenium serial sections** from the same
FFPE breast-cancer block in Janesick et al., Sample #1. Their shared origin and
serial-section replication are described in the
[primary study](https://www.nature.com/articles/s41467-023-43458-x), particularly
Figure 2 and the tissue-sectioning methods. They are not independent biopsies,
separate patients, or artificially split pieces of one downloaded cell table.

| Patient grouping | Assayed specimens | Loaded preview cells |
|---|---|---|
| HTA7_926 (HTAN) | CRC01 / HTA7_926_8 | 2,084 |
| HTA7_927 (HTAN) | CRC02 / HTA7_927_9 | 2,099 |
| Janesick2023-Sample1 (source-qualified demo ID) | Xenium Rep1 and Rep2 | 13,147 and 13,136 |

The three patient groups have **[1, 1, 2] specimens**. Each specimen has its own
naturally different number of measured cells, and each focal cell has a variable
number of spatial neighbours. The source-qualified Xenium ID groups a published
single-patient tissue block; it is not an HTAN identifier. No cross-study patient
identity is inferred. The HTAN metadata browser remains separate, while the tissue
inspector can select any of these four previews directly.

Run `python download_cohort.py` again to add the new files to an existing cache.
The downloader retrieves the two official 10x cell-summary files (about 14 MB
compressed in total), validates pinned SHA-256 checksums, and retains complete
rows within the first 1 MiB of each decompressed CSV. It does not fetch images,
transcript molecule tables, gene matrices, or raw sequencing data. The retained
previews remain spatially biased and incomplete.

Xenium contributes measured **total transcript counts**, cell area, nuclear area,
and centroids. It does not provide CD3e/CD68 protein measurements in these files.
The optional protein/RNA fields remain missing where unmeasured, including
marker-high counts and fractions. Missing modalities are never represented as
zero signal. `transcript_counts` is a total RNA-detection summary, not expression
of a particular gene or a cell-type label.

**Units:** Xenium centroids are in micrometres; Orion retains source centroid
units. The numeric radius is interpreted in each source's own units, and plots
separate platforms into panels. Do not compare cross-platform neighbourhood counts
as if the radii covered the same physical area. Patient summaries never combine
these platforms within one patient. The example demonstrates nested representations,
not a calibrated cross-platform biological comparison.

The initial Orion previews and all original-demo files are retained.

## Expandable real hierarchy

The diagram starts with the real patient groups. Click **+** to expand a patient
into specimens, a specimen into focal cells, and a focal cell into its individual
neighbour records. Click **−** to collapse a branch, or use **Collapse all**.

All loaded focal cells and neighbours are reachable, **10 at a time**, with
Next/Previous controls for each branch. Search matches focal-cell IDs inside
expanded specimens; it does not alter the cohort analysis. Pagination limits
rendering only, not the records included in statistics or counts. Stable node IDs
include specimen/focal-cell scope, so the same numeric cell ID in different
specimens cannot become the same node.

Patient nodes show specimen, focal-cell, and neighbour-membership totals;
specimens show full cell/membership totals; focal cells show exact neighbour-list
lengths; individual neighbours show their real cell ID and distance. Empty lists
remain visible as zero-neighbour focal cells. Membership totals can count a cell
several times when it neighbours several focal cells.

Click **any focal cell or individual neighbour** to select and highlight that
exact measured cell in the tissue view below. Clicking a neighbour makes it the
focal cell of its own neighbourhood. The tissue plot recentres around the chosen
cell while retaining zoom/pan controls. Changing pages leaves the highlighted cell
unchanged. Expanding a patient/specimen selects its first loaded cell.

Selection also works in reverse: click a cell, neighbour, or focal marker in the
tissue plot to expand its patient → specimen → focal-cell branch and open the
page containing it. The selected cell is enlarged and highlighted in pink in the
hierarchy. It remains visible even when the current focal-cell search would
exclude it. Source cell IDs are scoped to their specimen, including when specimens
reuse the same numeric IDs.

The original `spatial_biology_notebook.py` now includes a link to this notebook and
local launch instructions; its original data, figures, and analysis are unchanged.
The diagram scrolls horizontally on narrow screens rather than compressing labels.
Expansion and linked selection require the live marimo app, not exported HTML.
