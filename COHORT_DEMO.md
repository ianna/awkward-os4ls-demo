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

The downloader fetches about 8 MB of metadata and partial cell tables, not the
large whole-slide images. Downloads require no account. They are cached in the
ignored `cohort-data/` directory and are not committed to this repository.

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
