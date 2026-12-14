import marimo

__generated_with = "0.26.1"
app = marimo.App(width="full")


@app.cell
def _():
    import marimo as mo
    import awkward as ak
    from cohort_browser import (DATA, load_metadata, nested_participant,
                                availability_plot, load_preview, tissue_plot,
                                build_neighbourhood_cohort, analyse_cohort,
                                specimen_statistics, cohort_comparison_plot)

    return (
        DATA,
        ak,
        analyse_cohort,
        availability_plot,
        build_neighbourhood_cohort,
        cohort_comparison_plot,
        load_metadata,
        load_preview,
        mo,
        nested_participant,
        specimen_statistics,
        tissue_plot,
    )


@app.cell
def _(mo):
    mo.md("""
    # From tissue to multimodal cohorts

    A separate two-layer demo using **real HTAN release-7 lineage metadata** and
    matched **Orion colorectal cancer cell-table previews**. The original
    `spatial_biology_notebook.py` is unchanged.

    **Layer 1:** participant → assayed specimen → registered assays/files.
    **Layer 2:** patients → specimens → all loaded focal cells → ragged neighbours.
    Awkward filters neighbours and reduces statistics within cells, specimens,
    and patients. Pandas is used for source metadata and display tables only.
    Cross-assay links are specimen-level; this browser does not infer matching cells.

    Sources: [HTAN](https://data.humantumoratlas.org/explore),
    [versioned metadata snapshot](https://huggingface.co/datasets/seandavis/htan/tree/r7),
    [Orion data access](https://github.com/labsyspharm/orion-crc/blob/main/datarelease-README.md).
    Thanks to [Lu Luque](https://www.lmluque.com/) for demo suggestions and guidance.
    """)


@app.cell
def _(DATA, mo):
    mo.stop(not (DATA/'previews.json').exists(), mo.md('''Download the cohort metadata and bounded previews once:

    ```sh
    python -m pip install -r requirements-cohort.txt
    python download_cohort.py
    ```
    Then rerun this cell. No credentials are required for these downloads.
    '''))
    ready = True
    return (ready,)


@app.cell
def _(load_metadata, mo, ready):
    mo.stop(not ready)
    files, specimens, previews = load_metadata()
    return files, previews


@app.cell
def _(mo, previews):
    comparison_tissues = mo.ui.multiselect([p['label'] for p in previews],
        value=[p['label'] for p in previews],label="Tissue previews to compare")
    cohort_radius = mo.ui.slider(10,250,step=10,value=50,show_value=True,
        label="Shared neighbourhood radius (source centroid units)",debounce=False)
    cohort_marker = mo.ui.dropdown(['CD3e','CD68'],value='CD3e',label="Neighbour protein")
    cohort_threshold = mo.ui.slider(0,5000,step=100,value=500,show_value=True,
        label="Marker-high threshold (raw intensity, illustrative)",debounce=False)
    comparison_metric = mo.ui.dropdown(['n_neighbours','n_marker_high',
        'fraction_marker_high','mean_neighbour_marker','nearest_marker_high'],
        value='n_neighbours',label="Cell statistic to compare")
    mo.vstack([mo.md("""## Awkward cohort analysis · compare loaded tissues

    All loaded cells become focal cells. A shared radius and raw-intensity threshold
    apply to every selected preview. Marker-high is an illustrative intensity filter,
    **not a T-cell/macrophage annotation**. Intensities are not calibrated across tissues.
    These first-row previews are spatially biased and truncate neighbourhoods:
    comparisons demonstrate nested analysis, not biological cohort conclusions.
    """),comparison_tissues,mo.hstack([cohort_radius,cohort_marker,cohort_threshold]),comparison_metric])
    return (
        cohort_marker,
        cohort_radius,
        cohort_threshold,
        comparison_metric,
        comparison_tissues,
    )


@app.cell
def _(load_preview, previews):
    measured_tissues = {p['label']:(p,load_preview(p)) for p in previews}
    return (measured_tissues,)


@app.cell
def _(
    build_neighbourhood_cohort,
    cohort_radius,
    comparison_tissues,
    measured_tissues,
    mo,
):
    mo.stop(not comparison_tissues.value,mo.md('Select at least one tissue preview.'))
    neighbourhood_cohort = build_neighbourhood_cohort(
        [measured_tissues[label] for label in comparison_tissues.value],cohort_radius.value)
    return (neighbourhood_cohort,)


@app.cell
def _(analyse_cohort, cohort_marker, cohort_threshold, neighbourhood_cohort):
    analysed_cohort = analyse_cohort(neighbourhood_cohort,cohort_marker.value,cohort_threshold.value)
    return (analysed_cohort,)


@app.cell
def _(
    ak,
    analysed_cohort,
    cohort_comparison_plot,
    comparison_metric,
    mo,
    specimen_statistics,
):
    specimen_report = specimen_statistics(analysed_cohort)
    patient_report = ak.with_field(analysed_cohort.statistics,analysed_cohort.patient_id,'patient_id')
    mo.vstack([
        mo.md(f'**Actual nested array:** `{ak.type(analysed_cohort)}`\n\n'
              f'**{len(analysed_cohort)} patients · '
              f'{int(ak.sum(ak.num(analysed_cohort.specimens,axis=1)))} specimens · '
              f'{int(ak.sum(ak.num(analysed_cohort.specimens.focal_cells,axis=2))):,} focal cells**. '
              'No padding or cross-specimen neighbours. Cell IDs are scoped to their specimen.'),
        mo.ui.plotly(cohort_comparison_plot(analysed_cohort,comparison_metric.value)),
        mo.md('### Specimen statistics\nMeans first reduce neighbours within each focal cell, '
              'then focal cells within each specimen. Empty neighbourhoods count as zero neighbours; '
              'their marker means/fractions and nearest distances remain missing.'),
        mo.ui.table(ak.to_dataframe(specimen_report).reset_index(drop=True),selection=None),
        mo.md('### Patient statistics\nEach specimen receives equal weight within its patient; '
              'cells are not treated as independent patients. The two public previews currently '
              'cover one specimen per patient, so these patient summaries equal their specimen summaries.'),
        mo.ui.table(ak.to_dataframe(patient_report).reset_index(drop=True),selection=None),
        mo.accordion({'Awkward operations driving the analysis':mo.md("""```python
    neighbours = cohort.specimens.focal_cells.neighbours
    high = neighbours[neighbours[marker] >= threshold]
    count = ak.num(neighbours, axis=-1)       # neighbours -> focal cells
    nearest = ak.min(high.distance, axis=-1, mask_identity=True)
    cell_mean = ak.mean(neighbours[marker], axis=-1, mask_identity=True)
    specimen_mean = ak.mean(cell_mean, axis=-1, mask_identity=True)
    patient_mean = ak.mean(specimen_mean, axis=-1, mask_identity=True)
    ```
    Only final reports are flattened for plotting. Missing values and nested boundaries
    remain intact throughout filtering and reductions.
    """)}),
    ])


@app.cell
def _(files, mo):
    centres = sorted(files.HTAN_Center.dropna().unique())
    atlas = mo.ui.dropdown(centres, value='HTAN HMS', searchable=True, label='Atlas / centre')
    mo.vstack([mo.md('## Layer 1 · Cohort browser'), atlas])
    return (atlas,)


@app.cell
def _(atlas, files, mo, previews):
    atlas_files = files[files.HTAN_Center == atlas.value]
    _participants = sorted(atlas_files.participant_id.unique())
    _preferred = next((p['participant_id'] for p in previews if p['participant_id'] in _participants),_participants[0])
    participant = mo.ui.dropdown(_participants,value=_preferred,searchable=True,label='Participant ID')
    mo.vstack([mo.md(f'**{len(_participants)} participants · {atlas_files.specimen_id.nunique()} assayed specimens · '
                      f'{atlas_files.HTAN_Data_File_ID.nunique():,} distinct files** in this atlas. '
                      'Counts cover records with explicit participant and assayed-specimen links. '
                      'Specimens include sections and derivatives; they are not all independent biopsies.'),participant])
    return atlas_files, participant


@app.cell
def _(ak, atlas_files, availability_plot, mo, nested_participant, participant):
    participant_files = atlas_files[atlas_files.participant_id == participant.value]
    hierarchy = nested_participant(atlas_files,participant.value)
    mo.vstack([
        mo.md(f'### {participant.value}\n\n**Awkward hierarchy:** `{ak.type(hierarchy)}`\n\n'
              'Green: at least one registered file. Grey: no registered file in this snapshot; '
              'it does not establish that an assay was never performed.'),
        mo.ui.plotly(availability_plot(participant_files)),
        mo.ui.table(participant_files[['specimen_id','HTAN_Parent_ID','Site_of_Resection_or_Biopsy',
                     'Acquisition_Method_Type','Timepoint_Label']].drop_duplicates(),selection=None),
        mo.accordion({'Nested participant / specimens / assays / file IDs':mo.json(ak.to_list(hierarchy))}),
    ])
    return (participant_files,)


@app.cell
def _(mo, participant_files, previews):
    _ids = sorted(participant_files.specimen_id.unique())
    _default = next((p['specimen_id'] for p in previews if p['specimen_id'] in _ids), _ids[0])
    specimen = mo.ui.dropdown(_ids,value=_default,searchable=True,label='Assayed specimen ID')
    specimen
    return (specimen,)


@app.cell
def _(mo, participant_files, specimen):
    specimen_files = participant_files[participant_files.specimen_id == specimen.value].copy()
    specimen_files['download_metadata'] = specimen_files.entityId.map(lambda s:f'https://www.synapse.org/Synapse:{s}')
    mo.vstack([mo.md('### Registered assays and files\n\nFiles are grouped at specimen resolution. '
                       'Related sections and assays can measure different cells. '
                       'RNA molecules and cell-boundary polygons are not supplied in this preview.'),
               mo.ui.table(specimen_files[['assay','Component','HTAN_Data_File_ID','Filename',
                            'HTAN_Originating_Biospecimen_ID','Biospecimen_Path','download_metadata']],selection=None)])


@app.cell
def _(mo, previews, specimen):
    preview_info = next((p for p in previews if p['specimen_id'] == specimen.value),None)
    mo.md('## Layer 2 · Matched tissue detail\n\n'+(
        f"Verified mapping: **{preview_info['participant_id']} → {preview_info['specimen_id']} → "
        f"{preview_info['file_id']}** ([source cell table]({preview_info['url']})).\n\n"
        '**Partial preview:** first complete CSV rows within the first 1 MiB. '
        'This is spatially biased, not a random sample or a complete tissue. '
        'Neighbour counts include loaded cells only; preview edges truncate neighbourhoods. '
        'No cell types are inferred from marker intensities.'
        if preview_info else 'No cell-table preview is bundled for this specimen. '
        'Its real assay metadata remain available above. To try the detail layer, '
        'choose HTAN HMS → HTA7_926 → HTA7_926_8, or participant HTA7_927.'))
    return (preview_info,)


@app.cell
def _(cohort_radius, comparison_tissues, load_preview, mo, preview_info):
    mo.stop(preview_info is None)
    mo.stop(preview_info['label'] not in comparison_tissues.value,
            mo.md('Select this tissue in the comparison above to inspect its nested records.'))
    cells = load_preview(preview_info)
    _ids = [str(v) for v in cells.CellID]
    focal_cell = mo.ui.dropdown(_ids,value=_ids[len(_ids)//2],searchable=True,label='Focal cell ID')
    marker = mo.ui.dropdown(['CD3e','CD68','Pan-CK','CD45','Area','Eccentricity'],value='CD3e',label='Protein / morphology colour')
    mo.vstack([mo.md(f'**{len(cells):,} measured cells loaded.** Protein intensities and morphology are measured '
                      'on these cells. Coordinates retain source centroid units; no micrometre calibration is assumed. '
                      'Drag/scroll to zoom, pan with the toolbar, double-click to reset.'),
               mo.hstack([focal_cell,marker]),
               mo.md(f'Shared cohort radius: **{cohort_radius.value}**. Change it in the cohort controls above.')])
    return cells, focal_cell, marker


@app.cell
def _(
    ak,
    analysed_cohort,
    cells,
    cohort_radius,
    focal_cell,
    marker,
    mo,
    preview_info,
    tissue_plot,
):
    _patient = analysed_cohort[analysed_cohort.patient_id == preview_info['participant_id']][0]
    _specimen = _patient.specimens[_patient.specimens.specimen_id == preview_info['specimen_id']][0]
    _focal = _specimen.focal_cells[_specimen.focal_cells.cell_id == int(focal_cell.value)][0]
    detail_figure,neighbours=tissue_plot(cells,int(focal_cell.value),cohort_radius.value,marker.value,
                                        cohort_neighbours=_focal.neighbours)
    mo.vstack([mo.ui.plotly(detail_figure,config={'scrollZoom':True,'displaylogo':False}),
               mo.md(f'**Ragged neighbourhood:** `{ak.type(neighbours)}` · '
                     f'{int(ak.num(neighbours)[0])} loaded neighbours. '
                     'Each record retains cell ID, distance, CD3e, CD68, and cell area.'),
               mo.ui.table(ak.to_dataframe(neighbours).reset_index(drop=True),selection=None)])


if __name__ == "__main__":
    app.run()
