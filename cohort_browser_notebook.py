import marimo

__generated_with = "0.26.1"
app = marimo.App(width="full")


@app.cell
def _():
    import marimo as mo
    import awkward as ak
    from cohort_browser import (DATA, load_metadata, nested_participant,
                                availability_plot, load_preview, tissue_plot)

    return (
        DATA,
        ak,
        availability_plot,
        load_metadata,
        load_preview,
        mo,
        nested_participant,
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
    **Layer 2:** measured proteins and morphology → ragged spatial neighbours.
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


@app.cell
def _(load_metadata):
    files, specimens, previews = load_metadata()
    return files, previews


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
def _(load_preview, mo, preview_info):
    mo.stop(preview_info is None)
    cells = load_preview(preview_info)
    _ids = [str(v) for v in cells.CellID]
    focal_cell = mo.ui.dropdown(_ids,value=_ids[len(_ids)//2],searchable=True,label='Focal cell ID')
    marker = mo.ui.dropdown(['CD3e','CD68','Pan-CK','CD45','Area','Eccentricity'],value='CD3e',label='Protein / morphology colour')
    radius = mo.ui.slider(10,250,step=10,value=50,show_value=True,label='Radius (source centroid units)',debounce=False)
    mo.vstack([mo.md(f'**{len(cells):,} measured cells loaded.** Protein intensities and morphology are measured '
                      'on these cells. Coordinates retain source centroid units; no micrometre calibration is assumed. '
                      'Drag/scroll to zoom, pan with the toolbar, double-click to reset.'),
               mo.hstack([focal_cell,marker,radius])])
    return cells, focal_cell, marker, radius


@app.cell
def _(ak, cells, focal_cell, marker, mo, radius, tissue_plot):
    detail_figure,neighbours=tissue_plot(cells,int(focal_cell.value),radius.value,marker.value)
    mo.vstack([mo.ui.plotly(detail_figure,config={'scrollZoom':True,'displaylogo':False}),
               mo.md(f'**Ragged neighbourhood:** `{ak.type(neighbours)}` · '
                     f'{int(ak.num(neighbours)[0])} loaded neighbours. '
                     'Each record retains cell ID, distance, CD3e, CD68, and cell area.'),
               mo.ui.table(ak.to_dataframe(neighbours).reset_index(drop=True),selection=None)])


if __name__ == "__main__":
    app.run()
