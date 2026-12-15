import marimo

__generated_with = "0.26.1"
app = marimo.App(width="full")


@app.cell(hide_code=True)
def _():
    import marimo as mo
    import awkward as ak
    from cohort_hierarchy import (hierarchy_figure, resolve_hierarchy_selection,
                                  reveal_tissue_cell,
        resolve_tissue_selection,
        initial_hierarchy_state, apply_hierarchy_action,
                                  reveal_tissue_cell, resolve_tissue_selection)
    from cohort_browser import (DATA, load_metadata, nested_participant,
                                availability_plot, load_preview, tissue_plot,
                                build_neighbourhood_cohort, analyse_cohort,
                                specimen_statistics, cohort_comparison_plot)

    return (
        DATA,
        ak,
        analyse_cohort,
        apply_hierarchy_action,
        availability_plot,
        build_neighbourhood_cohort,
        cohort_comparison_plot,
        hierarchy_figure,
        initial_hierarchy_state,
        load_metadata,
        load_preview,
        mo,
        nested_participant,
        resolve_hierarchy_selection,
        resolve_tissue_selection,
        reveal_tissue_cell,
        specimen_statistics,
        tissue_plot,
    )


@app.cell(hide_code=True)
def _(mo):
    mo.md("""
    # Awkward Array: from tissue to multimodal cohorts

    A cohort is naturally nested: **patients → specimens → focal cells → neighbours**.
    Patients contribute different numbers of specimens, specimens contain different
    numbers of measured cells, and every cell has its own variable-length neighbour
    list. A single rectangular array would need padding or lose those boundaries.
    [Awkward Array](https://awkward-array.org/) keeps the lists and named record
    fields together, so filtering and reductions can follow the biological levels.

    This demo makes that structure executable. Inspect real list lengths, filter
    neighbours by a measured signal, then reduce from neighbours to cells, specimens,
    and patients. Missing measurements remain missing; cells with no neighbours
    keep an empty list. The hierarchy and tissue plots browse the same nested
    records used by the analysis. SciPy finds spatial neighbours; Awkward builds,
    filters, and reduces the resulting relationships without padding.

    **Data and scope.** A separate two-layer demo using **real HTAN release-7 lineage metadata** and
    matched **Orion colorectal cancer cell-table previews**, plus two real Xenium
    serial sections from Janesick et al. Sample #1 (one patient/tissue block). The original
    `spatial_biology_notebook.py` is unchanged.

    **Layer 1:** participant → assayed specimen → registered assays/files.
    **Layer 2:** patients → specimens → all loaded focal cells → ragged neighbours.
    Awkward filters neighbours and reduces statistics within cells, specimens,
    and patients. Pandas is used for source metadata and display tables only.
    The Xenium grouping uses a source-qualified demo ID, not an HTAN ID.
    These sections are separate assayed specimens, not independent biopsies.
    Cross-assay links are specimen-level; this browser does not infer matching cells.

    Sources: [HTAN](https://data.humantumoratlas.org/explore),
    [versioned metadata snapshot](https://huggingface.co/datasets/seandavis/htan/tree/r7),
    [Orion data access](https://github.com/labsyspharm/orion-crc/blob/main/datarelease-README.md),
    [serial-section evidence](https://www.nature.com/articles/s41467-023-43458-x).
    Thanks to [Lu Luque](https://www.lmluque.com/) for demo suggestions and guidance.
    """)


@app.cell(hide_code=True)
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


@app.cell(hide_code=True)
def _(load_metadata, mo, ready):
    mo.stop(not ready)
    files, specimens, previews = load_metadata()
    mo.stop(not {'Xenium-Rep1','Xenium-Rep2'}.issubset({p['label'] for p in previews}),
            mo.md('Run `python download_cohort.py` again to add the multi-specimen patient, then rerun this cell.'))
    return files, previews


@app.cell(hide_code=True)
def _(mo, previews):
    comparison_tissues = mo.ui.multiselect([p['label'] for p in previews],
        value=[p['label'] for p in previews],label="Tissue previews to compare")
    cohort_radius = mo.ui.slider(10,250,step=10,value=50,show_value=True,
        label="Radius in each source unit (see platform panels)",debounce=False)
    cohort_marker = mo.ui.dropdown(['CD3e','CD68','transcript_counts'],value='transcript_counts',label="Neighbour measurement")
    cohort_threshold = mo.ui.slider(0,5000,step=100,value=500,show_value=True,
        label="Measurement-high threshold (raw value, illustrative)",debounce=False)
    comparison_metric = mo.ui.dropdown(['n_neighbours','n_marker_high',
        'fraction_marker_high','mean_neighbour_marker','nearest_marker_high'],
        value='n_neighbours',label="Cell statistic to compare")
    mo.vstack([mo.md("""## Awkward cohort analysis · compare loaded tissues

    All loaded cells become focal cells. The same numeric radius applies in each source's own units: Orion uses source
    centroids; Xenium uses micrometres. Platforms are shown in separate panels;
    **their numeric radii and neighbourhood counts are not physically comparable**.
    Raw measurements are not cross-platform calibrated. CD3e/CD68 are available
    only in Orion, total transcript counts only in Xenium; unmeasured modalities
    stay missing rather than becoming zeros. Measurement-high is an illustrative
    filter, **not a cell-type annotation**.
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


@app.cell(hide_code=True)
def _(load_preview, previews):
    measured_tissues = {p['label']:(p,load_preview(p)) for p in previews}
    return (measured_tissues,)


@app.cell(hide_code=True)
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


@app.cell(hide_code=True)
def _(analyse_cohort, cohort_marker, cohort_threshold, neighbourhood_cohort):
    analysed_cohort = analyse_cohort(neighbourhood_cohort,cohort_marker.value,cohort_threshold.value)
    return (analysed_cohort,)


@app.cell(hide_code=True)
def _(mo):
    mo.md("""
    ## 1 · Inspect the variable lengths at each level

    Construction uses `ak.zip` for records and `ak.unflatten` for variable-length
    lists. `ak.num` counts a chosen list axis without flattening the hierarchy.
    Here axis 1 counts specimens per patient; axis 2 counts cells per specimen.
    The last axis of the neighbour array counts neighbours per focal cell.
    Change the tissue selection or radius above to update these results.
    """)


@app.cell
def _(ak, mo, neighbourhood_cohort):
    specimens_per_patient = ak.num(neighbourhood_cohort.specimens, axis=1)
    cells_per_specimen = ak.num(neighbourhood_cohort.specimens.focal_cells, axis=2)
    cohort_neighbour_lists = neighbourhood_cohort.specimens.focal_cells.neighbours
    neighbours_per_cell = ak.num(cohort_neighbour_lists, axis=-1)
    mo.vstack([
        mo.md(f"**Actual Awkward type:** `{ak.type(neighbourhood_cohort)}`"),
        mo.json({
            'patients': ak.to_list(neighbourhood_cohort.patient_id),
            'specimens per patient': ak.to_list(specimens_per_patient),
            'focal cells per specimen (grouped by patient)': ak.to_list(cells_per_specimen),
            'neighbours of first three cells per specimen': ak.to_list(neighbours_per_cell[:, :, :3]),
        }),
    ])
    return cohort_neighbour_lists, neighbours_per_cell


@app.cell(hide_code=True)
def _(mo):
    mo.md("""
    ## 2 · Filter inside every cell's neighbour list

    The following code applies the selected measurement and threshold to all
    neighbour lists at once. `ak.fill_none(..., False)` excludes unmeasured values
    from the filter without turning them into measured zeros. The patient,
    specimen, and focal-cell lists retain their positions, even when no neighbours
    pass. `ak.min` returns `None` for an empty passing list.
    These are illustrative measurement filters, not inferred cell types.
    """)


@app.cell
def _(ak, cohort_marker, cohort_neighbour_lists, cohort_threshold, mo):
    passing_neighbours = cohort_neighbour_lists[
        ak.fill_none(cohort_neighbour_lists[cohort_marker.value] >= cohort_threshold.value, False)
    ]
    nearest_passing = ak.min(passing_neighbours.distance, axis=-1, mask_identity=True)
    mo.json({
        'preview': 'first three focal cells per specimen; grouped by patient',
        'passing neighbour counts': ak.to_list(ak.num(passing_neighbours, axis=-1)[:, :, :3]),
        'nearest passing distance (source units)': ak.to_list(nearest_passing[:, :, :3]),
    })
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md("""
    ## 3 · Reduce one biological level at a time

    First average neighbour counts across focal cells within each specimen, then
    average those specimen means within each patient. Each specimen gets equal
    weight in its patient, rather than giving larger specimens more influence.
    The code keeps patient boundaries throughout; only the final display is a table.
    These counts describe bounded previews, not complete tissues. Numeric counts
    across platforms are not biological comparisons because spatial units differ.
    """)


@app.cell
def _(ak, mo, neighbours_per_cell, neighbourhood_cohort):
    specimen_mean_count = ak.mean(neighbours_per_cell, axis=-1, mask_identity=True)
    patient_mean_count = ak.mean(specimen_mean_count, axis=-1, mask_identity=True)
    mo.ui.table({
        'patient': ak.to_list(neighbourhood_cohort.patient_id),
        'specimen means': ak.to_list(specimen_mean_count),
        'equal-specimen patient mean': ak.to_list(patient_mean_count),
    }, selection=None)
    return


@app.cell(hide_code=True)
def _(initial_hierarchy_state, mo):
    get_hierarchy_state,set_hierarchy_state=mo.state(initial_hierarchy_state(),allow_self_loops=True)
    return get_hierarchy_state, set_hierarchy_state


@app.cell(hide_code=True)
def _(initial_hierarchy_state, mo, set_hierarchy_state):
    hierarchy_search=mo.ui.text(label="Search focal cell IDs inside expanded specimens",debounce=True)
    collapse_hierarchy=mo.ui.button(label="Collapse all",on_click=lambda _:set_hierarchy_state(initial_hierarchy_state()))
    mo.vstack([mo.md("""## Explore the real hierarchy

    Click **+** patient → specimen → focal cell to expand real branches; click **−**
    to collapse. Focal cells and individual neighbours are paged **10 at a time**;
    Next/Previous makes every loaded cell reachable. Search narrows focal IDs
    inside expanded specimens. Counts always cover the full loaded Awkward array.
    Click any focal cell or neighbour to highlight that exact cell in the tissue
    view below. A neighbour click makes it the focal cell for its own neighbourhood.
    Clicking any cell in the tissue plot also opens its hierarchy branch and page.
    A selected cell stays visible even if its ID does not match the current search.
    Repeated cell IDs remain scoped to their specimen. Totals count neighbour
    memberships; the same cell can belong to several lists.
    """),mo.hstack([hierarchy_search,collapse_hierarchy])])
    return (hierarchy_search,)


@app.cell(hide_code=True)
def _(
    analysed_cohort,
    get_hierarchy_state,
    hierarchy_figure,
    hierarchy_search,
    previews,
):
    hierarchy_plot,hierarchy_node_data=hierarchy_figure(
        analysed_cohort,previews,get_hierarchy_state(),hierarchy_search.value)
    return hierarchy_node_data, hierarchy_plot


@app.cell(hide_code=True)
def _(
    apply_hierarchy_action,
    hierarchy_node_data,
    hierarchy_plot,
    mo,
    resolve_hierarchy_selection,
    set_hierarchy_state,
):
    _nodes=hierarchy_node_data
    def _on_node_click(points):
        _target=resolve_hierarchy_selection(points,_nodes)
        if _target is not None:
            set_hierarchy_state(lambda previous:apply_hierarchy_action(previous,_target))
    hierarchy_chart=mo.ui.plotly(hierarchy_plot,config={'displayModeBar':False,'displaylogo':False,'responsive':False},
                               on_change=_on_node_click)
    mo.vstack([hierarchy_chart]).style({'overflow-x':'auto'})


@app.cell(hide_code=True)
def _(get_hierarchy_state, mo):
    hierarchy_target=get_hierarchy_state()['selected']
    mo.md((f"Highlighted **{hierarchy_target['preview_label']} / cell {hierarchy_target['cell_id']}**. "
           if hierarchy_target else 'Expand a branch and click a cell to highlight it. ')
          +'[Open the tissue view ↓](#layer-2-real-tissue-detail)')
    return (hierarchy_target,)


@app.cell(hide_code=True)
def _(hierarchy_target, mo, previews):
    _default = hierarchy_target['preview_label'] if hierarchy_target else 'Xenium-Rep1'
    detail_source = mo.ui.dropdown([p['label'] for p in previews],value=_default,
        searchable=True,label="Tissue preview to inspect (independent of HTAN metadata browser)")
    mo.vstack([mo.Html('<div id="cohort-tissue-view"></div>'),mo.md('## Layer 2 · Real tissue detail'),detail_source])
    return (detail_source,)


@app.cell(hide_code=True)
def _(detail_source, mo, previews):
    preview_info = next(p for p in previews if p['label'] == detail_source.value)
    _source_note = preview_info.get('grouping_note','Exact participant/specimen/file mapping from HTAN r7.')
    mo.md(f"**{preview_info['participant_id']} → {preview_info['specimen_id']}** "
          f"([source table]({preview_info['url']})).\n\n{_source_note}\n\n"
          f"Coordinate units: **{preview_info.get('coordinate_unit','source units')}**. "
          'First complete rows within the first 1 MiB of CSV. These are spatially biased '
          'partial previews; neighbourhoods include loaded cells only. '
          'RNA counts are not protein intensities, and missing modalities are not imputed.')
    return (preview_info,)


@app.cell(hide_code=True)
def _(
    cohort_radius,
    comparison_tissues,
    hierarchy_target,
    load_preview,
    mo,
    preview_info,
):
    mo.stop(preview_info is None)
    mo.stop(preview_info['label'] not in comparison_tissues.value,
            mo.md('Select this tissue in the comparison above to inspect its nested records.'))
    cells = load_preview(preview_info)
    _ids = [str(v) for v in cells.CellID]
    _clicked = str(hierarchy_target['cell_id']) if hierarchy_target and hierarchy_target['preview_label'] == preview_info['label'] else None
    _default_cell = _clicked if _clicked in _ids else _ids[len(_ids)//2]
    focal_cell = mo.ui.dropdown(_ids,value=_default_cell,searchable=True,label='Focal cell ID')
    _markers = [m for m in ['transcript_counts','CD3e','CD68','Pan-CK','CD45','Area','nucleus_area','Eccentricity'] if m in cells]
    marker = mo.ui.dropdown(_markers,value=_markers[0],label='Measured RNA / protein / morphology colour')
    mo.vstack([mo.md(f'**{len(cells):,} measured cells loaded.** Available RNA/protein summaries and morphology are measured '
                      'on these cells. Coordinate units follow the source note above; radii are not comparable across platforms. '
                      'Drag/scroll to zoom, pan with the toolbar, double-click to reset.'),
               mo.hstack([focal_cell,marker]),
               mo.md(f'Shared cohort radius: **{cohort_radius.value}**. Change it in the cohort controls above.')])
    return cells, focal_cell, marker


@app.cell(hide_code=True)
def _(
    analysed_cohort,
    cells,
    cohort_radius,
    focal_cell,
    marker,
    preview_info,
    tissue_plot,
):
    _patient=analysed_cohort[analysed_cohort.patient_id==preview_info['participant_id']][0]
    _specimen=_patient.specimens[_patient.specimens.specimen_id==preview_info['specimen_id']][0]
    _focal=_specimen.focal_cells[_specimen.focal_cells.cell_id==int(focal_cell.value)][0]
    detail_figure,neighbours=tissue_plot(cells,int(focal_cell.value),cohort_radius.value,marker.value,
                                        cohort_neighbours=_focal.neighbours)
    return detail_figure, neighbours


@app.cell(hide_code=True)
def _(
    ak,
    analysed_cohort,
    cells,
    detail_figure,
    focal_cell,
    get_hierarchy_state,
    hierarchy_search,
    mo,
    neighbours,
    preview_info,
    resolve_tissue_selection,
    reveal_tissue_cell,
    set_hierarchy_state,
):
    _cells,_preview,_cohort=cells,dict(preview_info),analysed_cohort
    _neighbour_ids=ak.to_list(neighbours.cell_id[0])
    _focal_id=int(focal_cell.value)
    _search=hierarchy_search.value
    def _on_tissue_click(points):
        _cell_id=resolve_tissue_selection(points,_cells,_neighbour_ids,_focal_id)
        if _cell_id is not None:
            _previous=get_hierarchy_state()
            _updated=reveal_tissue_cell(_previous,_cohort,_preview,_cell_id,_search)
            if _updated != _previous:
                set_hierarchy_state(_updated)
    tissue_chart=mo.ui.plotly(detail_figure,config={'scrollZoom':True,'displaylogo':False},
                             on_change=_on_tissue_click)
    mo.vstack([mo.md('**Click a measured cell to reveal and highlight it in the hierarchy above.** '
                      'Drag to zoom; use the toolbar to pan.'),tissue_chart,
               mo.md(f'**Ragged neighbourhood:** `{ak.type(neighbours)}` · '
                     f'{int(ak.num(neighbours)[0])} loaded neighbours. '
                     'Records retain source IDs and measured fields; unmeasured modalities stay missing.'),
               mo.ui.table(ak.to_dataframe(neighbours).reset_index(drop=True),selection=None)])


@app.cell(hide_code=True)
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
              'cells are not treated as independent patients. Real specimen counts per patient are '
              '1, 1, and 2 by default. The two Xenium replicates share one published patient/tissue block.'),
        mo.ui.table(ak.to_dataframe(patient_report).reset_index(drop=True),selection=None),
        mo.accordion({'Awkward operations driving the analysis':mo.md("""```python
    neighbours = cohort.specimens.focal_cells.neighbours
    high = neighbours[ak.fill_none(neighbours[marker] >= threshold, False)]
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


@app.cell(hide_code=True)
def _(files, mo):
    centres = sorted(files.HTAN_Center.dropna().unique())
    atlas = mo.ui.dropdown(centres, value='HTAN HMS', searchable=True, label='Atlas / centre')
    mo.vstack([mo.md('## Layer 1 · Cohort browser'), atlas])
    return (atlas,)


@app.cell(hide_code=True)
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


@app.cell(hide_code=True)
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


@app.cell(hide_code=True)
def _(mo, participant_files, previews):
    _ids = sorted(participant_files.specimen_id.unique())
    _default = next((p['specimen_id'] for p in previews if p['specimen_id'] in _ids), _ids[0])
    specimen = mo.ui.dropdown(_ids,value=_default,searchable=True,label='Assayed specimen ID')
    specimen
    return (specimen,)


@app.cell(hide_code=True)
def _(mo, participant_files, specimen):
    specimen_files = participant_files[participant_files.specimen_id == specimen.value].copy()
    specimen_files['download_metadata'] = specimen_files.entityId.map(lambda s:f'https://www.synapse.org/Synapse:{s}')
    mo.vstack([mo.md('### Registered assays and files\n\nFiles are grouped at specimen resolution. '
                       'Related sections and assays can measure different cells. '
                       'RNA molecules and cell-boundary polygons are not supplied in this preview.'),
               mo.ui.table(specimen_files[['assay','Component','HTAN_Data_File_ID','Filename',
                            'HTAN_Originating_Biospecimen_ID','Biospecimen_Path','download_metadata']],selection=None)])


if __name__ == "__main__":
    app.run()
