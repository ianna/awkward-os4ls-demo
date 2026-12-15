import marimo

__generated_with = "0.26.1"
app = marimo.App(width="full")


@app.cell(hide_code=True)
def _():
    import marimo as mo
    import awkward as ak
    import anndata as ad
    import numpy as np
    import zarr
    import tempfile
    from pathlib import Path
    import matplotlib.pyplot as plt
    from biology_figures import real_figure1 as figure1, real_figure2 as figure2, figure3
    from real_data import load_imc
    from interactive_biology import neighbourhood_view, tissue_view
    from spatial_biology_demo import synthetic_tissue, neighbourhoods, analyse

    return (
        Path,
        ad,
        ak,
        analyse,
        figure1,
        figure2,
        figure3,
        load_imc,
        mo,
        neighbourhood_view,
        neighbourhoods,
        np,
        tempfile,
        tissue_view,
    )


@app.cell(hide_code=True)
def _(mo):
    mo.md("""
    # Awkward Array: asking spatial questions without padding

    In spatial biology, every cell can have a different number of neighbours.
    Filtering those neighbours to T cells changes the list lengths again, and
    some lists become empty. [Awkward Array](https://awkward-array.org/) lets us
    keep these **lists of records** and apply NumPy-style filtering, counting,
    reductions, and pair building across them without filling a rectangular
    array with artificial entries.

    Here, **one outer row is one focal tumour cell**; its inner list contains
    measured neighbours with cell IDs, types, distances, and coordinates.
    AnnData holds the expression matrix and cell metadata, while an Awkward Array
    in `obsm["neighbours"]` holds the variable-length relationships. Filtering
    inside each list preserves the focal-cell alignment, including empty lists.

    This walkthrough builds the lists, inspects their type, filters T cells,
    finds the nearest T cell, and constructs T-cell–macrophage pairs. Change the
    radius or selected cells to see the arrays and figures update together.
    SciPy finds spatial neighbours; Awkward represents and analyses the resulting
    ragged lists. Avoiding padding here is a representation benefit, not a
    measured runtime speedup.

    **About the figures.** Editable recreations of **Figures 1–3** in *Awkward Array for Spatial Biology*.
    Figures 1–2 use **real breast-cancer IMC measurements** from Jackson et al.
    (Squidpy subset: 4,668 cells, 34 markers). Figure 3 remains conceptual.
    The original figures are schematics too: this notebook recreates their structure
    and meaning rather than copying their pixels.

    Run cells in order or adjust the radius below. The matrix stays in AnnData;
    variable-length neighbourhoods live in Awkward. This standalone version uses public PyPI packages. Run `python download_imc.py` once to cache the verified dataset in `data/imc.h5ad`.
    [Dataset documentation](https://squidpy.scverse.org/en/stable/api/squidpy.datasets.imc.html) ·
    [Original study](https://www.nature.com/articles/s41586-019-1876-x).
    Original sample IDs are absent; we use one example coordinate field.
    Physical calibration is unverified: radii are dataset units, not micrometres.

    **Acknowledgements:** Thank you to [Lu Luque](https://www.lmluque.com/)
    for her demo suggestions and guidance.
    [Research and resources](https://www.lmluque.com/resources.html).
    """)


@app.cell(hide_code=True)
def _(ad, ak, mo):
    mo.md(f'**Versions:** AnnData {ad.__version__} · Awkward {ak.__version__}')


@app.cell
def _(mo):
    radius = mo.ui.slider(start=15, stop=120, step=5, value=65,
                          debounce=False, label='Neighbourhood radius (dataset coordinate units)', show_value=True)
    mo.vstack([mo.md('''## Explore the neighbourhoods

    The radius controls both figures and the Awkward operations below.
    In Figure 2, the left panel computes nearest T-cell distance in the real IMC tissue.
    “Near” means at or below 40 dataset units; it is a visual threshold, not a
    biological threshold. “No T cell within radius” is a missing category.
    Both panels update live: the right panel filters a real cell neighbourhood
    and recomputes its T-cell–macrophage pairs. Grey points provide tissue context.
    Run this notebook with `marimo edit` or `marimo run`; the HTML export is static.
    Figure 3 is a conceptual hierarchy and does not depend on spatial radius.'''), radius])
    return (radius,)


@app.cell(hide_code=True)
def _(mo):
    mo.md("""
    ## Figure 1 · Same radius, different list lengths

    Each focal tumour cell owns one list of neighbour records, without padding.
    Choose two real tumour cells using the searchable selectors. Defaults are chosen at radius 65.
    Moving the slider changes their search circles and neighbour counts.
    Original tumour subtypes are retained in `obs["cell type"]`; analysis groups
    labels containing "tumor" as Tumour and standardises macrophages.
    """)


@app.cell(hide_code=True)
def _(analyse, load_imc, neighbourhoods, np):
    tissue = load_imc()
    _focal, _neighbours = neighbourhoods(tissue, 65, 'cell_type', 'sample_id', 'Tumour')
    _metrics = analyse(_neighbours, 'T cells', 'Macrophages')
    _counts = np.asarray(_metrics['n_neighbours'])
    default_rows = [int(np.argmin(_counts)), int(np.argmax(_counts))]
    default_pair_row = int(np.argmax(_metrics['n_tcell_macrophage_pairs']))
    focal_ids = [str(tissue.obs_names[i]) for i in _focal]
    return default_pair_row, default_rows, focal_ids, tissue


@app.cell
def _(default_pair_row, default_rows, focal_ids, mo):
    cell_a = mo.ui.dropdown(options=focal_ids, value=focal_ids[default_rows[0]], searchable=True, label="Neighbourhood A: cell ID")
    cell_b = mo.ui.dropdown(options=focal_ids, value=focal_ids[default_rows[1]], searchable=True, label="Neighbourhood B: cell ID")
    pair_cell = mo.ui.dropdown(options=focal_ids, value=focal_ids[default_pair_row], searchable=True, label="Tissue/pair focal cell ID")
    mo.vstack([mo.md("Search tumour cell IDs below. Drag a rectangle to zoom, use the toolbar to pan, and double-click to reset. Hover for cell IDs and original labels; click legend entries to hide/show groups."), mo.hstack([cell_a, cell_b, pair_cell])])
    return cell_a, cell_b, pair_cell


@app.cell
def _(cell_a, cell_b, focal_ids, pair_cell):
    selected_rows = [focal_ids.index(cell_a.value), focal_ids.index(cell_b.value)]
    pair_row = focal_ids.index(pair_cell.value)
    return pair_row, selected_rows


@app.cell
def _(analyse, neighbourhoods, radius, tissue):
    focal, neighbours = neighbourhoods(tissue, radius.value, 'cell_type', 'sample_id', 'Tumour')
    metrics = analyse(neighbours, 'T cells', 'Macrophages')
    tumour = tissue[focal].copy()
    tumour.obsm['neighbours'] = neighbours
    for _key, _values in metrics.items():
        tumour.obs[_key] = _values
    return focal, metrics, neighbours, tumour


@app.cell(hide_code=True)
def _(mo):
    mo.md("""
    ## Read the data as an Awkward Array

    `neighbourhoods` constructs neighbour records with `ak.zip` and groups them
    into one list per focal cell with `ak.unflatten(records, counts)`.
    The `var` dimension below means the inner lists can have different lengths.
    `ak.num(..., axis=1)` counts each list; it never counts padding.
    """)


@app.cell
def _(ak, mo, neighbours, selected_rows):
    selected_neighbours = neighbours[selected_rows]
    mo.vstack([
        mo.md(f"**Live array type:** `{ak.type(neighbours)}`"),
        mo.md(f"**Selected list lengths (A, B):** `{ak.to_list(ak.num(selected_neighbours, axis=1))}`"),
        mo.accordion({"Inspect the first five neighbour records in A and B":
            mo.json(ak.to_list(selected_neighbours[:, :5]))}),
    ])
    return (selected_neighbours,)


@app.cell(hide_code=True)
def _(mo):
    mo.md("""
    ## Filter and reduce along the ragged axis

    The boolean mask below filters **inside every neighbourhood**. The outer
    rows still refer to the same tumour cells. `ak.min(..., axis=1)` reduces each
    T-cell list to its nearest distance; an empty list produces `None`, meaning
    no T cell was found within the chosen radius, rather than a zero distance.
    The following code runs on the selected real neighbourhoods A and B.
    """)


@app.cell
def _(ak, mo, selected_neighbours):
    selected_tcells = selected_neighbours[selected_neighbours.cell_type == 'T cells']
    selected_nearest = ak.min(selected_tcells.distance, axis=1, mask_identity=True)
    mo.ui.table({
        'selection': ['A', 'B'],
        'all neighbours': ak.to_list(ak.num(selected_neighbours, axis=1)),
        'T cells': ak.to_list(ak.num(selected_tcells, axis=1)),
        'nearest T cell (dataset units)': ak.to_list(selected_nearest),
    }, selection=None)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md("""
    ## Build pairs within each neighbourhood

    First keep only T cells and macrophages, then use `ak.combinations` to build
    unordered pairs **within each focal cell's list**. Filter out same-type pairs
    using record fields. The result is another ragged array: each tumour cell can
    have a different number of pairs, including zero. These are co-occurring
    neighbour pairs, not evidence of physical contact or signalling.
    """)


@app.cell
def _(ak, mo, selected_neighbours):
    selected_immune = selected_neighbours[
        (selected_neighbours.cell_type == 'T cells') |
        (selected_neighbours.cell_type == 'Macrophages')
    ]
    selected_pairs = ak.combinations(selected_immune, 2, fields=['a', 'b'], axis=1)
    selected_pairs = selected_pairs[selected_pairs.a.cell_type != selected_pairs.b.cell_type]
    mo.vstack([
        mo.md(f"**T-cell–macrophage pairs (A, B):** `{ak.to_list(ak.num(selected_pairs, axis=1))}`"),
        mo.accordion({"Inspect up to three pairs per focal cell":
            mo.json(ak.to_list(selected_pairs[:, :3]))}),
    ])
    return


@app.cell(hide_code=True)
def _(
    figure1,
    focal,
    mo,
    neighbourhood_view,
    neighbours,
    radius,
    selected_rows,
    tissue,
):
    fig1 = figure1(tissue, focal, neighbours, radius.value, selected_rows)
    mo.ui.plotly(neighbourhood_view(tissue, focal, neighbours, radius.value, selected_rows), config={'scrollZoom': True, 'displaylogo': False})
    return (fig1,)


@app.cell
def _(
    figure2,
    focal,
    metrics,
    mo,
    neighbours,
    pair_row,
    radius,
    tissue,
    tissue_view,
):
    fig2 = figure2(tissue, focal, neighbours, metrics, radius.value, pair_row)
    mo.ui.plotly(tissue_view(tissue, focal, neighbours, metrics, radius.value, pair_row), config={'scrollZoom': True, 'displaylogo': False})
    return (fig2,)


@app.cell(hide_code=True)
def _(ak, metrics, mo, neighbours, np):
    _lengths = ak.to_numpy(ak.num(neighbours))
    _slots = len(_lengths) * int(_lengths.max(initial=0))
    mo.vstack([
        mo.md(f'''**{len(neighbours)} tumour cells · {int(_lengths.sum())} neighbour records ·
        {_slots} slots if padded to the largest list · {_slots - int(_lengths.sum())} unused slots.**

        Slot counts illustrate padding; they do not measure runtime or total-memory speedup.
        Empty neighbourhoods remain aligned to their focal cells. Sample boundaries
        are respected even when biopsies share coordinate ranges.

        All tumour cells remain aligned, including any empty neighbourhoods.
        **{int(np.isnan(metrics['nearest_tcell']).sum())}** focal cells have no T cell within the radius.
        '''),
        mo.ui.table(tumour_table := {
            'neighbours': metrics['n_neighbours'],
            'T cells': metrics['n_tcells'],
            'nearest T cell': metrics['nearest_tcell'],
            'T cell–macrophage pairs': metrics['n_tcell_macrophage_pairs'],
        }, selection=None),
    ])


@app.cell(hide_code=True)
def _(mo):
    mo.md("""
    ## Figure 3 · From tissue to multimodal cohorts

    A conceptual patient → biopsy → cell hierarchy, with variable counts at every
    level. Protein matrices can stay rectangular, while RNA detections, cell
    boundaries and neighbour lists remain ragged. Connections to modalities are
    conceptual: matching cells across assays requires suitable IDs or registration.
    """)


@app.cell(hide_code=True)
def _(figure3):
    fig3 = figure3()
    fig3
    return (fig3,)


@app.cell(hide_code=True)
def _(mo):
    mo.md("""## Standard AnnData Zarr round trip

    This public demo uses standard AnnData storage and eager reads. Experimental
    aligned storage and partial ragged reads are not part of this distribution.
    """)
    verify_storage = mo.ui.run_button(label="Verify Zarr round trip")
    verify_storage
    return (verify_storage,)


@app.cell(hide_code=True)
def _(Path, ad, ak, mo, neighbours, tempfile, tumour, verify_storage):
    mo.stop(not verify_storage.value, mo.md('Click to verify standard storage.'))
    with tempfile.TemporaryDirectory(prefix='os4ls-') as _directory:
        _path = Path(_directory) / 'tumour.zarr'
        with ad.settings.override(allow_write_nullable_strings=True):
            tumour.write_zarr(_path)
        _loaded = ad.read_zarr(_path)
        assert ak.almost_equal(_loaded.obsm['neighbours'], neighbours, check_parameters=False)
    mo.md('**PASS:** standard AnnData/Awkward Zarr round trip.')


@app.cell(hide_code=True)
def _(mo):
    export_figures = mo.ui.run_button(label="Export figures at current radius")
    export_figures
    return (export_figures,)


@app.cell(hide_code=True)
def _(Path, export_figures, fig1, fig2, fig3, mo):
    mo.stop(not export_figures.value, mo.md('Click to save PNG and SVG figures.'))
    _destination = Path(__file__).resolve().parent / 'figures'
    _destination.mkdir(exist_ok=True)
    for _number, _figure in enumerate((fig1, fig2, fig3), 1):
        _figure.savefig(_destination / f'figure{_number}.png', dpi=180, bbox_inches='tight')
        _figure.savefig(_destination / f'figure{_number}.svg', bbox_inches='tight')
    mo.md(f'**Exported PNG and editable SVG versions of Figures 1–3 to** `{_destination}`. '
          'Figure 2 reflects the current radius. These generated files update when the plots change.')


if __name__ == "__main__":
    app.run()
