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
    # Awkward Array for spatial and multimodal cancer biology

    Editable recreations of **Figures 1–3** in *Awkward Array for Spatial Biology*.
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

    **Next demo:** [Explore the expandable cohort hierarchy](https://github.com/ianna/awkward-os4ls-demo/blob/main/cohort_browser_notebook.py)
    — patients → specimens → focal cells → neighbours. To run it locally:
    `marimo edit cohort_browser_notebook.py` (setup: `python -m pip install -r requirements-cohort.txt`
    and `python download_cohort.py`).

    **Acknowledgements:** Thank you to [Lu Luque](https://www.lmluque.com/)
    for her demo suggestions and guidance.
    [Research and resources](https://www.lmluque.com/resources.html).
    """)


@app.cell(hide_code=True)
def _(ad, ak, mo):
    mo.md(f'**Versions:** AnnData {ad.__version__} · Awkward {ak.__version__}')


@app.cell(hide_code=True)
def _(mo):
    radius = mo.ui.slider(start=15, stop=120, step=5, value=65,
                          debounce=False, label='Neighbourhood radius (dataset coordinate units)', show_value=True)
    mo.vstack([mo.md('''## Figure 2 · From lists to spatial questions

    The left panel computes nearest T-cell distance in the real IMC tissue.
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


@app.cell(hide_code=True)
def _(default_pair_row, default_rows, focal_ids, mo):
    cell_a = mo.ui.dropdown(options=focal_ids, value=focal_ids[default_rows[0]], searchable=True, label="Neighbourhood A: cell ID")
    cell_b = mo.ui.dropdown(options=focal_ids, value=focal_ids[default_rows[1]], searchable=True, label="Neighbourhood B: cell ID")
    pair_cell = mo.ui.dropdown(options=focal_ids, value=focal_ids[default_pair_row], searchable=True, label="Tissue/pair focal cell ID")
    mo.vstack([mo.md("Search tumour cell IDs below. Drag a rectangle to zoom, use the toolbar to pan, and double-click to reset. Hover for cell IDs and original labels; click legend entries to hide/show groups."), mo.hstack([cell_a, cell_b, pair_cell])])
    return cell_a, cell_b, pair_cell


@app.cell(hide_code=True)
def _(cell_a, cell_b, focal_ids, pair_cell):
    selected_rows = [focal_ids.index(cell_a.value), focal_ids.index(cell_b.value)]
    pair_row = focal_ids.index(pair_cell.value)
    return pair_row, selected_rows


@app.cell(hide_code=True)
def _(analyse, neighbourhoods, radius, tissue):
    focal, neighbours = neighbourhoods(tissue, radius.value, 'cell_type', 'sample_id', 'Tumour')
    metrics = analyse(neighbours, 'T cells', 'Macrophages')
    tumour = tissue[focal].copy()
    tumour.obsm['neighbours'] = neighbours
    for _key, _values in metrics.items():
        tumour.obs[_key] = _values
    return focal, metrics, neighbours, tumour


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


@app.cell(hide_code=True)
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
