"""Ragged tumour neighbourhoods: Awkward + AnnData.

Synthetic data are illustrative, not experimental evidence. See README.md.
"""
from pathlib import Path
import argparse
import json
import sys

import anndata as ad
import awkward as ak
import numpy as np
import pandas as pd
import zarr
from scipy.spatial import cKDTree


def synthetic_tissue():
    rng = np.random.default_rng(42)
    n = 240
    coords = rng.uniform(0, 500, (n, 2))
    # Overlapping coordinate systems in two separate samples are intentional.
    samples = np.where(np.arange(n) >= n // 2, 'biopsy-B', 'biopsy-A')
    types = np.asarray(['Tumour', 'T cells', 'Macrophages', 'Fibroblasts'])[np.arange(n) % 4]
    # An isolated tumour guarantees an empty neighbourhood at the default radius.
    coords[0] = [2000, 2000]
    return ad.AnnData(
        X=rng.lognormal(size=(n, 3)).astype('float32'),
        obs=pd.DataFrame({'cell_type': types, 'sample_id': samples},
                         index=[f'cell-{i:04}' for i in range(n)]),
        var=pd.DataFrame(index=['CD3', 'CD68', 'panCK']),
        obsm={'spatial': coords},
        uns={'source': 'synthetic illustration; not patient data',
             'coordinate_units': 'arbitrary units'},
    )


def neighbourhoods(adata, radius, type_col, sample_col, tumour_label):
    coords = np.asarray(adata.obsm['spatial'], dtype=float)
    if coords.shape != (adata.n_obs, 2) or not np.isfinite(coords).all():
        raise ValueError('spatial must contain finite (n_cells, 2) coordinates')
    if not adata.obs_names.is_unique:
        raise ValueError('Cell IDs must be unique')
    if adata.obs[[type_col, sample_col]].isna().any().any():
        raise ValueError('Cell type and sample IDs must not be missing')
    types = adata.obs[type_col].astype(str).to_numpy(dtype=str)
    samples = adata.obs[sample_col].astype(str).to_numpy(dtype=str)
    focal = np.flatnonzero(types == tumour_label)
    if not len(focal):
        raise ValueError(f'No cells labelled {tumour_label!r}')
    # Construct rows by original focal order, including empty rows.
    rows = [[] for _ in focal]
    for sample in np.unique(samples[focal]):
        members = np.flatnonzero(samples == sample)
        tree = cKDTree(coords[members])
        for row in np.flatnonzero(samples[focal] == sample):
            i = focal[row]
            hits = sorted(members[tree.query_ball_point(coords[i], radius)])
            rows[row] = [int(j) for j in hits if j != i]
    counts = np.array([len(row) for row in rows], dtype=np.int64)
    flat = np.array([j for row in rows for j in row], dtype=np.int64)
    repeated_focal = np.repeat(focal, counts)
    # Typed columns retain the schema even when every neighbourhood is empty.
    records = ak.zip({
        'cell_id': ak.Array(adata.obs_names.to_numpy(dtype=str))[flat],
        'cell_type': ak.Array(types)[flat],
        'sample_id': ak.Array(samples)[flat],
        'distance': np.linalg.norm(coords[flat] - coords[repeated_focal], axis=1),
        'x': coords[flat, 0], 'y': coords[flat, 1],
    })
    return focal, ak.unflatten(records, counts)


def analyse(neighbours, tcell_label, macrophage_label):
    tcells = neighbours[neighbours.cell_type == tcell_label]
    # Filter before combinations to avoid generating irrelevant cell pairs.
    immune = neighbours[(neighbours.cell_type == tcell_label) |
                        (neighbours.cell_type == macrophage_label)]
    pairs = ak.combinations(immune, 2, fields=['a', 'b'])
    pairs = pairs[pairs.a.cell_type != pairs.b.cell_type]
    return {
        'n_neighbours': ak.to_numpy(ak.num(neighbours)),
        'n_tcells': ak.to_numpy(ak.num(tcells)),
        'nearest_tcell': ak.to_numpy(ak.fill_none(
            ak.min(tcells.distance, axis=1, mask_identity=True), np.nan)),
        'n_tcell_macrophage_pairs': ak.to_numpy(ak.num(pairs)),
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input', type=Path, help='Optional .h5ad input; otherwise synthetic tissue')
    p.add_argument('--output', type=Path, default=Path('demo-output'))
    p.add_argument('--radius', type=float, default=65, help='Radius in input coordinate units')
    p.add_argument('--type-column', default='cell_type')
    p.add_argument('--sample-column', default='sample_id')
    p.add_argument('--tumour-label', default='Tumour')
    p.add_argument('--tcell-label', default='T cells')
    p.add_argument('--macrophage-label', default='Macrophages')
    args = p.parse_args()
    if not np.isfinite(args.radius) or args.radius <= 0:
        p.error('radius must be finite and positive')
    # Never overwrite a previous run or input store.
    requested_output = args.output
    suffix = 0
    while True:
        try:
            args.output.mkdir(parents=True, exist_ok=False)
            break
        except FileExistsError:
            suffix += 1
            args.output = requested_output.with_name(f'{requested_output.name}-{suffix}')
    print(f'Output directory: {args.output.resolve()}')
    data = ad.read_h5ad(args.input) if args.input else synthetic_tissue()
    focal, neighbours = neighbourhoods(data, args.radius, args.type_column,
                                      args.sample_column, args.tumour_label)
    tumour = data[focal].copy()
    tumour.obsm['neighbours'] = neighbours
    for key, values in analyse(neighbours, args.tcell_label, args.macrophage_label).items():
        tumour.obs[key] = values
    tumour.uns['neighbourhood_radius'] = args.radius
    store = args.output / 'tumour.zarr'
    with ad.settings.override(allow_write_nullable_strings=True):
        tumour.write_zarr(store)
    loaded = ad.read_zarr(store)
    assert ak.almost_equal(loaded.obsm['neighbours'], neighbours, check_parameters=False)
    positions = np.array([len(tumour)-1, 0, len(tumour)-1])
    assert ak.almost_equal(loaded[positions].obsm['neighbours'], neighbours[positions], check_parameters=False)

    counts = ak.to_numpy(ak.num(neighbours))
    slots = len(counts) * int(counts.max(initial=0))
    report = {'source': str(args.input) if args.input else 'synthetic illustration',
              'focal_cells': len(tumour), 'actual_neighbour_records': int(counts.sum()),
              'padded_slots': slots, 'unused_padded_slots': slots - int(counts.sum()),
              'note': 'Slot comparison only; no runtime or total-memory speedup claimed.',
              'imports': {m.__name__: m.__file__ for m in (ad, ak)}}
    (args.output / 'summary.json').write_text(json.dumps(report, indent=2) + '\n')
    tumour.obs.to_csv(args.output / 'tumour-summary.csv')
    print(json.dumps(report, indent=2))
    print('PASS: standard Zarr round trip and reordered/repeated cell selection')


if __name__ == '__main__':
    main()
