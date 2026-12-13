"""Check biological row alignment independently of storage round trips."""
import unittest
import awkward as ak
import numpy as np
import pandas as pd
import anndata as ad
from spatial_biology_demo import neighbourhoods, analyse


class NeighbourhoodTests(unittest.TestCase):
    def test_interleaved_samples_and_empty_focal(self):
        data = ad.AnnData(X=np.zeros((6, 1)), obs=pd.DataFrame({
            'cell_type': ['Tumour', 'Tumour', 'T cells', 'Macrophages', 'Tumour', 'T cells'],
            'sample_id': ['B', 'A', 'B', 'B', 'A', 'A'],
        }, index=['b0', 'a0', 'bt', 'bm', 'a1', 'at']),
            obsm={'spatial': np.array([[0, 0], [0, 0], [1, 0], [0, 2], [100, 100], [2, 0]])})
        focal, neighbours = neighbourhoods(data, 3, 'cell_type', 'sample_id', 'Tumour')
        self.assertEqual(focal.tolist(), [0, 1, 4])
        self.assertEqual(ak.to_list(neighbours.cell_id), [['bt', 'bm'], ['at'], []])
        result = analyse(neighbours, 'T cells', 'Macrophages')
        self.assertEqual(result['n_tcells'].tolist(), [1, 1, 0])
        self.assertEqual(result['n_tcell_macrophage_pairs'].tolist(), [1, 0, 0])
        np.testing.assert_allclose(result['nearest_tcell'], [1, 2, np.nan], equal_nan=True)

    def test_all_empty_retains_schema(self):
        data = ad.AnnData(X=np.zeros((2, 1)), obs=pd.DataFrame({
            'cell_type': ['Tumour', 'Tumour'], 'sample_id': ['A', 'A']}, index=['a', 'b']),
            obsm={'spatial': np.array([[0, 0], [100, 100]])})
        _, neighbours = neighbourhoods(data, 1, 'cell_type', 'sample_id', 'Tumour')
        result = analyse(neighbours, 'T cells', 'Macrophages')
        self.assertEqual(result['n_neighbours'].tolist(), [0, 0])
        self.assertTrue(np.isnan(result['nearest_tcell']).all())


if __name__ == '__main__':
    unittest.main()
