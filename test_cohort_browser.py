import unittest
import pandas as pd
import awkward as ak
from cohort_browser import split_ids,nested_participant,availability,tissue_neighbours


class CohortTests(unittest.TestCase):
    def test_explicit_ids(self):
        self.assertEqual(split_ids(None),[])
        self.assertEqual(split_ids('A, B;C'),['A','B','C'])

    def test_patient_and_assay_boundaries(self):
        files=pd.DataFrame([
            ['P1','S1','RNA','F1'],['P1','S1','RNA','F1'],
            ['P1','S2','Imaging','F2'],['P2','S3','RNA','F3']],
            columns=['participant_id','specimen_id','assay','HTAN_Data_File_ID'])
        tree=ak.to_list(nested_participant(files,'P1'))[0]
        self.assertEqual([s['specimen_id'] for s in tree['specimens']],['S1','S2'])
        self.assertEqual(tree['specimens'][0]['assays'][0]['file_ids'],['F1'])
        table=availability(files[files.participant_id=='P1'])
        self.assertEqual(table.loc['S1','RNA'],1)
        self.assertEqual(table.loc['S1','Imaging'],0)

    def test_neighbours_keep_source_ids_and_empty_lists(self):
        cells=pd.DataFrame({'CellID':[90,10,80],'X_centroid':[0.,3.,100.],
            'Y_centroid':[0.,4.,100.],'CD3e':[1.,2.,3.],'CD68':[4.,5.,6.],'Area':[7.,8.,9.]})
        idx,hits,n=tissue_neighbours(cells,90,5)
        self.assertEqual(idx,0);self.assertEqual(hits,[1])
        self.assertEqual(ak.to_list(n.cell_id),[[10]])
        self.assertEqual(ak.to_list(n.distance),[[5.]])
        _,_,empty=tissue_neighbours(cells,80,1)
        self.assertEqual(ak.to_list(empty),[[]])
        self.assertIn('CD3e',ak.fields(empty))


if __name__=='__main__':
    unittest.main()
