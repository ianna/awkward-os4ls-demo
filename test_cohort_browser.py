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


class NestedCohortTests(unittest.TestCase):
    @staticmethod
    def tissue(patient,specimen,ids,x,marker):
        return ({'participant_id':patient,'specimen_id':specimen,'file_id':specimen+'-file'},
                pd.DataFrame({'CellID':ids,'X_centroid':x,'Y_centroid':[0.]*len(ids),
                              'CD3e':marker,'CD68':marker,'Area':[10.]*len(ids)}))

    def test_nested_statistics_and_equal_specimen_patient_weighting(self):
        from cohort_browser import build_neighbourhood_cohort,analyse_cohort,specimen_statistics
        tissues=[self.tissue('P2','S3',[1],[0.],[9.]),
                 self.tissue('P1','S2',[1,2],[0.,1.],[8.,2.]),
                 self.tissue('P1','S1',[1,2,3],[0.,1.,100.],[1.,9.,1.])]
        cohort=build_neighbourhood_cohort(tissues,2)
        self.assertEqual(ak.to_list(cohort.patient_id),['P1','P2'])
        self.assertEqual(ak.to_list(cohort.specimens.specimen_id),[['S1','S2'],['S3']])
        self.assertEqual(ak.to_list(cohort.specimens.focal_cells.neighbours.cell_id),
                         [[[[2],[1],[]],[[2],[1]]],[[[]]]])
        result=analyse_cohort(cohort,'CD3e',5)
        stats=result.specimens.focal_cells.statistics
        self.assertEqual(ak.to_list(stats.n_neighbours),[[[1,1,0],[1,1]],[[0]]])
        self.assertEqual(ak.to_list(stats.fraction_marker_high),[[[1.,0.,None],[0.,1.]],[[None]]])
        self.assertEqual(ak.to_list(stats.nearest_marker_high),[[[1.,None,None],[None,1.]],[[None]]])
        self.assertAlmostEqual(float(result.statistics.mean_specimen_n_neighbours[0]),5/6)
        self.assertEqual(ak.to_list(result.statistics.n_specimens),[2,1])
        self.assertIsNone(ak.to_list(result.statistics.mean_specimen_fraction_marker_high)[1])
        report=ak.to_list(specimen_statistics(result))
        self.assertEqual([(r['patient_id'],r['specimen_id']) for r in report],
                         [('P1','S1'),('P1','S2'),('P2','S3')])
        self.assertEqual([r['n_empty_neighbourhoods'] for r in report],[1,0,1])

    def test_empty_specimen_preserves_id_and_missing_mean(self):
        from cohort_browser import build_neighbourhood_cohort,analyse_cohort
        result=analyse_cohort(build_neighbourhood_cohort([
            self.tissue('P1','empty',[],[],[]),
            self.tissue('P1','single',[1],[0.],[1.])],2),'CD3e',5)
        self.assertEqual(ak.to_list(result.specimens.statistics.n_focal_cells),[[0,1]])
        self.assertEqual(ak.to_list(result.specimens.statistics.mean_n_neighbours),[[None,0.]])
        self.assertEqual(ak.to_list(result.statistics.mean_specimen_n_neighbours),[0.])

    def test_invalid_radius_and_duplicate_specimen(self):
        from cohort_browser import build_neighbourhood_cohort
        t=self.tissue('P1','S1',[1],[0.],[1.])
        for radius in [0,-1,float('nan')]:
            with self.assertRaises(ValueError):build_neighbourhood_cohort([t],radius)
        with self.assertRaises(ValueError):build_neighbourhood_cohort([t,t],1)


class MixedModalityTests(unittest.TestCase):
    def test_unmeasured_protein_is_missing_not_zero(self):
        from cohort_browser import build_neighbourhood_cohort,analyse_cohort
        info={'participant_id':'same-source-patient','specimen_id':'section1','file_id':'f1'}
        cells=pd.DataFrame({'CellID':[1,2],'X_centroid':[0.,1.],'Y_centroid':[0.,0.],
                            'transcript_counts':[20.,80.],'Area':[10.,12.]})
        c=build_neighbourhood_cohort([(info,cells)],2)
        protein=analyse_cohort(c,'CD3e',5)
        self.assertEqual(ak.to_list(protein.specimens.focal_cells.statistics.n_marker_high),[[[None,None]]])
        self.assertEqual(ak.to_list(protein.specimens.statistics.n_without_marker_high),[[None]])
        self.assertEqual(ak.to_list(protein.specimens.focal_cells.statistics.n_neighbours),[[[1,1]]])
        rna=analyse_cohort(c,'transcript_counts',50)
        self.assertEqual(ak.to_list(rna.specimens.focal_cells.statistics.n_marker_high),[[[1,0]]])
        self.assertEqual(ak.to_list(rna.specimens.statistics.mean_fraction_marker_high),[[.5]])



class HierarchyDiagramTests(unittest.TestCase):
    def test_full_counts_and_specimen_scoped_navigation(self):
        from cohort_browser import build_neighbourhood_cohort,analyse_cohort
        from cohort_hierarchy import hierarchy_figure,resolve_hierarchy_selection,initial_hierarchy_state
        t=NestedCohortTests.tissue
        tissues=[t('P1','S1',[1,2,3],[0.,1.,100.],[1.,9.,1.]),
                 t('P1','S2',[1,2],[0.,1.],[8.,2.]),
                 t('P2','S3',[1],[0.],[9.])]
        previews=[{'specimen_id':info['specimen_id'],'label':info['specimen_id']} for info,_ in tissues]
        cohort=analyse_cohort(build_neighbourhood_cohort(tissues,2))
        state=initial_hierarchy_state()
        state['expanded']=['patient/P1','patient/P2','specimen/S1','specimen/S2','specimen/S3']
        fig,nodes=hierarchy_figure(cohort,previews,state)
        patients=[n for n in nodes if n['kind']=='patient']
        self.assertEqual([(n['n_specimens'],n['n_cells'],n['n_neighbours']) for n in patients],[(2,5,4),(1,1,0)])
        targets=[n for n in nodes if n['kind']=='focal cell' and n['cell_id']==1]
        self.assertEqual({n['specimen_id'] for n in targets},{'S1','S2','S3'})
        for target in targets:
            index=nodes.index(target)
            self.assertEqual(resolve_hierarchy_selection([{'curveNumber':1,'pointIndex':index}],nodes),target)
            self.assertEqual(resolve_hierarchy_selection([{'customdata':target['node_id']}],nodes),target)
        self.assertIsNone(resolve_hierarchy_selection([{'curveNumber':0,'pointIndex':1}],nodes))
        self.assertIsNone(resolve_hierarchy_selection([{'customdata':'unknown'}],nodes))
        self.assertEqual(fig.layout.clickmode,'event')  # no duplicate click + select toggles
        self.assertIn('lines',fig.data[1].mode)  # marimo's adapter routes line clicks
        self.assertTrue(any(n['kind']=='focal cell' and n['n_neighbours']==0 for n in nodes))
        lookup={n['node_id'] for n in nodes}
        self.assertEqual(len(lookup),len(nodes))



class ExpandableHierarchyTests(unittest.TestCase):
    def test_all_cells_and_individual_neighbours_are_reachable(self):
        from cohort_browser import build_neighbourhood_cohort
        from cohort_hierarchy import hierarchy_nodes,initial_hierarchy_state,apply_hierarchy_action
        info,cells=NestedCohortTests.tissue('P','S',list(range(1,26)),list(range(25)),[1.]*25)
        cohort=build_neighbourhood_cohort([(info,cells)],100)
        previews=[{'specimen_id':'S','label':'Real S'}]
        state=initial_hierarchy_state()
        nodes,_=hierarchy_nodes(cohort,previews,state)
        self.assertEqual([n['kind'] for n in nodes],['patient'])
        state=apply_hierarchy_action(state,nodes[0])
        nodes,_=hierarchy_nodes(cohort,previews,state)
        state=apply_hierarchy_action(state,next(n for n in nodes if n['kind']=='specimen'))
        seen=set()
        for page in range(3):
            nodes,_=hierarchy_nodes(cohort,previews,state)
            seen.update(n['cell_id'] for n in nodes if n['kind']=='focal cell')
            next_node=next((n for n in nodes if n['kind']=='page' and n['page']==page+1),None)
            if next_node:state=apply_hierarchy_action(state,next_node)
        self.assertEqual(seen,set(range(1,26)))
        # Search can reach IDs on other pages, and scoped paging clamps correctly.
        nodes,_=hierarchy_nodes(cohort,previews,state,search='25')
        focal=next(n for n in nodes if n['kind']=='focal cell')
        self.assertEqual(focal['cell_id'],25)
        state=apply_hierarchy_action(state,focal)
        all_neighbours=set()
        for page in range(3):
            nodes,_=hierarchy_nodes(cohort,previews,state,search='25')
            actual=[n for n in nodes if n['kind']=='neighbour']
            all_neighbours.update(n['cell_id'] for n in actual)
            if actual:
                selected=apply_hierarchy_action(state,actual[0])['selected']
                self.assertEqual(selected['cell_id'],actual[0]['cell_id'])
                self.assertEqual(selected['specimen_id'],'S')
            next_node=next((n for n in nodes if n['kind']=='page' and n['page_key']=='cell/S/25' and n['page']==page+1),None)
            if next_node:state=apply_hierarchy_action(state,next_node)
        self.assertEqual(all_neighbours,set(range(1,25)))
        state=apply_hierarchy_action(state,focal) # collapse
        nodes,_=hierarchy_nodes(cohort,previews,state,search='25')
        self.assertFalse(any(n['kind']=='neighbour' for n in nodes))



class BidirectionalSelectionTests(unittest.TestCase):
    def test_tissue_click_reveals_correct_specimen_page_and_highlight(self):
        from cohort_browser import build_neighbourhood_cohort
        from cohort_hierarchy import initial_hierarchy_state,reveal_tissue_cell,hierarchy_figure
        t=NestedCohortTests.tissue
        tissues=[t('P','S1',list(range(1,26)),list(range(25)),[1.]*25),
                 t('P','S2',list(range(1,26)),list(range(25)),[2.]*25)]
        cohort=build_neighbourhood_cohort(tissues,2)
        previews=[{'specimen_id':'S1','label':'A'},{'specimen_id':'S2','label':'B'}]
        info={'participant_id':'P','specimen_id':'S2','label':'B'}
        state=reveal_tissue_cell(initial_hierarchy_state(),cohort,info,25)
        self.assertEqual(state['pages']['specimen/S2'],2)
        self.assertIn('patient/P',state['expanded'])
        self.assertIn('specimen/S2',state['expanded'])
        self.assertIn('cell/S2/25',state['expanded'])
        self.assertNotIn('specimen/S1',state['expanded'])
        fig,nodes=hierarchy_figure(cohort,previews,state)
        index=next(i for i,n in enumerate(nodes) if n['kind']=='focal cell' and n['cell_id']==25)
        self.assertEqual(nodes[index]['specimen_id'],'S2')
        self.assertEqual(fig.data[1].marker.size[index],26)
        self.assertEqual(fig.data[1].marker.color[index],'#d04e72')
        self.assertEqual(reveal_tissue_cell(state,cohort,info,25),state)
        # A nonmatching search must not hide a cell selected from the tissue.
        filtered=reveal_tissue_cell(initial_hierarchy_state(),cohort,info,25,search='1')
        _,nodes=hierarchy_figure(cohort,previews,filtered,search='1')
        self.assertTrue(any(n['kind']=='focal cell' and n['cell_id']==25 for n in nodes))
        self.assertEqual(reveal_tissue_cell(state,cohort,info,999),state)

    def test_plot_trace_indices_map_to_source_cell_ids(self):
        from cohort_hierarchy import resolve_tissue_selection
        from cohort_browser import tissue_plot
        cells=pd.DataFrame({'CellID':[90,10,80],'X_centroid':[0.,1.,100.],
            'Y_centroid':[0.,0.,0.],'CD3e':[1.,2.,3.],'CD68':[1.,2.,3.],'Area':[5.,5.,5.]})
        self.assertEqual(resolve_tissue_selection([{'curveNumber':0,'pointIndex':1}],cells,[10],90),10)
        self.assertEqual(resolve_tissue_selection([{'curveNumber':1,'pointIndex':0}],cells,[10],90),10)
        self.assertEqual(resolve_tissue_selection([{'curveNumber':2,'pointNumber':0}],cells,[10],90),90)
        self.assertIsNone(resolve_tissue_selection([{'curveNumber':0,'pointIndex':99}],cells,[10],90))
        fig,_=tissue_plot(cells,90,2,'CD3e')
        self.assertEqual(fig.layout.clickmode,'event')
        self.assertTrue(all('lines' in trace.mode for trace in fig.data))



if __name__=='__main__':
    unittest.main()
