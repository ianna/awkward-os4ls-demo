"""HTAN cohort lineage and matched tissue-preview helpers."""
from pathlib import Path
import hashlib
import json
import re
import awkward as ak
import numpy as np
import pandas as pd
import plotly.graph_objects as go
from scipy.spatial import cKDTree

DATA = Path(__file__).resolve().parent / 'cohort-data'


def split_ids(value):
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return []
    return [v.strip() for v in re.split(r'[,;]', str(value)) if v.strip() and v.strip() != 'nan']


def load_metadata():
    manifest = json.loads((DATA/'manifest.json').read_text())
    tables = {}
    for name in ['biospecimen','id_provenance','imaging_level2_metadata','imaging_level4_metadata']:
        info = next(t for t in manifest['tables'] if t['name'] == name)
        path = DATA/info['file']
        if hashlib.sha256(path.read_bytes()).hexdigest() != info['sha256']:
            raise ValueError(f'Checksum mismatch: {name}')
        tables[name] = pd.read_parquet(path)
    files = tables['id_provenance'].drop_duplicates('HTAN_Data_File_ID').copy()
    # Explode explicit links; never infer participants from identifier prefixes.
    files['participant_id'] = files.HTAN_Participant_ID.map(split_ids)
    files['specimen_id'] = files.HTAN_Assayed_Biospecimen_ID.map(split_ids)
    # A pooled record needs a richer relationship model. Do not create a
    # Cartesian product between multiple participants and specimens.
    files = files[(files.participant_id.map(len) == 1) & (files.specimen_id.map(len) == 1)]
    files = files.explode('participant_id').dropna(subset=['participant_id'])
    files = files.explode('specimen_id').dropna(subset=['specimen_id'])
    files['assay'] = files.Component.str.replace(r'Level.*$', '', regex=True)
    specimens = tables['biospecimen'].drop_duplicates('HTAN_Biospecimen_ID')
    files = files.merge(specimens[['HTAN_Biospecimen_ID','HTAN_Parent_ID',
        'Site_of_Resection_or_Biopsy','Timepoint_Label','Acquisition_Method_Type']],
        left_on='specimen_id',right_on='HTAN_Biospecimen_ID',how='left',validate='many_to_one')
    previews = json.loads((DATA/'previews.json').read_text())
    return files, specimens, previews


def nested_participant(files, participant):
    selected = files[files.participant_id == participant]
    return ak.Array([{'participant_id':participant,'specimens':[
        {'specimen_id':sid,'assays':[
            {'assay':assay,'file_ids':sorted(set(g.HTAN_Data_File_ID.astype(str)))}
            for assay,g in group.groupby('assay')]}
        for sid,group in selected.groupby('specimen_id')]}])


def availability(files):
    unique = files.drop_duplicates(['specimen_id','assay','HTAN_Data_File_ID'])
    return pd.crosstab(unique.specimen_id, unique.assay)


def availability_plot(files):
    table = availability(files)
    fig = go.Figure(go.Heatmap(z=(table.to_numpy()>0).astype(int),x=table.columns.tolist(),
        y=table.index.tolist(),customdata=table.to_numpy(),zmin=0,zmax=1,
        colorscale=[[0,'#edf0f2'],[1,'#087f83']],showscale=False,
        hovertemplate='%{y}<br>%{x}: %{customdata} registered files<extra></extra>'))
    fig.update_layout(title='Assay availability by assayed specimen',height=max(330,min(850,len(table)*23)),
        template='plotly_white',xaxis={'side':'top'},margin={'l':150,'t':160})
    return fig


def load_preview(info):
    path = DATA/info['preview_file']
    if hashlib.sha256(path.read_bytes()).hexdigest() != info['sha256']:
        raise ValueError('Preview checksum mismatch')
    cells = pd.read_csv(path)
    if info.get('collection') == 'Xenium breast':
        # Preserve source cell IDs and measurements, renaming only common geometry.
        cells = cells.rename(columns={'cell_id':'CellID','x_centroid':'X_centroid',
                                      'y_centroid':'Y_centroid','cell_area':'Area'})
    coords = cells[['X_centroid','Y_centroid']].to_numpy(float)
    if not np.isfinite(coords).all() or not cells.CellID.is_unique:
        raise ValueError('Invalid cell coordinates or duplicate cell IDs')
    cells.attrs['specimen_id'] = info['specimen_id']
    return cells


def tissue_neighbours(cells, cell_id, radius):
    coords = cells[['X_centroid','Y_centroid']].to_numpy(float)
    ids = cells.CellID.to_numpy()
    index = int(np.flatnonzero(ids == cell_id)[0])
    hits = sorted(i for i in cKDTree(coords).query_ball_point(coords[index],radius) if i != index)
    # A single focal-cell list; proteins and morphology remain associated by ID.
    records = ak.zip({'cell_id':ids[hits], 'distance':np.linalg.norm(coords[hits]-coords[index],axis=1),
        'CD3e':cells.CD3e.to_numpy()[hits], 'CD68':cells.CD68.to_numpy()[hits],
        'area':cells.Area.to_numpy()[hits]})
    return index, hits, ak.unflatten(records,[len(hits)])


def tissue_plot(cells, cell_id, radius, marker, cohort_neighbours=None):
    if cohort_neighbours is None:
        index,hits,neighbours = tissue_neighbours(cells,cell_id,radius)
    else:
        # Reuse the records calculated for the full nested cohort.
        ids = cells.CellID.to_numpy()
        index = int(np.flatnonzero(ids == cell_id)[0])
        lookup = {int(v):i for i,v in enumerate(ids)}
        hits = [lookup[int(v)] for v in ak.to_list(cohort_neighbours.cell_id)]
        neighbours = ak.unflatten(cohort_neighbours,[len(hits)])
    x,y=cells.X_centroid,cells.Y_centroid
    fig=go.Figure(go.Scattergl(x=x,y=y,mode='lines+markers',line={'width':0,'color':'rgba(0,0,0,0)'},customdata=cells.CellID,
        marker={'size':5,'color':cells[marker],'colorscale':'Viridis','showscale':True,
                'colorbar':{'title':marker}},
        hovertemplate='Cell %{customdata}<br>x=%{x:.1f}, y=%{y:.1f}<extra></extra>',name='Loaded cells'))
    fig.add_trace(go.Scattergl(x=x.iloc[hits],y=y.iloc[hits],mode='lines+markers',
        line={'width':0,'color':'rgba(0,0,0,0)'},customdata=cells.CellID.iloc[hits],
        marker={'size':9,'color':'rgba(0,0,0,0)','line':{'color':'#ec9d35','width':1.5}},
        name='Neighbours within radius',hovertemplate='Cell %{customdata}<extra>Neighbour</extra>'))
    fig.add_trace(go.Scattergl(x=[x.iloc[index]],y=[y.iloc[index]],mode='lines+markers',
        line={'width':0,'color':'rgba(0,0,0,0)'},customdata=[int(cells.CellID.iloc[index])],
        marker={'size':13,'color':'#d04e72','symbol':'diamond'},name='Focal cell',
        hovertemplate='Cell %{customdata}<extra>Focal cell</extra>'))
    fig.add_shape(type='circle',x0=x.iloc[index]-radius,x1=x.iloc[index]+radius,
        y0=y.iloc[index]-radius,y1=y.iloc[index]+radius,line={'color':'#d04e72','dash':'dash'})
    fig.update_layout(template='plotly_white',height=600,dragmode='zoom',clickmode='event',
        uirevision=f"{cells.attrs.get('specimen_id',len(cells))}-{cell_id}",title=f'Partial tissue preview · cell {cell_id} · {len(hits)} loaded neighbours',
        xaxis_title='x (source centroid units)',yaxis_title='y (source centroid units)',
        yaxis={'scaleanchor':'x','scaleratio':1},legend={'orientation':'h','y':-.15})
    if cohort_neighbours is not None:
        extent=max(50,radius*1.4)
        fig.update_xaxes(range=[float(x.iloc[index])-extent,float(x.iloc[index])+extent])
        fig.update_yaxes(range=[float(y.iloc[index])-extent,float(y.iloc[index])+extent])
    return fig,neighbours


def build_neighbourhood_cohort(tissues, radius):
    """Build patients -> specimens -> focal cells -> neighbours, without padding.

    Only the per-specimen spatial searches use SciPy. All records and hierarchy
    boundaries are constructed in Awkward; cells from different specimens never mix.
    tissues is a sequence of (preview metadata, measured-cell DataFrame) pairs.
    """
    if not np.isfinite(radius) or radius <= 0:
        raise ValueError('Radius must be finite and positive')
    if not tissues:
        raise ValueError('Select at least one tissue')
    tissues = sorted(tissues, key=lambda t:(t[0]['participant_id'],t[0]['specimen_id']))
    specimen_ids = [info['specimen_id'] for info,_ in tissues]
    if len(set(specimen_ids)) != len(specimen_ids):
        raise ValueError('Each assayed specimen must occur exactly once')
    focal_blocks, cell_counts, participant_ids = [], [], []
    measurement_fields = ('CD3e','CD68','transcript_counts')
    for info,cells in tissues:
        xy = cells[['X_centroid','Y_centroid']].to_numpy(float)
        ids = cells.CellID.to_numpy(dtype=np.int64)
        if not np.isfinite(xy).all() or len(set(ids)) != len(ids):
            raise ValueError('Finite coordinates and unique within-specimen cell IDs required')
        # Query independently per tissue; remove self even when coordinates tie.
        hits = ([sorted(j for j in row if j != i)
                 for i,row in enumerate(cKDTree(xy).query_ball_point(xy,radius))]
                if len(cells) else [])
        counts = np.asarray([len(row) for row in hits],dtype=np.int64)
        flat = np.asarray([j for row in hits for j in row],dtype=np.int64)
        focal_indices = np.repeat(np.arange(len(cells)),counts)
        measured = {}
        for field in measurement_fields:
            values = (cells[field].to_numpy(float) if field in cells
                      else np.full(len(cells),np.nan))
            measured[field] = ak.mask(ak.Array(values),np.isfinite(values))
        records = ak.zip({
            'cell_id':ids[flat],
            'distance':np.linalg.norm(xy[flat]-xy[focal_indices],axis=1),
            **{field:values[flat] for field,values in measured.items()},
            'area':cells.Area.to_numpy(float)[flat],
        },optiontype_outside_record=False)
        focal_blocks.append(ak.zip({
            'cell_id':ids, 'x':xy[:,0], 'y':xy[:,1],
            **measured, 'area':cells.Area.to_numpy(float),
            'neighbours':ak.unflatten(records,counts),
        },depth_limit=1))
        cell_counts.append(len(cells))
        participant_ids.append(info['participant_id'])
    focal_cells = ak.unflatten(ak.concatenate(focal_blocks),np.asarray(cell_counts,dtype=np.int64))
    specimens = ak.zip({
        'specimen_id':ak.Array(specimen_ids),
        'file_id':ak.Array([info['file_id'] for info,_ in tissues]),
        'collection':ak.Array([info.get('collection','Test') for info,_ in tissues]),
        'coordinate_unit':ak.Array([info.get('coordinate_unit','source units') for info,_ in tissues]),
        'focal_cells':focal_cells,
    },depth_limit=1)
    patients = list(dict.fromkeys(participant_ids))
    specimen_counts = np.asarray([participant_ids.count(p) for p in patients],dtype=np.int64)
    return ak.zip({'patient_id':ak.Array(patients),
        'specimens':ak.unflatten(specimens,specimen_counts)},depth_limit=1)


def analyse_cohort(cohort, marker='CD3e', threshold=500):
    """Nested Awkward filtering/reductions; no flattening across tissue boundaries."""
    if marker not in ('CD3e','CD68','transcript_counts') or not np.isfinite(threshold):
        raise ValueError('Choose CD3e/CD68/transcript_counts and a finite intensity threshold')
    neighbours = cohort.specimens.focal_cells.neighbours
    high = neighbours[ak.fill_none(neighbours[marker] >= threshold,False)]
    marker_available = ak.any(~ak.is_none(cohort.specimens.focal_cells[marker],axis=-1),axis=-1)
    cell_marker_available,_ = ak.broadcast_arrays(marker_available,cohort.specimens.focal_cells.cell_id)
    # P x variable S x variable C x variable N -> P x variable S x variable C.
    count = ak.num(neighbours,axis=-1)
    high_count = ak.num(high,axis=-1)
    safe_count = ak.where(count > 0,count,1)
    cell_stats = ak.zip({
        'n_neighbours':count,
        'n_marker_high':ak.mask(high_count,cell_marker_available),
        'fraction_marker_high':ak.mask(high_count/safe_count,(count>0)&cell_marker_available),
        'mean_neighbour_marker':ak.mean(neighbours[marker],axis=-1,mask_identity=True),
        'nearest_marker_high':ak.min(high.distance,axis=-1,mask_identity=True),
    })
    cells = ak.with_field(cohort.specimens.focal_cells,cell_stats,'statistics')
    # Reduce only focal cells: P x variable S. Empty specimens retain None means.
    summaries = ak.zip({
        'n_focal_cells':ak.num(cells.cell_id,axis=-1),
        'n_empty_neighbourhoods':ak.sum(count==0,axis=-1),
        'mean_n_neighbours':ak.mean(count,axis=-1,mask_identity=True),
        'min_n_neighbours':ak.min(count,axis=-1,mask_identity=True),
        'max_n_neighbours':ak.max(count,axis=-1,mask_identity=True),
        'mean_fraction_marker_high':ak.mean(cell_stats.fraction_marker_high,axis=-1,mask_identity=True),
        'mean_neighbour_marker':ak.mean(cell_stats.mean_neighbour_marker,axis=-1,mask_identity=True),
        'n_without_marker_high':ak.mask(ak.sum(high_count==0,axis=-1),marker_available),
    })
    specimens = ak.with_field(cohort.specimens,cells,'focal_cells')
    specimens = ak.with_field(specimens,summaries,'statistics')
    result = ak.with_field(cohort,specimens,'specimens')
    # Each specimen has equal weight within a patient; do not pool its cells.
    patient_stats = ak.zip({
        'n_specimens':ak.num(specimens.specimen_id,axis=-1),
        'mean_specimen_n_neighbours':ak.mean(summaries.mean_n_neighbours,axis=-1,mask_identity=True),
        'mean_specimen_fraction_marker_high':ak.mean(summaries.mean_fraction_marker_high,axis=-1,mask_identity=True),
    })
    return ak.with_field(result,patient_stats,'statistics')


def specimen_statistics(cohort):
    """Flatten only the final report; preserve explicit IDs through broadcasting."""
    patient_ids,_ = ak.broadcast_arrays(cohort.patient_id,cohort.specimens.specimen_id)
    stats = ak.with_field(cohort.specimens.statistics,patient_ids,'patient_id')
    stats = ak.with_field(stats,cohort.specimens.specimen_id,'specimen_id')
    stats = ak.with_field(stats,cohort.specimens.collection,'collection')
    stats = ak.with_field(stats,cohort.specimens.coordinate_unit,'coordinate_unit')
    return ak.flatten(stats,axis=1)


def cohort_comparison_plot(cohort, metric='n_neighbours'):
    """Render precomputed Awkward cell statistics, one distribution per specimen."""
    if metric not in ak.fields(cohort.specimens.focal_cells.statistics):
        raise ValueError('Unknown cell metric')
    from plotly.subplots import make_subplots
    collections = list(dict.fromkeys(ak.to_list(ak.flatten(cohort.specimens.collection,axis=1))))
    fig=make_subplots(rows=1,cols=len(collections),subplot_titles=collections,horizontal_spacing=.15)
    # Separate platforms/units into different panels; raw signals are not pooled.
    for patient in cohort:
        for specimen in patient.specimens:
            values = ak.drop_none(specimen.focal_cells.statistics[metric],axis=0)
            col = collections.index(str(specimen.collection))+1
            fig.add_trace(go.Box(y=ak.to_numpy(values),name=f'{patient.patient_id} / {specimen.specimen_id}',
                                boxpoints=False,boxmean=True),row=1,col=col)
    fig.update_layout(template='plotly_white',height=520,
        title=f'Loaded tissue previews · {metric} · platforms shown separately',
        showlegend=False,margin={'b':160})
    fig.update_yaxes(title_text=metric)
    return fig
