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
    coords = cells[['X_centroid','Y_centroid']].to_numpy(float)
    if not np.isfinite(coords).all() or not cells.CellID.is_unique:
        raise ValueError('Invalid cell coordinates or duplicate cell IDs')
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


def tissue_plot(cells, cell_id, radius, marker):
    index,hits,neighbours = tissue_neighbours(cells,cell_id,radius)
    x,y=cells.X_centroid,cells.Y_centroid
    fig=go.Figure(go.Scattergl(x=x,y=y,mode='markers',customdata=cells.CellID,
        marker={'size':5,'color':cells[marker],'colorscale':'Viridis','showscale':True,
                'colorbar':{'title':marker}},
        hovertemplate='Cell %{customdata}<br>x=%{x:.1f}, y=%{y:.1f}<extra></extra>',name='Loaded cells'))
    fig.add_trace(go.Scattergl(x=x.iloc[hits],y=y.iloc[hits],mode='markers',
        marker={'size':9,'color':'rgba(0,0,0,0)','line':{'color':'#ec9d35','width':1.5}},
        name='Neighbours within radius',hoverinfo='skip'))
    fig.add_trace(go.Scattergl(x=[x.iloc[index]],y=[y.iloc[index]],mode='markers',
        marker={'size':13,'color':'#d04e72','symbol':'diamond'},name='Focal cell'))
    fig.add_shape(type='circle',x0=x.iloc[index]-radius,x1=x.iloc[index]+radius,
        y0=y.iloc[index]-radius,y1=y.iloc[index]+radius,line={'color':'#d04e72','dash':'dash'})
    fig.update_layout(template='plotly_white',height=600,dragmode='zoom',
        uirevision=f'{len(cells)}-{cell_id}',title=f'Partial tissue preview · cell {cell_id} · {len(hits)} loaded neighbours',
        xaxis_title='x (source centroid units)',yaxis_title='y (source centroid units)',
        yaxis={'scaleanchor':'x','scaleratio':1},legend={'orientation':'h','y':-.15})
    return fig,neighbours
