"""Plotly views of real IMC cells, with persistent zoom and cell-ID hover."""
import awkward as ak
import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from biology_figures import COLORS


def points(fig, data, indices, name, color, row=1, col=1, size=5, symbol='circle', showlegend=True):
    indices = np.asarray(indices, dtype=int)
    xy = np.asarray(data.obsm['spatial'])[indices]
    custom = np.column_stack([data.obs_names[indices], data.obs['cell type'].astype(str).to_numpy()[indices]])
    fig.add_trace(go.Scattergl(x=xy[:, 0], y=xy[:, 1], mode='markers', name=name,
        legendgroup=name, showlegend=showlegend,
        marker={'size': size, 'color': color, 'symbol': symbol}, customdata=custom,
        hovertemplate='Cell %{customdata[0]}<br>%{customdata[1]}<br>x=%{x:.1f}, y=%{y:.1f}<extra>%{fullData.name}</extra>'), row=row, col=col)


def local_panel(fig, data, focal_index, records, radius, col, legend=True, pairs=False):
    xy = np.asarray(data.obsm['spatial'])
    centre = xy[focal_index]
    points(fig, data, np.arange(len(data)), 'Tissue context', '#d1d7db', col=col, size=3, showlegend=legend)
    ids = {str(v): i for i, v in enumerate(data.obs_names)}
    for kind in ['Tumour', 'T cells', 'Macrophages', 'Other cells']:
        selected = [ids[str(r.cell_id)] for r in records if
                    (str(r.cell_type) == kind if kind != 'Other cells' else str(r.cell_type) not in COLORS)]
        points(fig, data, selected, kind, COLORS.get(kind, '#858e96'), col=col, size=7, showlegend=legend)
    if pairs:
        t = records[records.cell_type == 'T cells']
        m = records[records.cell_type == 'Macrophages']
        pairs_array = ak.cartesian({'t': t, 'm': m}, axis=0)
        xs, ys = [], []
        for p in pairs_array:
            xs.extend([float(p.t.x), float(p.m.x), None]); ys.extend([float(p.t.y), float(p.m.y), None])
        fig.add_trace(go.Scattergl(x=xs, y=ys, mode='lines', name='T cell–macrophage pairs',
            line={'color': 'rgba(66,127,189,0.3)', 'width': 1}, hoverinfo='skip'), row=1, col=col)
    points(fig, data, [focal_index], 'Focal tumour cell', '#111111', col=col, size=13, symbol='diamond', showlegend=legend)
    fig.add_shape(type='circle', x0=centre[0]-radius, x1=centre[0]+radius,
        y0=centre[1]-radius, y1=centre[1]+radius, line={'dash':'dash', 'color':'#758892'}, row=1, col=col)
    fig.update_xaxes(range=[centre[0]-125, centre[0]+125], title_text='x (dataset units)', row=1, col=col)
    fig.update_yaxes(range=[centre[1]-125, centre[1]+125], title_text='y (dataset units)',
                     scaleanchor='x' if col == 1 else f'x{col}', scaleratio=1, row=1, col=col)


def style(fig, key):
    fig.update_layout(template='plotly_white', height=620, dragmode='zoom',
        uirevision=key, legend={'orientation':'h', 'y':-.18}, margin={'t':65,'b':130})
    return fig


def neighbourhood_view(data, focal, neighbours, radius, selected_rows):
    titles = [f'Cell {data.obs_names[focal[r]]}: {len(neighbours[r])} neighbours' for r in selected_rows]
    fig = make_subplots(rows=1, cols=2, subplot_titles=titles, horizontal_spacing=.12)
    for col, row in enumerate(selected_rows,1):
        local_panel(fig, data, int(focal[row]), neighbours[row], radius, col, legend=col == 1)
    # Changing radius preserves zoom; choosing different focal cells recentres it.
    return style(fig, 'neighbourhood-'+'-'.join(map(str,selected_rows)))


def tissue_view(data, focal, neighbours, metrics, radius, selected_row):
    n = metrics['nearest_tcell']
    fig = make_subplots(rows=1, cols=2, horizontal_spacing=.12, subplot_titles=[
        f'Tissue · radius {radius:g}',
        f'Cell {data.obs_names[focal[selected_row]]} · {metrics["n_tcell_macrophage_pairs"][selected_row]} pairs'])
    points(fig,data,np.arange(len(data)),'Tissue context','#d1d7db',size=3)
    for label,mask,color in [('T cell ≤40 units',np.isfinite(n)&(n<=40),'#227f7c'),
        ('T cell >40 units',np.isfinite(n)&(n>40),'#daa448'),
        ('No T cell in radius',np.isnan(n),'#b45169')]:
        points(fig,data,focal[mask],label,color,size=5)
    local_panel(fig,data,int(focal[selected_row]),neighbours[selected_row],radius,2,pairs=True)
    points(fig,data,[int(focal[selected_row])],'Selected focal cell','#111111',size=12,symbol='diamond')
    fig.update_xaxes(title_text='x (dataset units)',row=1,col=1)
    fig.update_yaxes(title_text='y (dataset units)',scaleanchor='x',scaleratio=1,row=1,col=1)
    return style(fig, f'tissue-{selected_row}')
