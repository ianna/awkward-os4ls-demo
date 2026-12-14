"""Clickable overview derived from actual nested Awkward records."""
import awkward as ak
import plotly.graph_objects as go


def hierarchy_nodes(cohort, previews, cells_per_specimen=3):
    """Full counts, bounded representative branches; never fabricate cells.

    Neighbour counts are list memberships (a cell can neighbour many focal cells),
    not counts of distinct people or unique cells in a specimen.
    """
    labels = {p['specimen_id']:p['label'] for p in previews}
    nodes, edges = [], []

    def add(kind,x,y,label,patient,specimen,cell_id,counts):
        node_id=f'node-{len(nodes)}'
        nodes.append({'node_id':node_id,'kind':kind,'x':x,'y':y,'label':label,
                      'patient_id':patient,'specimen_id':specimen,
                      'preview_label':labels[specimen],'cell_id':int(cell_id),**counts})
        return node_id

    lane = 0
    for patient in cohort:
        patient_specimens = list(patient.specimens)
        if not patient_specimens:
            continue
        first = next((s for s in patient_specimens if len(s.focal_cells)),None)
        if first is None:
            continue
        n_cells=int(ak.sum(ak.num(patient.specimens.focal_cells.cell_id,axis=1)))
        n_memberships=int(ak.sum(ak.num(patient.specimens.focal_cells.neighbours.cell_id,axis=2)))
        patient_y=lane+(len(patient_specimens)-1)*2
        patient_id=add('patient',0,patient_y,str(patient.patient_id),str(patient.patient_id),
            str(first.specimen_id),int(first.focal_cells.cell_id[0]),
            {'n_specimens':len(patient_specimens),'n_cells':n_cells,'n_neighbours':n_memberships})
        for specimen in patient_specimens:
            cells=specimen.focal_cells
            counts=ak.num(cells.neighbours.cell_id,axis=1)
            if not len(cells):
                lane += 4
                continue
            selected=list(dict.fromkeys([0,int(ak.argmax(counts)),len(cells)//2]))[:cells_per_specimen]
            specimen_y=lane
            specimen_id=add('specimen',1,specimen_y,labels[str(specimen.specimen_id)],
                str(patient.patient_id),str(specimen.specimen_id),int(cells.cell_id[selected[0]]),
                {'n_specimens':1,'n_cells':len(cells),'n_neighbours':int(ak.sum(counts))})
            edges.append((patient_id,specimen_id))
            for j,index in enumerate(selected):
                cell=cells[index]
                y=lane+(j-(len(selected)-1)/2)*.95
                cell_node=add('focal cell',2,y,f'Cell {int(cell.cell_id)}',str(patient.patient_id),
                    str(specimen.specimen_id),int(cell.cell_id),
                    {'n_specimens':1,'n_cells':1,'n_neighbours':len(cell.neighbours)})
                edges.append((specimen_id,cell_node))
                neighbours_node=add('neighbours',3,y,f'{len(cell.neighbours)} neighbours',str(patient.patient_id),
                    str(specimen.specimen_id),int(cell.cell_id),
                    {'n_specimens':1,'n_cells':1,'n_neighbours':len(cell.neighbours)})
                edges.append((cell_node,neighbours_node))
            lane += 4
    return nodes,edges


def hierarchy_figure(cohort,previews):
    nodes,edges=hierarchy_nodes(cohort,previews)
    positions={n['node_id']:n for n in nodes}
    xs,ys=[],[]
    for a,b in edges:
        xs.extend([positions[a]['x'],positions[b]['x'],None])
        ys.extend([positions[a]['y'],positions[b]['y'],None])
    fig=go.Figure(go.Scatter(x=xs,y=ys,mode='lines',line={'color':'#b5c3ca','width':1.5},
                            hoverinfo='skip',showlegend=False))
    colors={'patient':'#126c73','specimen':'#9570b2','focal cell':'#437eb1','neighbours':'#d69737'}
    text=[]
    for n in nodes:
        if n['kind']=='patient':
            label=f"{n['label']}<br>{n['n_specimens']} specimens · {n['n_cells']:,} focal cells<br>{n['n_neighbours']:,} neighbour memberships"
        elif n['kind']=='specimen':
            label=f"{n['label']}<br>{n['n_cells']:,} focal cells<br>{n['n_neighbours']:,} neighbour memberships"
        elif n['kind']=='focal cell':
            label=f"{n['label']}<br>{n['n_neighbours']} neighbours"
        else:
            label=n['label']
        text.append(label)
    fig.add_trace(go.Scatter(x=[n['x'] for n in nodes],y=[n['y'] for n in nodes],mode='lines+markers+text',line={'width':0,'color':'rgba(0,0,0,0)'},
        marker={'size':18,'color':[colors[n['kind']] for n in nodes]},text=text,
        textposition='bottom center',textfont={'size':11},customdata=[n['node_id'] for n in nodes],
        hovertext=[f"{n['kind']}<br>{n['patient_id']}<br>{n['specimen_id']}<br>Inspect cell {n['cell_id']}" for n in nodes],
        hovertemplate='%{hovertext}<extra>Click to open tissue</extra>',showlegend=False,
        selected={'marker':{'size':23,'opacity':1}},unselected={'marker':{'opacity':.7}}))
    for x,title in enumerate(['Patients','Assayed specimens','Focal cells (examples)','Neighbours (list size)']):
        fig.add_annotation(x=x,y=1.1,yref='paper',text=f'<b>{title}</b>',showarrow=False)
    fig.update_layout(template='plotly_white',width=1150,height=max(800,len(cohort)*260),clickmode='event+select',
        dragmode=False,margin={'l':80,'r':80,'t':65,'b':80},
        xaxis={'visible':False,'range':[-.45,3.45]},
        yaxis={'visible':False,'autorange':'reversed'},uirevision='real-cohort-hierarchy')
    return fig,nodes


def resolve_hierarchy_selection(points,nodes):
    """Resolve only IDs emitted by this diagram; preserve specimen-scoped IDs."""
    lookup={n['node_id']:n for n in nodes}
    for point in reversed(points or []):
        key=point.get('customdata')
        if isinstance(key,(list,tuple)):
            key=key[0] if key else None
        if isinstance(key,str) and key in lookup:
            return lookup[key]
        # marimo's Plotly adapter returns coordinates/indices for line clicks;
        # customdata is not guaranteed in its serialized selection payload.
        index = point.get('pointIndex',point.get('pointNumber'))
        if point.get('curveNumber') == 1 and isinstance(index,int) and 0 <= index < len(nodes):
            return nodes[index]
    return None
