"""Expandable, paginated views of the real nested Awkward cohort."""
import copy
import awkward as ak
import plotly.graph_objects as go

PAGE_SIZE = 10


def initial_hierarchy_state():
    return {'expanded': [], 'pages': {}, 'selected': None}


def apply_hierarchy_action(state, node):
    """Pure state transition; IDs include specimen and focal-cell scope."""
    result = copy.deepcopy(state)
    if not node:
        return result
    if node['kind'] == 'page':
        result['pages'][node['page_key']] = node['page']
    else:
        if node.get('expandable'):
            expanded = set(result['expanded'])
            if node['node_id'] in expanded:
                expanded.remove(node['node_id'])
            else:
                expanded.add(node['node_id'])
            result['expanded'] = sorted(expanded)
        if node.get('cell_id') is not None:
            result['selected'] = {k:node[k] for k in
                ('patient_id','specimen_id','preview_label','cell_id','kind')}
    return result


def hierarchy_nodes(cohort, previews, state=None, search='', page_size=PAGE_SIZE):
    """Enumerate real branches on demand; all cells/neighbours are reachable.

    Counts always refer to the full loaded arrays. Search filters focal IDs;
    pagination bounds rendering, not the underlying analysis.
    """
    if page_size < 1:
        raise ValueError('Page size must be positive')
    state = state or initial_hierarchy_state()
    expanded = set(state['expanded'])
    labels = {p['specimen_id']:p['label'] for p in previews}
    nodes,edges=[],[]
    leaf_y=0

    def add(kind,key,x,label,patient,specimen,cell_id,counts,expandable=False,**extra):
        node={'node_id':key,'kind':kind,'x':x,'y':0,'label':label,
              'patient_id':patient,'specimen_id':specimen,'preview_label':labels.get(specimen),
              'cell_id':int(cell_id) if cell_id is not None else None,
              'expandable':expandable,'expanded':key in expanded,**counts,**extra}
        nodes.append(node)
        return node

    def finish(node,children):
        nonlocal leaf_y
        if children:
            node['y']=(children[0]['y']+children[-1]['y'])/2
            edges.extend((node['node_id'],child['node_id']) for child in children)
        else:
            node['y']=leaf_y
            leaf_y+=1
        return node

    def page_nodes(items,key,parent,x,make_child):
        page=max(0,min(int(state['pages'].get(key,0)),max(0,(len(items)-1)//page_size)))
        children=[]
        def nav(label,target):
            node=add('page',f'{key}/page/{target}',x,label,parent['patient_id'],parent['specimen_id'],
                     None,{},page_key=key,page=target)
            return finish(node,[])
        if page:
            children.append(nav('← Previous',page-1))
        children.extend(make_child(item) for item in items[page*page_size:(page+1)*page_size])
        if (page+1)*page_size < len(items):
            children.append(nav(f'Next → ({page*page_size+1}–{min((page+1)*page_size,len(items))} of {len(items):,})',page+1))
        return children

    for patient in cohort:
        pid=str(patient.patient_id)
        specimens=list(patient.specimens)
        first=next((s for s in specimens if len(s.focal_cells)),None)
        sid=str(first.specimen_id) if first is not None else str(specimens[0].specimen_id) if specimens else ''
        cell_id=int(first.focal_cells.cell_id[0]) if first is not None else None
        pn=add('patient',f'patient/{pid}',0,pid,pid,sid,cell_id,
               {'n_specimens':len(specimens),
                'n_cells':int(ak.sum(ak.num(patient.specimens.focal_cells.cell_id,axis=1))),
                'n_neighbours':int(ak.sum(ak.num(patient.specimens.focal_cells.neighbours.cell_id,axis=2)))},bool(specimens))
        specimen_nodes=[]
        if pn['expanded']:
            for specimen in specimens:
                sid=str(specimen.specimen_id)
                cells=specimen.focal_cells
                sn=add('specimen',f'specimen/{sid}',1,labels.get(sid,sid),pid,sid,
                    int(cells.cell_id[0]) if len(cells) else None,
                    {'n_specimens':1,'n_cells':len(cells),
                     'n_neighbours':int(ak.sum(ak.num(cells.neighbours.cell_id,axis=1)))},bool(len(cells)))
                cell_nodes=[]
                if sn['expanded']:
                    indices=[i for i,cid in enumerate(ak.to_list(cells.cell_id)) if search.strip() in str(cid)]
                    sn['n_matches']=len(indices)
                    def make_cell(index):
                        cell=cells[index]
                        cid=int(cell.cell_id)
                        cn=add('focal cell',f'cell/{sid}/{cid}',2,f'Cell {cid}',pid,sid,cid,
                            {'n_specimens':1,'n_cells':1,'n_neighbours':len(cell.neighbours)},bool(len(cell.neighbours)))
                        neighbours=[]
                        if cn['expanded']:
                            def make_neighbour(neighbour):
                                nid=int(neighbour.cell_id)
                                nn=add('neighbour',f'neighbour/{sid}/{cid}/{nid}',3,f'Cell {nid}',pid,sid,nid,
                                    {'n_specimens':1,'n_cells':1,'n_neighbours':0},
                                    parent_focal_id=cid,distance=float(neighbour.distance))
                                return finish(nn,[])
                            neighbours=page_nodes(list(cell.neighbours),cn['node_id'],cn,3,make_neighbour)
                        return finish(cn,neighbours)
                    cell_nodes=page_nodes(indices,sn['node_id'],sn,2,make_cell)
                specimen_nodes.append(finish(sn,cell_nodes))
        finish(pn,specimen_nodes)
    return nodes,edges


def hierarchy_figure(cohort,previews,state=None,search=''):
    state=state or initial_hierarchy_state()
    nodes,edges=hierarchy_nodes(cohort,previews,state,search)
    positions={n['node_id']:n for n in nodes}
    xs,ys=[],[]
    for a,b in edges:
        xs.extend([positions[a]['x'],positions[b]['x'],None])
        ys.extend([positions[a]['y'],positions[b]['y'],None])
    fig=go.Figure(go.Scatter(x=xs,y=ys,mode='lines',line={'color':'#b5c3ca','width':1.5},
                            hoverinfo='skip',showlegend=False))
    colors={'patient':'#126c73','specimen':'#9570b2','focal cell':'#437eb1','neighbour':'#d69737','page':'#75848c'}
    text=[]
    for n in nodes:
        prefix=('− ' if n['expanded'] else '+ ') if n['expandable'] else ''
        label=prefix+n['label']
        if n['kind']=='patient':
            label+=f"<br>{n['n_specimens']} specimens · {n['n_cells']:,} cells<br>{n['n_neighbours']:,} memberships"
        elif n['kind']=='specimen':
            label+=f"<br>{n['n_cells']:,} focal cells · {n['n_neighbours']:,} memberships"
            if 'n_matches' in n:
                label+=f"<br>{n['n_matches']:,} matching cell IDs"
        elif n['kind']=='focal cell':
            label+=f"<br>{n['n_neighbours']} neighbours"
        elif n['kind']=='neighbour':
            label+=f"<br>distance {n['distance']:.2f}"
        text.append(label)
    # A line-capable trace is required for single-click events in marimo 0.26.
    fig.add_trace(go.Scatter(x=[n['x'] for n in nodes],y=[n['y'] for n in nodes],
        mode='lines+markers+text',line={'width':0,'color':'rgba(0,0,0,0)'},
        marker={'size':18,'color':[colors[n['kind']] for n in nodes],
                'symbol':['diamond' if n['kind']=='page' else 'circle' for n in nodes]},
        text=text,textposition='middle right',textfont={'size':11},customdata=[n['node_id'] for n in nodes],
        hovertext=[f"{n['kind']}<br>{n['patient_id']}<br>{n['specimen_id']}" for n in nodes],
        hovertemplate='%{hovertext}<extra>Click to expand / highlight</extra>',showlegend=False))
    for x,title in enumerate(['Patients','Assayed specimens','Focal cells','Individual neighbours']):
        fig.add_annotation(x=x,y=1.08,yref='paper',text=f'<b>{title}</b>',showarrow=False)
    fig.update_layout(template='plotly_white',width=1320,height=max(470,int(max([n['y'] for n in nodes],default=0)*62+170)),
        clickmode='event',dragmode=False,margin={'l':35,'r':200,'t':65,'b':50},
        xaxis={'visible':False,'range':[-.15,3.65]},
        yaxis={'visible':False,'autorange':'reversed'},uirevision='expandable-real-hierarchy')
    return fig,nodes


def resolve_hierarchy_selection(points,nodes):
    lookup={n['node_id']:n for n in nodes}
    for point in reversed(points or []):
        key=point.get('customdata')
        if isinstance(key,(list,tuple)):
            key=key[0] if key else None
        if isinstance(key,str) and key in lookup:
            return lookup[key]
        index=point.get('pointIndex',point.get('pointNumber'))
        if point.get('curveNumber')==1 and isinstance(index,int) and 0<=index<len(nodes):
            return nodes[index]
    return None
