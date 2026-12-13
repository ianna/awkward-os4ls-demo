"""Editable Matplotlib recreations of the document's three schematic figures."""
import awkward as ak
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyBboxPatch
from matplotlib.lines import Line2D

COLORS = {'Tumour': '#c75872', 'T cells': '#427fbd',
          'Macrophages': '#d99a3e', 'Fibroblasts': '#9876b8'}
INK = '#193e4e'


def schematic_neighbours(radius=65):
    rows = [
        [('T cells', -.63, .63), ('T cells', .78, -.20),
         ('Macrophages', .63, .60), ('Macrophages', -.75, -.34),
         ('Fibroblasts', .12, -.81)],
        [('T cells', -.63, .59), ('Macrophages', .66, -.45)],
    ]
    array = ak.Array([[{'cell_type': t, 'x': x, 'y': y,
                       'distance': float(np.hypot(x, y))} for t, x, y in row] for row in rows])
    return array[array.distance <= radius / 65]


def draw_cell(ax, x, y, kind, size=190):
    color = COLORS[kind]
    ax.scatter([x], [y], s=size * 3.8, c=color, alpha=.20,
               edgecolors=color, linewidths=2, zorder=3)
    ax.scatter([x], [y], s=size * .45, c=color, edgecolors='none', zorder=4)


def neighbourhood_panel(ax, records, radius=65, context=None):
    ax.add_patch(Circle((0, 0), radius / 65, facecolor='#f4f8f8', edgecolor='#758892',
                        linestyle='--', linewidth=2))
    if context is not None:
        for r in ak.to_list(context):
            ax.scatter(r['x'], r['y'], s=50, color='#cbd3d6', alpha=.6)
    draw_cell(ax, 0, 0, 'Tumour', 260)
    for r in ak.to_list(records):
        draw_cell(ax, r['x'], r['y'], r['cell_type'], 150)
    ax.set(xlim=(-1.95, 1.95), ylim=(-1.95, 1.95), aspect='equal')
    ax.axis('off')


def figure1(radius=65):
    neighbours = schematic_neighbours(radius)
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.1))
    for i, ax in enumerate(axes):
        neighbourhood_panel(ax, neighbours[i], radius, schematic_neighbours(120)[i])
        ax.set_title(f'Cell {"AB"[i]}: {len(neighbours[i])} neighbours',
                     y=-.02, fontsize=19, color=INK, weight='bold')
    fig.text(.5, .55, f'Radius: {radius:g}\nDifferent list lengths', ha='center',
             va='center', fontsize=17, color='#758892')
    handles = [Line2D([], [], marker='o', linestyle='', color=c, label=t,
                      markersize=10) for t, c in COLORS.items()]
    fig.legend(handles=handles, loc='lower center', ncol=4, frameon=False)
    fig.subplots_adjust(bottom=.19, top=.98, wspace=.65)
    return fig


def figure2(data, focal, neighbours, metrics, radius):
    fig, axes = plt.subplots(1, 2, figsize=(13, 6.2), gridspec_kw={'width_ratios': [1.3, 1]})
    coords = np.asarray(data.obsm['spatial'])
    samples = data.obs['sample_id'].astype(str).to_numpy()
    sample = samples[focal[0]]
    bg = (samples == sample) & (np.arange(data.n_obs) != 0)
    axes[0].scatter(*coords[bg].T, s=28, c='#cbd3d6', alpha=.65)
    nearest = metrics['nearest_tcell']
    valid = nearest[np.isfinite(nearest)]
    threshold = float(np.median(valid)) if len(valid) else radius / 2
    categories = np.where(np.isnan(nearest), 'no T cell within radius',
                          np.where(nearest <= threshold, 'near', 'farther'))
    for label, color in [('near', '#227f7c'), ('farther', '#daa448'),
                         ('no T cell within radius', '#b45169')]:
        mask = (samples[focal] == sample) & (categories == label)
        # Keep the deliberately isolated cell visible in a separate annotation.
        visible = mask & (focal != 0)
        axes[0].scatter(*coords[focal[visible]].T, s=48, color=color, label=label)
    axes[0].set_title(f'A | Nearest T cell · radius {radius:g}', loc='left', color='#007e82', weight='bold')
    axes[0].set_aspect('equal')
    axes[0].set(xlabel='x (arbitrary units)', ylabel='y (arbitrary units)')
    axes[0].legend(loc='upper center', bbox_to_anchor=(.5, -.26), fontsize=8, ncol=2)
    axes[0].text(0, -.21, f'Near: distance ≤ {threshold:.1f}; isolated cell outside view',
                 transform=axes[0].transAxes, fontsize=9, color=INK)
    records = schematic_neighbours(radius)[0]
    neighbourhood_panel(axes[1], records, radius, schematic_neighbours(120)[0])
    immune = records[(records.cell_type == 'T cells') | (records.cell_type == 'Macrophages')]
    pairs = ak.combinations(immune, 2, axis=0, fields=['a', 'b'])
    pairs = pairs[pairs.a.cell_type != pairs.b.cell_type]
    for pair in pairs:
        axes[1].plot([pair.a.x, pair.b.x], [pair.a.y, pair.b.y], color='#427fbd', alpha=.75, zorder=2)
    axes[1].set_title('B | Compare neighbours within a list', color='#007e82', weight='bold')
    axes[1].text(.5, -.02, f'{int(ak.sum(records.cell_type == "T cells"))} T cells × '
                      f'{int(ak.sum(records.cell_type == "Macrophages"))} macrophages = {len(pairs)} pairs',
                 transform=axes[1].transAxes, ha='center', color=INK, fontsize=13)
    fig.subplots_adjust(bottom=.32, wspace=.35, top=.88)
    return fig


def figure3():
    fig, ax = plt.subplots(figsize=(13, 6.5))
    ax.set(xlim=(0, 13), ylim=(0, 6.5)); ax.axis('off')

    def box(x, y, text, width, color='#758892', height=.58):
        ax.add_patch(FancyBboxPatch((x-width/2, y-height/2), width, height,
            boxstyle='round,pad=0.03,rounding_size=0.10', facecolor='#f4f7f7',
            edgecolor=color, linewidth=2, zorder=2))
        ax.text(x, y, text, ha='center', va='center', color=INK, fontsize=16, zorder=3)

    def link(x1, y1, x2, y2):
        ax.plot([x1, x2], [y1, y2], color='#98aab1', linewidth=1.8, zorder=1)

    box(6.5, 6.05, 'Cancer cohort', 2.8, '#007e82')
    biopsy_x = [[1.5, 2.6], [5.4, 6.5, 7.6], [10.8]]
    cell_counts = [[4, 2], [2, 3, 4], [3]]
    for patient, x in enumerate([2.1, 6.5, 10.8]):
        link(6.5, 5.75, x, 5.1)
        box(x, 4.8, f'Patient {"ABC"[patient]}', 2.2)
        for bx, count in zip(biopsy_x[patient], cell_counts[patient]):
            link(x, 4.5, bx, 4.0)
            box(bx, 3.7, 'Biopsy', .92, '#9876b8', .52)
            for cx in np.linspace(bx-.27, bx+.27, count):
                link(bx, 3.4, cx, 2.85)
                ax.scatter(cx, 2.85, s=95, color='#007e82', alpha=.25)
                ax.scatter(cx, 2.85, s=18, color='#007e82')
    ax.text(6.5, 2.4, 'Variable numbers of biopsies and cells per patient', ha='center',
            fontsize=16, color='#758892')
    for x, title, desc, color in zip([1.7, 4.9, 8.1, 11.3],
        ['Proteins', 'RNA molecules', 'Cell boundaries', 'Neighbours'],
        ['expression vectors', 'variable detections', 'variable vertices', 'variable records'],
        ['#007e82', '#427fbd', '#9876b8', '#d99a3e']):
        link(6.5, 2.12, x, 1.7)
        box(x, 1.35, title, 2.85, color, .66)
        ax.text(x, .72, desc, ha='center', fontsize=13, color='#758892')
    ax.text(6.5, .15, 'Link modalities only at the biological resolution supported by the measurements.',
            ha='center', color=INK, fontsize=13)
    fig.tight_layout()
    return fig


def real_neighbourhood_panel(ax, data, focal_index, records, radius, view_radius=125):
    coords = np.asarray(data.obsm['spatial'])
    centre = coords[focal_index]
    context = np.linalg.norm(coords-centre, axis=1) <= view_radius
    ax.scatter(*coords[context].T, s=12, c='#cbd3d6', alpha=.6)
    ax.add_patch(Circle(centre, radius, fill=False, edgecolor='#758892', linestyle='--', linewidth=2))
    for record in records:
        ax.scatter(record.x, record.y, s=34, c=COLORS.get(str(record.cell_type), '#a1a8ab'))
    ax.scatter(*centre, s=110, c=COLORS['Tumour'], edgecolors='black', zorder=5)
    ax.set(xlim=(centre[0]-view_radius, centre[0]+view_radius),
           ylim=(centre[1]-view_radius, centre[1]+view_radius), aspect='equal')
    ax.set_xlabel('x (dataset units)'); ax.set_ylabel('y (dataset units)')


def real_figure1(data, focal, neighbours, radius, selected_rows):
    fig, axes = plt.subplots(1, 2, figsize=(12, 5), layout='constrained')
    for ax, row in zip(axes, selected_rows):
        real_neighbourhood_panel(ax, data, focal[row], neighbours[row], radius)
        ax.set_title(f'Cell {data.obs_names[focal[row]]}: {len(neighbours[row])} neighbours', color=INK)
    handles = [Line2D([], [], marker='o', linestyle='', color=c, label=t)
               for t, c in list(COLORS.items())[:3]]
    handles += [Line2D([], [], marker='o', linestyle='', color='#a1a8ab', label='Other cells'),
                Line2D([], [], marker='o', linestyle='', color='#cbd3d6', label='Tissue context'),
                Line2D([], [], marker='o', linestyle='', color=COLORS['Tumour'],
                       markeredgecolor='black', label='Focal tumour cell')]
    fig.legend(handles=handles, loc='outside lower center', ncol=3, frameon=False)
    fig.suptitle(f'Real IMC tissue · radius {radius:g} · selected focal cells', color=INK)
    return fig


def real_figure2(data, focal, neighbours, metrics, radius, selected_row):
    fig, axes = plt.subplots(1, 2, figsize=(13, 6), layout='constrained')
    coords = np.asarray(data.obsm['spatial'])
    axes[0].scatter(*coords.T, c='#d0d6d9', s=3)
    nearest = metrics['nearest_tcell']
    # Fixed visual threshold keeps categories comparable as radius changes.
    for label, mask, color in [
        ('≤40 dataset units', np.isfinite(nearest) & (nearest <= 40), '#227f7c'),
        ('>40 dataset units', np.isfinite(nearest) & (nearest > 40), '#daa448'),
        ('no T cell within radius', np.isnan(nearest), '#b45169')]:
        axes[0].scatter(*coords[focal[mask]].T, s=5, c=color, label=label)
    axes[0].set(aspect='equal', xlabel='x (dataset units)', ylabel='y (dataset units)',
                title=f'A | Nearest T cell · radius {radius:g}')
    axes[0].legend(loc='upper center', bbox_to_anchor=(.5, -.12), markerscale=2, fontsize=8)
    records = neighbours[selected_row]
    real_neighbourhood_panel(axes[1], data, focal[selected_row], records, radius)
    immune = records[(records.cell_type == 'T cells') | (records.cell_type == 'Macrophages')]
    pairs = ak.combinations(immune, 2, axis=0, fields=['a', 'b'])
    pairs = pairs[pairs.a.cell_type != pairs.b.cell_type]
    for pair in pairs:
        axes[1].plot([pair.a.x, pair.b.x], [pair.a.y, pair.b.y], color='#427fbd', alpha=.35, linewidth=.8)
    axes[1].set_title(f'B | Cell {data.obs_names[focal[selected_row]]} · {len(pairs)} immune pairs')
    fig.suptitle('Jackson et al. IMC subset · descriptive spatial analysis', color=INK)
    return fig
