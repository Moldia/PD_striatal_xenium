"""
Prototype for reviewer-response figure: multi-panel spatial maps of glial subtypes.
Run with: PYTHONNOUSERSITE=1 /home/icb/sergio.salas/miniconda3/envs/troutpy2/bin/python prototype_glial_figure.py
"""
import matplotlib
# public repository: raw brain-bank donor IDs are looked up in the private key config/donor_codes.tsv (docs/DONOR_IDS.md)
import csv as _csv, pathlib as _pl
_key = next(p / 'config' / 'donor_codes.tsv' for p in _pl.Path(__file__).resolve().parents if (p / 'config' / 'donor_codes.tsv').exists())
raw = {r['code']: r['raw_id'] for r in _csv.DictReader(open(_key), delimiter='\t')}.__getitem__
matplotlib.use("Agg")
# Illustrator compatibility: embed real (editable) TrueType text, not paths.
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype'] = 42
matplotlib.rcParams['font.family'] = 'sans-serif'

import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
import matplotlib.colors as mcolors

H5AD_PATH = '/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/adata_annotated_modules_domains_with_straital_compartment.h5ad'
OUT_PDF = '/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/st_exploration/PD_striatal_xenium/notebooks/6_reviewer_response_figures/_scratch/glial_subtype_spatial_maps_PROTOTYPE.pdf'

MARKER_GENES = ['HSPA1A', 'FN1', 'CALM2']   # HSPA1A/FN1 -> astro; CALM2/HSPA1A -> microglia
ROI_SIZE_UM = 1200.0
POINT_SIZE_GENERAL = 1.0
POINT_SIZE_ROI = 6.0
N_SAMPLES = 8
GENE_SIZE_MULT = {'HSPA1A': 1.0, 'FN1': 1.5, 'CALM2': 1.5}  # slightly larger dots for FN1/CALM2

# Manuscript-wide level_3 color code (as supplied), covering both the current
# 62-category annotation and categories from a broader/future clustering that
# do not exist in this object (harmless - simply unused).
MANUSCRIPT_COLOR_DICT = {
    'A0': '#FADA7A', 'AR1': '#F0A04B', 'AR2': '#EB5A3C', 'WMAs': '#6E5773', 'ARPs': '#75a47f', 'SVZCs': '#A4B465',
    'MH': '#A8DADC', 'MH_HSP': '#F4d58d', 'DAM': '#B5A0c9', 'M1': '#C7b198', 'Oligo': '#556FB5', 'PDAOs': '#9ADCFF',
    'WM-Oligos': '#BEF0CB', 'COPs': '#FFB4B4', 'OPCs': '#FFD966', 'PDAOPCs': '#FAAB78', 'Astro missegmented': '#FFF8DC',
    'CCK': '#e377c2', 'CCK/CHST9': '#F0E68C', 'CCK/VIP': '#008000', 'CCK/VIP/CXCL14': '#DCDCDC', 'CD4 T cell': '#BDB76B',
    'CD8 T cell': '#6495ED', 'CHAT': '#4682B4', 'D1 MYO16 GRIK3+': '#5F9EA0', 'D1 MYO16 GRIK3-': '#FF4500',
    'D1 VIP': '#17becf', 'D1-PCDH11X': '#bcbd22', 'D1-PTPRQ': '#DC143C', 'D1D2': '#ADFF2F', 'D2-PCDH11X': '#4B0082',
    'D2-PTPRQ': '#708090', 'D2-TRHDE': '#7f7f7f', 'ECs': '#F8F8FF', 'EXC SLC17A6': '#9ACD32', 'EXC SLC17A7 HS3ST4': '#FFDAB9',
    'EXC SLC17A7 SST': '#CD5C5C', 'Endothelial': '#4169E1', 'GRIK3': '#87CEFA', 'GRIK3/DACH1': '#ff7f0e', 'Low expression': '#FF1493',
    'MEPE MYO5B': '#663399', 'MSN missegmented': '#191970', 'Misseg. Astro-Mg': '#B0C4DE', 'Misseg. OPC-MG.': '#9400D3',
    'Misseg. Oligo-Mg': '#FFF0F5', 'Misseg. Oligo-Neuron': '#FFE4B5', 'Misseg. Oligo-Vascular': '#FFEBCD', 'NK cell': '#FFE4C4',
    'Oligo missegmented': '#808080', 'Oligo/MSN missegmented': '#0000FF', 'PM': '#DAA520', 'PTHLH': '#6A5ACD',
    'PTHLH/MOXD1': '#FFD700', 'PVALB/GRIK3': '#C71585', 'PVALB/TMEM132C': '#2F4F4F', 'Pericytes': '#C0C0C0', 'SST/GRIK3': '#F0F8FF',
    'SST/NPY': '#800080', 'SST/NPY/DACH1': '#20B2AA', 'Stromal': '#BA55D3', 'TAC3': '#D2691E',
    # new additions (categories not present in this object's level_3, kept for reference/reuse)
    'MOL-A': '#B08BBB', 'MOL-B': '#556FB5', 'PDAO-1': '#804674', 'PDAO-2': '#9ADCFF', 'PDAO-3': '#76BA99',
    'MOL-F': '#BEF0CB', 'MOL-G': '#3A6351', 'immOL-A': '#E5E0FF', 'immOL-B': '#B2A4FF', 'immOL-C': '#767C77',
    'OPCs-A': '#D0B8A8', 'OPCs-C': '#FFD966', 'OPCs-D': '#CC7351',
    'VLMCs': '#20B2AA', 'Fibroblasts': '#87CEFA', 'B_cells': '#DC143C', 'NK_cells': '#ADFF2F',
    'CD8_TRMM': '#6495ED', 'CD8_TRME': '#1c55ba', 'CD4_TM': '#BDB76B',
}
# Known naming mismatches between the manuscript dict and this object's level_3 categories.
MANUSCRIPT_ALIASES = {'WMA': 'WMAs', 'ARP': 'ARPs', 'MH-HSP': 'MH_HSP', 'VLMC': 'VLMCs'}

def resolve_manuscript_color(category):
    if category in MANUSCRIPT_COLOR_DICT:
        return MANUSCRIPT_COLOR_DICT[category]
    if category in MANUSCRIPT_ALIASES and MANUSCRIPT_ALIASES[category] in MANUSCRIPT_COLOR_DICT:
        return MANUSCRIPT_COLOR_DICT[MANUSCRIPT_ALIASES[category]]
    return None

print("Loading adata (full, in-memory) ...")
adata = sc.read_h5ad(H5AD_PATH)
print(adata)

obs = adata.obs

# ---------------------------------------------------------------------------
# 1. Resolve lineage -> subtype membership from the existing annotation
#    hierarchy (level_2 = broad type incl. 'Astrocytes'/'Microglia',
#    level_3 = fine subtype, colors already stored in adata.uns['level_3_colors']
#    matching adata.obs['level_3'].cat.categories 1:1).
# ---------------------------------------------------------------------------
astro_subtypes = sorted(obs.loc[obs['level_2'] == 'Astrocytes', 'level_3'].unique().tolist())
micro_subtypes = sorted(obs.loc[obs['level_2'] == 'Microglia', 'level_3'].unique().tolist())
print("Astro subtypes:", astro_subtypes)
print("Microglia subtypes:", micro_subtypes)

level3_cats = list(obs['level_3'].cat.categories)
level3_colors_fallback = dict(zip(level3_cats, adata.uns['level_3_colors']))

def build_color_map(subtypes):
    cmap = {}
    for k in subtypes:
        resolved = resolve_manuscript_color(k)
        if resolved is None:
            resolved = level3_colors_fallback[k]
            print(f"WARNING: no manuscript color for '{k}', falling back to stored level_3 color {resolved}")
        cmap[k] = resolved
    return cmap

astro_color_map = build_color_map(astro_subtypes)
micro_color_map = build_color_map(micro_subtypes)
print("Astro color map:", astro_color_map)
print("Microglia color map:", micro_color_map)

# General cell-type overview panel uses level_2 (all cell types, finer than
# 'cell class') with the supplied color code.
level2_cats = list(obs['level_2'].cat.categories)
level2_palette = {
    'Astrocytes': '#A8D8C3',
    'EpCs': '#5D866C',
    'Excitatory': '#E5073F',
    'Fibroblasts': '#C6DCF2',
    'Interneuron': '#FA5C3C',
    'Low quality': '#c8cacc',
    'Lymphocytes': '#AEE3E1',
    'MSN': '#b0f9a0',
    'Macrophages': '#fcaefa',
    'Microglia': '#9AA7E8',
    'Missegmented': '#9d9d9e',
    'OPCs': '#F2C49B',
    'Oligodendrocytes': '#F6E6A6',
    'Vascular': '#E7A1C4',
    'PM': '#D1BB9E',
}
level2_color_map = {c: level2_palette.get(c, '#999999') for c in level2_cats}

# 'domain_annotated' color code (as supplied).
domain_cats = list(obs['domain_annotated'].cat.categories)
domain_palette = {
    'Striatal grey matter': '#3a51e8',
    'White matter': '#a2d5e8',
    'Lateral ventricle': '#a0ff33',
    'Vasculature rich region': '#1da896',
    'D1D2 rich region': '#e84ab5',
    'Non-striatal gray matter': '#e68ed0',
    'unassigned': 'gray',
}
domain_color_map = {c: domain_palette.get(c, '#999999') for c in domain_cats}

# ---------------------------------------------------------------------------
# 2. Sample selection based on the donor-level patient stratification defined
#    in notebooks/5_patient_representation_&_visualization/5_2_module_deg_analysis.ipynb
#    (donor_group: G0/G2-Homeostatic -> 'Other', G1 -> 'Reactive', G3 -> 'UPRhigh').
#    This classification is per-replicate and independent of clinical Disease
#    status (a CTRL or PD patient can fall in any of the three groups), which
#    is the paper's central point. Only 20/24 patients are covered by this
#    stratification (the 4 'ND'-group patients are not classified and are
#    excluded here).
#    Selection (8 samples, user-specified split, 2 per bucket):
#      2x CTRL classified 'Other', 2x PD classified 'Other',
#      2x PD classified 'Reactive', 2x PD classified 'UPRhigh'.
#    Within each bucket, pick the replicate(s) with the richest reactive-
#    astrocyte + activated-microglia content (distinct patients preferred
#    WITHIN a bucket; the same patient can in principle appear via two
#    different sections/classifications across buckets, since donor_group is
#    assigned per-replicate, not per-patient).
# ---------------------------------------------------------------------------
reactive_astro = ['AR1', 'AR2', 'ARP']
activated_micro = ['DAM', 'M1', 'MH-HSP']

sample_to_donor_group = {
    raw('A2') + 'C': '0', raw('A2') + 'P': '0', raw('A3') + 'C': '1', raw('A3') + 'P': '1', raw('A5') + 'C': '1',
    raw('A5') + 'P': '1', raw('A6') + 'C': '1', raw('A6') + 'P': '1', raw('A9') + 'C': '2', raw('A9') + 'P': '2', raw('A10') + 'C': '0', raw('A10') + 'P': '0',
    raw('B1') + 'C': '3', raw('B1') + 'P': '3', raw('B2') + 'C': '2', raw('B2') + 'P': '2', raw('B4') + 'C': '3', raw('B4') + 'P': '3', raw('B5') + 'C': '0',
    raw('B5') + 'P': '0', raw('B8') + 'C': '3', raw('B8') + 'P': '3', raw('B10') + 'C': '0', raw('B10') + 'P': '2', raw('C1') + 'C': '1', raw('C1') + 'P': '1',
    raw('C3') + 'C': '0', raw('C3') + 'P': '0', raw('C5') + 'C': '3', raw('C5') + 'P': '3', raw('C6') + 'C': '1', raw('C6') + 'P': '1', raw('C8') + 'C': '2',
    raw('C8') + 'P': '2', raw('D3') + 'C': '1', raw('D3') + 'P': '2', raw('D4') + 'C': '0', raw('D4') + 'P': '0', raw('D5') + 'C': '0', raw('D5') + 'P': '0',
}
donor_group_to_classification = {'0': 'Other', '1': 'Reactive', '2': 'Other', '3': 'UPRhigh'}

score_mask = obs['level_3'].isin(reactive_astro + activated_micro)
score_by_rep = obs.loc[score_mask].groupby(obs.loc[score_mask, 'replicate'], observed=True).size()
rep_meta = obs[['replicate', 'sample', 'region', 'group', 'Disease']].drop_duplicates().set_index('replicate')
rep_meta['score'] = score_by_rep.reindex(rep_meta.index).fillna(0)
rep_meta['patient_classification'] = rep_meta.index.map(sample_to_donor_group).map(donor_group_to_classification)

def top_n_distinct_patients(df, n):
    df = df.sort_values('score', ascending=False).reset_index()
    df = df.drop_duplicates('sample')
    return df['replicate'].head(n).tolist()

ctrl_other = rep_meta[(rep_meta['Disease'] == 'control') & (rep_meta['patient_classification'] == 'Other')]
pd_other = rep_meta[(rep_meta['Disease'] == 'PD') & (rep_meta['patient_classification'] == 'Other')]
pd_reactive = rep_meta[(rep_meta['Disease'] == 'PD') & (rep_meta['patient_classification'] == 'Reactive')]
pd_uprhigh = rep_meta[(rep_meta['Disease'] == 'PD') & (rep_meta['patient_classification'] == 'UPRhigh')]

chosen = (top_n_distinct_patients(ctrl_other, 2)
          + top_n_distinct_patients(pd_other, 2)
          + top_n_distinct_patients(pd_reactive, 2)
          + top_n_distinct_patients(pd_uprhigh, 2))

assert len(chosen) == N_SAMPLES, chosen
print("Chosen replicates:", chosen)
print(rep_meta.loc[chosen])

# ---------------------------------------------------------------------------
# 3. Marker-gene expression: adata.X holds z-scored/scaled values (negative
#    entries), not suitable for coloring a spatial map. Recompute a
#    library-size-normalized, log1p expression from the raw counts layer,
#    restricted to the six selected sections (cheap: sparse row slicing).
# ---------------------------------------------------------------------------
gene_idx = {g: adata.var_names.get_loc(g) for g in MARKER_GENES}
sel_mask_all = obs['replicate'].isin(chosen).values
sel_rows = np.where(sel_mask_all)[0]

raw_sel = adata.layers['raw'][sel_rows]
total_counts = np.asarray(raw_sel.sum(axis=1)).ravel()
total_counts_safe = np.where(total_counts > 0, total_counts, 1.0)
target_sum = np.median(total_counts[total_counts > 0])

norm_expr = {}  # gene -> log1p-normalized expression, aligned to sel_rows order
for g in MARKER_GENES:
    raw_col = np.asarray(raw_sel[:, gene_idx[g]].todense()).ravel()
    normalized = raw_col / total_counts_safe * target_sum
    norm_expr[g] = np.log1p(normalized)

# map global row index -> position within sel_rows, for quick lookup per replicate
row_pos_in_sel = -np.ones(adata.n_obs, dtype=int)
row_pos_in_sel[sel_rows] = np.arange(len(sel_rows))

# FN1 is only meaningful/plotted within astrocytes, CALM2 only within microglia;
# HSPA1A (shared stress marker) is shown for all cells. vmin/vmax are computed
# on the same restricted population that gets plotted/colored (1st/99th
# percentile), so the scale is not diluted by irrelevant cell types, while
# staying shared across all samples (so colors are comparable sample-to-sample).
GENE_LINEAGE = {'HSPA1A': None, 'FN1': 'Astrocytes', 'CALM2': 'Microglia'}
level2_sel = obs['level_2'].values[sel_rows]

gene_vmin, gene_vmax = {}, {}
for g in MARKER_GENES:
    lineage = GENE_LINEAGE[g]
    vals = norm_expr[g] if lineage is None else norm_expr[g][level2_sel == lineage]
    gene_vmin[g] = np.percentile(vals, 1)
    gene_vmax[g] = max(np.percentile(vals, 99), gene_vmin[g] + 1e-6)
print("Gene vmin (p1):", gene_vmin)
print("Gene vmax (p99):", gene_vmax)

# ---------------------------------------------------------------------------
# 4. Per-sample ROI: square window that MAXIMIZES the number of reactive-
#    astrocyte + activated-microglia cells it contains (sliding-window
#    density search via a 2D integral image), so the zoomed panels actually
#    land on a hotspot rather than a possibly-sparse centroid. Falls back to
#    the tissue centroid if too few interest cells are present.
# ---------------------------------------------------------------------------
ROI_GRID_BIN_UM = 50.0

def roi_for_replicate(rep):
    m = (obs['replicate'] == rep).values
    xy = adata.obsm['spatial'][m]
    interest = obs.loc[m, 'level_3'].isin(reactive_astro + activated_micro).values
    xmin, ymin = xy.min(axis=0)
    xmax, ymax = xy.max(axis=0)

    def centroid_fallback(pts):
        cx, cy = pts.mean(axis=0)
        x0 = np.clip(cx - ROI_SIZE_UM / 2, xmin, max(xmin, xmax - ROI_SIZE_UM))
        y0 = np.clip(cy - ROI_SIZE_UM / 2, ymin, max(ymin, ymax - ROI_SIZE_UM))
        return x0, y0, x0 + ROI_SIZE_UM, y0 + ROI_SIZE_UM, (xmin, xmax, ymin, ymax)

    if interest.sum() < 5:
        return centroid_fallback(xy)

    xedges = np.arange(xmin, xmax + ROI_GRID_BIN_UM, ROI_GRID_BIN_UM)
    yedges = np.arange(ymin, ymax + ROI_GRID_BIN_UM, ROI_GRID_BIN_UM)
    H, xedges, yedges = np.histogram2d(xy[interest, 0], xy[interest, 1], bins=[xedges, yedges])
    win = max(1, int(round(ROI_SIZE_UM / ROI_GRID_BIN_UM)))
    nx, ny = H.shape
    if win >= nx or win >= ny:
        return centroid_fallback(xy[interest])

    integral = np.pad(H, ((1, 0), (1, 0))).cumsum(axis=0).cumsum(axis=1)
    box_sum = (integral[win:, win:] - integral[:-win, win:]
               - integral[win:, :-win] + integral[:-win, :-win])
    i_best, j_best = np.unravel_index(np.argmax(box_sum), box_sum.shape)
    x0, y0 = xedges[i_best], yedges[j_best]
    win_um = win * ROI_GRID_BIN_UM
    return x0, y0, x0 + win_um, y0 + win_um, (xmin, xmax, ymin, ymax)

rois = {rep: roi_for_replicate(rep) for rep in chosen}
for rep, r in rois.items():
    print(rep, r)

# ---------------------------------------------------------------------------
# 5. Plotting helpers
# ---------------------------------------------------------------------------
def plot_categorical(ax, xy, labels, color_map, background_mask=None, size=1.0, bg_size=None):
    if bg_size is None:
        bg_size = size / 3
    if background_mask is not None:
        ax.scatter(xy[background_mask, 0], xy[background_mask, 1],
                   c='#ECECEC', s=bg_size, linewidths=0, rasterized=True)
        xy = xy[~background_mask]
        labels = labels[~background_mask]
    colors = list(labels.astype(str).map(color_map).fillna('#CCCCCC'))
    ax.scatter(xy[:, 0], xy[:, 1], c=colors, s=size, linewidths=0, rasterized=True)

def plot_continuous(ax, xy, values, vmin, vmax, size=1.0, cmap='viridis', background_mask=None, bg_size=None):
    if background_mask is not None:
        if bg_size is None:
            bg_size = size / 3
        ax.scatter(xy[background_mask, 0], xy[background_mask, 1],
                   c='#ECECEC', s=bg_size, linewidths=0, rasterized=True)
        xy = xy[~background_mask]
        values = values[~background_mask]
    order = np.argsort(values)  # draw high-expressors last (on top)
    return ax.scatter(xy[order, 0], xy[order, 1], c=values[order], s=size, linewidths=0,
                       cmap=cmap, vmin=vmin, vmax=vmax, rasterized=True)

def style_ax(ax, xlim, ylim):
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_aspect('equal')
    ax.invert_yaxis()
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)

def make_legend_handles(color_map):
    return [Line2D([0], [0], marker='o', color='w', markerfacecolor=c, markersize=6, label=k)
            for k, c in color_map.items()]

# Column layout: cell type (level_2), domain, microglia subtypes, astro subtypes, then one column per marker gene.
COL_TITLES = ['Cell type', 'Domain', 'Microglia subtypes', 'Astrocyte subtypes'] + MARKER_GENES
N_COLS = len(COL_TITLES)
MICRO_COL, ASTRO_COL, GENE_COL0 = 2, 3, 4
SUBTYPE_SIZE_MULT = 1.8  # larger spots for the astro/microglia subtype panels specifically

def build_figure(mode):
    """Build the multipanel figure, one row per sample.
    mode='general': whole-section view, with a red box marking the ROI
                    (for cross-reference with the separate ROI figure).
    mode='roi':     zoomed-in ROI crop only, no box."""
    assert mode in ('general', 'roi')
    is_roi = (mode == 'roi')
    n_rows = N_SAMPLES
    fig, axes = plt.subplots(n_rows, N_COLS, figsize=(N_COLS * 2.6, n_rows * 2.3))
    gene_mappable = {}

    for i, rep in enumerate(chosen):
        row_idx = i
        m = (obs['replicate'] == rep).values
        xy = adata.obsm['spatial'][m]
        sub_obs = obs.loc[m]
        x0, y0, x1, y1, (xmin, xmax, ymin, ymax) = rois[rep]
        roi_w, roi_h = x1 - x0, y1 - y0

        roi_mask_pts = (xy[:, 0] >= x0) & (xy[:, 0] <= x1) & (xy[:, 1] >= y0) & (xy[:, 1] <= y1)

        meta = rep_meta.loc[rep]
        row_label = f"{rep}\n{meta['Disease']} / {meta['patient_classification']}"

        if is_roi:
            xy_p = xy[roi_mask_pts]
            sub_p = sub_obs.loc[roi_mask_pts]
            xlim, ylim = (x0, x1), (y1, y0)
            size_cat, size_bg, size_cont = POINT_SIZE_ROI, POINT_SIZE_ROI / 3, POINT_SIZE_ROI
        else:
            xy_p = xy
            sub_p = sub_obs
            xlim, ylim = (xmin, xmax), (ymax, ymin)
            size_cat, size_bg, size_cont = POINT_SIZE_GENERAL, POINT_SIZE_GENERAL / 3, POINT_SIZE_GENERAL

        def draw_roi_box(ax):
            if not is_roi:
                ax.add_patch(Rectangle((x0, y0), roi_w, roi_h, fill=False,
                                        edgecolor='red', linewidth=1.2))

        # col 0: cell type (level_2)
        ax = axes[row_idx, 0]
        plot_categorical(ax, xy_p, sub_p['level_2'], level2_color_map, size=size_cat)
        style_ax(ax, xlim, ylim)
        draw_roi_box(ax)

        # col 1: domain_annotated
        ax = axes[row_idx, 1]
        plot_categorical(ax, xy_p, sub_p['domain_annotated'], domain_color_map, size=size_cat)
        style_ax(ax, xlim, ylim)
        draw_roi_box(ax)

        # col 2: microglia subtypes (larger spots)
        ax = axes[row_idx, MICRO_COL]
        is_micro = sub_p['level_3'].isin(micro_subtypes)
        plot_categorical(ax, xy_p, sub_p['level_3'], micro_color_map,
                          background_mask=(~is_micro).values,
                          size=size_cat * SUBTYPE_SIZE_MULT, bg_size=size_bg)
        style_ax(ax, xlim, ylim)
        draw_roi_box(ax)

        # col 3: astro subtypes (larger spots)
        ax = axes[row_idx, ASTRO_COL]
        is_astro = sub_p['level_3'].isin(astro_subtypes)
        plot_categorical(ax, xy_p, sub_p['level_3'], astro_color_map,
                          background_mask=(~is_astro).values,
                          size=size_cat * SUBTYPE_SIZE_MULT, bg_size=size_bg)
        style_ax(ax, xlim, ylim)
        draw_roi_box(ax)

        # marker gene cols: FN1 restricted to astrocytes, CALM2 to microglia,
        # HSPA1A shown for all cells (see GENE_LINEAGE). FN1/CALM2 get
        # slightly larger dots (GENE_SIZE_MULT).
        rows_idx_in_full = np.where(m)[0]
        rows_idx_sel = rows_idx_in_full[roi_mask_pts] if is_roi else rows_idx_in_full
        positions = row_pos_in_sel[rows_idx_sel]
        assert (positions >= 0).all()
        lineage_sel = obs['level_2'].values[rows_idx_sel]

        for gi, gene in enumerate(MARKER_GENES):
            ax = axes[row_idx, GENE_COL0 + gi]
            lineage = GENE_LINEAGE[gene]
            bg_mask = None if lineage is None else (lineage_sel != lineage)
            scat = plot_continuous(ax, xy_p, norm_expr[gene][positions],
                                    vmin=gene_vmin[gene], vmax=gene_vmax[gene],
                                    size=size_cont * GENE_SIZE_MULT[gene],
                                    background_mask=bg_mask, bg_size=size_bg)
            gene_mappable[gene] = scat
            style_ax(ax, xlim, ylim)
            draw_roi_box(ax)

        axes[row_idx, 0].set_ylabel(row_label, fontsize=8, rotation=0,
                                     ha='right', va='center', labelpad=40)

    # Only the categorical columns get a plain text title; the marker-gene
    # columns are headed by their horizontal colorbar (added below) instead.
    for j, title in enumerate(COL_TITLES[:GENE_COL0]):
        axes[0, j].set_title(title, fontsize=10)

    # ---- legends ----
    leg1 = fig.legend(handles=make_legend_handles(level2_color_map), title='Cell type',
                       loc='lower left', bbox_to_anchor=(0.02, -0.02), fontsize=7, title_fontsize=8, ncol=1)
    leg2 = fig.legend(handles=make_legend_handles(domain_color_map), title='Domain',
                       loc='lower left', bbox_to_anchor=(0.17, -0.02), fontsize=7, title_fontsize=8, ncol=1)
    leg3 = fig.legend(handles=make_legend_handles(micro_color_map), title='Microglia subtypes',
                       loc='lower left', bbox_to_anchor=(0.36, -0.02), fontsize=7, title_fontsize=8, ncol=1)
    leg4 = fig.legend(handles=make_legend_handles(astro_color_map), title='Astrocyte subtypes',
                       loc='lower left', bbox_to_anchor=(0.52, -0.02), fontsize=7, title_fontsize=8, ncol=1)

    # Extra top margin reserved for the horizontal marker-gene colorbars.
    plt.tight_layout(rect=[0.08, 0.05, 1, 0.90])

    # ---- horizontal colorbars for the three marker-gene columns, placed
    # above row 0 (not beside/within it) ----
    for gi, gene in enumerate(MARKER_GENES):
        pos = axes[0, GENE_COL0 + gi].get_position()
        cax = fig.add_axes([pos.x0, pos.y1 + 0.035, pos.width, 0.012])
        cbar = fig.colorbar(gene_mappable[gene], cax=cax, orientation='horizontal')
        cbar.ax.xaxis.set_ticks_position('top')
        cbar.ax.xaxis.set_label_position('top')
        cbar.set_label(f'{gene} (log1p, norm.)', fontsize=8)
        cbar.ax.tick_params(labelsize=6)

    return fig

OUT_PDF_GENERAL = OUT_PDF.replace('.pdf', '_general.pdf')
fig_general = build_figure(mode='general')
fig_general.savefig(OUT_PDF_GENERAL, bbox_inches='tight')
print("Saved:", OUT_PDF_GENERAL)
fig_general.savefig(OUT_PDF_GENERAL.replace('.pdf', '_preview.png'), bbox_inches='tight', dpi=150)
print("Saved preview PNG (general)")
plt.close(fig_general)

OUT_PDF_ROI = OUT_PDF.replace('.pdf', '_roi.pdf')
fig_roi = build_figure(mode='roi')
fig_roi.savefig(OUT_PDF_ROI, bbox_inches='tight')
print("Saved:", OUT_PDF_ROI)
fig_roi.savefig(OUT_PDF_ROI.replace('.pdf', '_preview.png'), bbox_inches='tight', dpi=150)
print("Saved preview PNG (roi)")
plt.close(fig_roi)
