import scanpy as sc
import numpy as np
import pandas as pd
import anndata as ad_mod
from scipy import sparse

savepath = '/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas'
SC_PATH = savepath + '/complete_glia_with_patient_groups.h5ad'
XEN_PATH = savepath + '/adata_annotated_for_sample_representation.h5ad'

adata_sc = sc.read_h5ad(SC_PATH, backed='r')
obs_sc = adata_sc.obs.copy()
obs_sc['Subject'] = obs_sc['Subject'].astype(str)

adata_xen = sc.read_h5ad(XEN_PATH, backed='r')
obs_xen = adata_xen.obs.copy()
obs_xen['sample'] = obs_xen['sample'].astype(str)

matched_subjects = sorted(set(obs_sc['Subject'].unique()) & set(obs_xen['sample'].unique()))
print(len(matched_subjects), "matched subjects")

REGION_MAP_SC_TO_CODE = {'Putamen': 'P', 'Caudate': 'C'}
mask = obs_sc['Subject'].isin(matched_subjects).values
ad = adata_sc[mask].to_memory()
ad.obs['region_code'] = ad.obs['Region'].map(REGION_MAP_SC_TO_CODE)
ad.obs['pb_group'] = ad.obs['Subject'].astype(str) + '_' + ad.obs['region_code'].astype(str)

print("pb groups:", ad.obs['pb_group'].nunique())
print(ad.obs.groupby('pb_group').size().describe())

# pseudobulk: sum raw counts per Subject+Region
counts = ad.layers['counts']
groups = ad.obs['pb_group'].values
uniq_groups = sorted(pd.unique(groups))
group_idx = {g: i for i, g in enumerate(uniq_groups)}
row_idx = np.array([group_idx[g] for g in groups])
n_groups = len(uniq_groups)
n_genes = ad.n_vars
indicator = sparse.csr_matrix((np.ones(len(row_idx)), (row_idx, np.arange(len(row_idx)))), shape=(n_groups, ad.n_obs))
pb_counts = indicator.dot(counts)
print("pseudobulk shape:", pb_counts.shape)

pb_obs = pd.DataFrame({'pb_group': uniq_groups})
pb_obs['Subject'] = pb_obs['pb_group'].str.split('_').str[0]
pb_obs['region_code'] = pb_obs['pb_group'].str.split('_').str[1]
pb_obs = pb_obs.set_index('pb_group')

pb = ad_mod.AnnData(X=pb_counts.tocsr(), obs=pb_obs, var=ad.var.copy())
pb.layers['counts'] = pb.X.copy()

sc.pp.normalize_total(pb, target_sum=1e4)
sc.pp.log1p(pb)
pb.raw = pb

sc.pp.highly_variable_genes(pb, n_top_genes=2000, flavor='seurat')
pb_hvg = pb[:, pb.var['highly_variable']].copy()
sc.pp.scale(pb_hvg, max_value=10)
sc.tl.pca(pb_hvg, n_comps=10, svd_solver='arpack', random_state=0)
sc.pp.neighbors(pb_hvg, n_neighbors=10, random_state=0)

for res in [0.2, 0.3, 0.4, 0.5, 0.7, 1.0]:
    key = f'leiden_r{res}'
    sc.tl.leiden(pb_hvg, resolution=res, random_state=0, key_added=key,
                 flavor='igraph', n_iterations=2, directed=False)
    vc = pb_hvg.obs[key].value_counts()
    # same-subject region-agreement rate at this resolution
    tmp = pb_hvg.obs[['Subject', 'region_code', key]].copy()
    wide = tmp.pivot(index='Subject', columns='region_code', values=key)
    both = wide.dropna(subset=['C', 'P'])
    agree = (both['C'] == both['P']).mean()
    print(f"resolution={res}: n_clusters={vc.shape[0]}, sizes={dict(vc)}, "
          f"same-subject region agreement={agree:.2f} ({int((both['C']==both['P']).sum())}/{len(both)})")

sc.tl.leiden(pb_hvg, resolution=0.4, random_state=0, key_added='leiden_sc_region',
             flavor='igraph', n_iterations=2, directed=False)

print(pb_hvg.obs['leiden_sc_region'].value_counts())

pb.obs['leiden_sc_region'] = pb_hvg.obs['leiden_sc_region']

# --- interpretability: reactive score per pseudobulk sample, from existing subtype proportions ---
astro = ad.obs[ad.obs['population'] == 'Astrocytes']
counts_st = astro.groupby(['pb_group', 'subpopulations'], observed=True).size().rename('n').reset_index()
counts_st['proportion'] = counts_st['n'] / counts_st.groupby('pb_group')['n'].transform('sum')
prop = counts_st.rename(columns={'subpopulations': 'subtype'})[['pb_group', 'subtype', 'proportion']]
print(prop.head())
prop_w = prop.pivot(index='pb_group', columns='subtype', values='proportion').fillna(0)
reactive_score = np.log((prop_w.get('AR1', 0) + prop_w.get('AR2', 0) + 1e-4) / (prop_w.get('A0', 0) + 1e-4))
pb.obs['reactive_score'] = reactive_score.reindex(pb.obs.index)

# UPR marker genes (canonical ER stress / unfolded protein response)
upr_genes = ['HSPA5', 'DDIT3', 'ATF4', 'XBP1', 'HSP90B1', 'ATF6', 'ERN1', 'EIF2AK3']
present = [g for g in upr_genes if g in pb.var_names]
print("UPR genes present in panel:", present)
if present:
    upr_expr = pb[:, present].X
    upr_expr = np.asarray(upr_expr.todense()) if sparse.issparse(upr_expr) else np.asarray(upr_expr)
    pb.obs['upr_score'] = upr_expr.mean(axis=1)
else:
    pb.obs['upr_score'] = np.nan

diag = pb.obs.groupby('leiden_sc_region').agg(
    n=('Subject', 'size'),
    mean_reactive_score=('reactive_score', 'mean'),
    mean_upr_score=('upr_score', 'mean'),
)
print(diag)

# mean subtype proportions per final cluster (astro + microglia), for semantic interpretation
micro = ad.obs[ad.obs['population'] == 'Microglia']
counts_mi = micro.groupby(['pb_group', 'subpopulations'], observed=True).size().rename('n').reset_index()
counts_mi['proportion'] = counts_mi['n'] / counts_mi.groupby('pb_group')['n'].transform('sum')
prop_mi = counts_mi.rename(columns={'subpopulations': 'subtype'})[['pb_group', 'subtype', 'proportion']]
prop_mi_w = prop_mi.pivot(index='pb_group', columns='subtype', values='proportion').fillna(0)

cluster_map = pb.obs['leiden_sc_region']
astro_means = prop_w.join(cluster_map).groupby('leiden_sc_region').mean(numeric_only=True)
micro_means = prop_mi_w.join(cluster_map).groupby('leiden_sc_region').mean(numeric_only=True)
print("\nMean astrocyte subtype proportion per cluster:")
print(astro_means)
print("\nMean microglia subtype proportion per cluster:")
print(micro_means)

print("\nper-subject cluster assignment (final resolution=0.4):")
final_wide = pb.obs[['Subject', 'region_code', 'leiden_sc_region']].pivot(index='Subject', columns='region_code', values='leiden_sc_region')
print(final_wide)

diag.to_csv('/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/st_exploration/PD_striatal_xenium/notebooks/6_reviewer_response_figures/_scratch/sc_region_cluster_diag.csv')
pb.obs.to_csv('/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/st_exploration/PD_striatal_xenium/notebooks/6_reviewer_response_figures/_scratch/sc_region_pb_obs.csv')
print("done")
