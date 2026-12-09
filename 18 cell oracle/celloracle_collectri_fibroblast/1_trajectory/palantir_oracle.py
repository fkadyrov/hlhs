#!/usr/bin/env python3
# 0. Import

import os
import sys
print(sys.executable)

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
import palantir
import celloracle as co
from celloracle.applications import Pseudotime_calculator
co.__version__

#images folder
save_folder = "figures"
os.makedirs(save_folder, exist_ok=True)

# visualization settings
plt.rcParams['figure.figsize'] = [6, 4.5]
plt.rcParams["savefig.dpi"] = 300
plt.rcParams['figure.facecolor'] = 'white'

adata = sc.read_h5ad("./fibroblast.h5ad")
adata

adata.obs["condition"].value_counts()

sc.pl.umap(adata, color=["annotation",'condition', 'SMAD3'], s=30, cmap="viridis", ncols=2, save="umap.png")


#pca projections
pca_projections = pd.DataFrame(adata.obsm['X_pca'], index=adata.obs_names)

# Run diffusion maps
dm_res = palantir.utils.run_diffusion_maps(pca_projections)
dm_res

plt.scatter(np.arange(10), dm_res['EigenValues'])
plt.savefig('./eigenvalues')

pd.Series(np.abs(np.diff(dm_res['EigenValues']))).sort_values(ascending=False).index

#do defaults for eig
#ms_data = palantir.utils.determine_multiscale_space(dm_res, n_eigs = 7)
ms_data = palantir.utils.determine_multiscale_space(dm_res)
ms_data



umap = pd.DataFrame(adata.obsm['X_umap'], columns=['x', 'y'], index=adata.obs_names)

#running palantir
start_cell = "AGTTGGTAGGCAATTA-1_4"
palantir.plot.highlight_cells_on_tsne(umap, [start_cell])
plt.savefig('./umap_start_cell.png')

pr_res = palantir.core.run_palantir(ms_data, start_cell, num_waypoints=500, use_early_cell_as_start=True)


#identification of terminal states
lst = []
for i in list(pr_res.branch_probs.columns):
    print(adata.obs["annotation"][i])
    lst.append(adata.obs["annotation"][i])

pr_res.branch_probs.columns = lst
pr_res.branch_probs = pr_res.branch_probs.loc[:, lst]

pr_res.branch_probs.columns



#visualization of palantir results
palantir.plot.plot_palantir_results(pr_res, umap)
plt.savefig('./palantir_summary.png')

adata.obs['Pseudotime'] = pr_res.pseudotime

# Visualize pseudotime
fig, ax = plt.subplots(figsize=[6, 6])
sc.pl.embedding(adata=adata, basis='X_umap', ax=ax, cmap="rainbow", color='Pseudotime')  
plt.savefig(f"{save_folder}/pseudotime.png")

# Check result
print(adata.obs[["Pseudotime"]].head())

# Save updated AnnData object
adata.write_h5ad('./pseudotime_fibroblast.h5ad')

#save meta data for r
meta_data = adata.obs


ms_data.to_csv('./ms_data.csv', index=True)
meta_data.to_csv('./palantir_meta_data.csv', index=True)
