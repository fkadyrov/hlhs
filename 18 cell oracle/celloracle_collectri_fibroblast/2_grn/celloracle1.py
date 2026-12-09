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

import celloracle as co
co.__version__

#images folder
save_folder = "figures"
os.makedirs(save_folder, exist_ok=True)

# visualization settings
plt.rcParams['figure.figsize'] = [6, 4.5]
plt.rcParams["savefig.dpi"] = 300
plt.rcParams['figure.facecolor'] = 'white'

# Load data.

# Attention: Replace the data path below when using your data.
adata = sc.read_h5ad("/Farid/Farid/celloracle_collectri_fibroblast/1_trajectory/pseudotime_fibroblast.h5ad")

#scrna data with more than 30k cells should be downsampled
#scrnaseq data should only include top 2~3k variable genes
print(f"Cell number is :{adata.shape[0]}")
print(f"Gene number is :{adata.shape[1]}")

# Random downsampling into 30K cells if the anndata object include more than 30 K cells.
# downsampling further to 10K cells
#do not downsample

#n_cells_downsample = 10000
#if adata.shape[0] > n_cells_downsample:
    # Let's dowmsample into 30K cells
    #sc.pp.subsample(adata, n_obs=n_cells_downsample, random_state=123)
    
print(f"Cell number is :{adata.shape[0]}")
print(f"Gene number is :{adata.shape[1]}")

# Load TF info which was made from mouse cell atlas dataset.
#base_GRN = co.data.load_human_promoter_base_GRN()

# Check data
#base_GRN.head()

# Instantiate Oracle object
oracle = co.Oracle()

#for celloracle analysis the ann data needs 
#gene expression counts, clustering information, and trajectory (dimensional reduction embedding) data
# Check data in anndata
print("Metadata columns :", list(adata.obs.columns))
print("Dimensional reduction: ", list(adata.obsm.keys()))

adata

# using sct counts for the Input of Oracle object.
adata.X = adata.layers["counts"].copy()

# Instantiate Oracle object.
oracle.import_anndata_as_raw_count(adata=adata,
                                   cluster_column_name="annotation",
                                   embedding_name="X_umap")

# You can load TF info dataframe with the following code.
#oracle.import_TF_data(TF_info_matrix=base_GRN)

# Alternatively, if you saved the informmation as a dictionary, you can use the code below.
# oracle.import_TF_data(TFdict=TFinfo_dictionary)

#dictionary for tf target gene pair data from collectri
tf_data = pd.read_csv("collectri.csv")
tf_data

# Make dictionary: dictionary key is TF and dictionary value is list of target genes.
TF_to_TG_dictionary = {}

for TF, TGs in zip(tf_data.TF, tf_data.Target_genes):
    # convert target gene to list
    TG_list = TGs.replace(" ", "").split(",")
    # store target gene list in a dictionary
    TF_to_TG_dictionary[TF] = TG_list

# We invert the dictionary above using a utility function in celloracle.
TG_to_TF_dictionary = co.utility.inverse_dictionary(TF_to_TG_dictionary)

#add tf information dictionary into the oracle object
oracle.addTFinfo_dictionary(TG_to_TF_dictionary)

# Perform PCA
oracle.perform_PCA()

# Select important PCs
plt.plot(np.cumsum(oracle.pca.explained_variance_ratio_)[:100])
n_comps = np.where(np.diff(np.diff(np.cumsum(oracle.pca.explained_variance_ratio_))>0.002))[0][0]
plt.axvline(n_comps, c="k")
plt.savefig(f"{save_folder}/pcas.png")
print(n_comps)
n_comps = min(n_comps, 50)

#estimate the optimal number of nearest neighbors for KNN imputation
n_cell = oracle.adata.shape[0]
print(f"cell number is :{n_cell}")

k = int(0.025*n_cell)
print(f"Auto-selected k is :{k}")

oracle.knn_imputation(n_pca_dims=n_comps, k=k, balanced=True, b_sight=k*8,
                      b_maxl=k*4, n_jobs=4)

# Save oracle object.
oracle.to_hdf5("fibroblast.celloracle.oracle")

# Load file.
oracle = co.load_hdf5("fibroblast.celloracle.oracle")

# Check clustering data
sc.pl.umap(oracle.adata, color="annotation", save="umap.png")

# Calculate GRN for each population in "annotation" clustering unit.
# This step may take some time.(~30 minutes)
links = oracle.get_links(cluster_name_for_GRN_unit="annotation", alpha=10,
                         verbose_level=10)

links.links_dict.keys()

links.links_dict["activated"]
links.links_dict["fb0"]
links.links_dict["fb1"]
links.links_dict["fb2"]
links.links_dict["fb3"]
links.links_dict["fb4"]
links.links_dict["fb5"]
links.links_dict["fb6"]
links.links_dict["fb7"]
links.links_dict["fb8"]
links.links_dict["fb9"]

# Set cluster name
cluster = "activated"

# Save as csv
links.links_dict[cluster].to_csv(f"raw_GRN_for_{cluster}.csv")

# Set cluster name
cluster = "fb0"

# Save as csv
links.links_dict[cluster].to_csv(f"raw_GRN_for_{cluster}.csv")

# Set cluster name
cluster = "fb1"

# Save as csv
links.links_dict[cluster].to_csv(f"raw_GRN_for_{cluster}.csv")

# Set cluster name
cluster = "fb2"

# Save as csv
links.links_dict[cluster].to_csv(f"raw_GRN_for_{cluster}.csv")

# Set cluster name
cluster = "fb3"

# Save as csv
links.links_dict[cluster].to_csv(f"raw_GRN_for_{cluster}.csv")

# Set cluster name
cluster = "fb4"

# Save as csv
links.links_dict[cluster].to_csv(f"raw_GRN_for_{cluster}.csv")

# Set cluster name
cluster = "fb5"

# Save as csv
links.links_dict[cluster].to_csv(f"raw_GRN_for_{cluster}.csv")

# Set cluster name
cluster = "fb6"

# Save as csv
links.links_dict[cluster].to_csv(f"raw_GRN_for_{cluster}.csv")

# Set cluster name
cluster = "fb7"

# Save as csv
links.links_dict[cluster].to_csv(f"raw_GRN_for_{cluster}.csv")

# Set cluster name
cluster = "fb8"

# Save as csv
links.links_dict[cluster].to_csv(f"raw_GRN_for_{cluster}.csv")

# Set cluster name
cluster = "fb9"

# Save as csv
links.links_dict[cluster].to_csv(f"raw_GRN_for_{cluster}.csv")

# Save Links object.
links.to_hdf5(file_path="links.celloracle.links")

# filtering weak or insignificant edges between a TF and its target genes within the GRN model
# removed based on p value
# removed based on strength, only keeping the top 2000 edges
links.filter_links(p=0.001, weight="coef_abs", threshold_number=2000)

plt.rcParams["figure.figsize"] = [9, 4.5]

links.plot_degree_distributions(plot_model=True,
                                               #save=f"{save_folder}/degree_distribution/",
                                               )

plt.rcParams["figure.figsize"] = [6, 4.5]

# Calculate network scores.
links.get_network_score()

links.merged_score.head()

#save processed GRNS this file is used for in silico TF perturbation analysis
# Save Links object.
links.to_hdf5(file_path="links.celloracle.links")

# You can load files with the following command.
links = co.load_hdf5(file_path="links.celloracle.links")

# Check cluster name
links.cluster

# Visualize top n-th genes with high scores.
links.plot_scores_as_rank(cluster="activated", n_gene=30, save=f"{save_folder}/ranked_score")

# Visualize top n-th genes with high scores.
links.plot_scores_as_rank(cluster="fb1", n_gene=30, save=f"{save_folder}/ranked_score")

# Compare GRN score between two clusters
links.plot_score_comparison_2D(value="eigenvector_centrality",
                               cluster1="activated", cluster2="fb1",
                               percentile=98,
                               save=f"{save_folder}/score_comparison")
                               
# Compare GRN score between two clusters
links.plot_score_comparison_2D(value="betweenness_centrality",
                               cluster1="activated", cluster2="fb1",
                               percentile=98,
                               save=f"{save_folder}/score_comparison")

# Compare GRN score between two clusters
links.plot_score_comparison_2D(value="degree_centrality_all",
                               cluster1="activated", cluster2="fb1",
                               percentile=98, save=f"{save_folder}/score_comparison")

sc.pl.umap(adata, color=["annotation", 'condition', 'MECOM', 'SMAD1', 'SMAD4', 'SMAD3', 'RUNX1'], s=30, cmap="viridis", ncols=2, save="umap_grid.png")                              

# Visualize TF network score dynamics
links.plot_score_per_cluster(goi="MECOM", save=f"{save_folder}/network_score_per_gene/")

# Visualize TF network score dynamics
links.plot_score_per_cluster(goi="SMAD1", save=f"{save_folder}/network_score_per_gene/")

# Visualize TF network score dynamics
links.plot_score_per_cluster(goi="SMAD4", save=f"{save_folder}/network_score_per_gene/")                               

# Visualize TF network score dynamics
links.plot_score_per_cluster(goi="SMAD3", save=f"{save_folder}/network_score_per_gene/")

# Visualize TF network score dynamics
links.plot_score_per_cluster(goi="RUNX1", save=f"{save_folder}/network_score_per_gene/")

plt.rcParams["figure.figsize"] = [6, 4.5]

# Plot degree_centrality
plt.subplots_adjust(left=0.15, bottom=0.3)
plt.ylim([0,0.040])
links.plot_score_discributions(values=["degree_centrality_all"],
                               method="boxplot",
                               save=f"{save_folder}",
                              )
                              
# Plot eigenvector_centrality
plt.subplots_adjust(left=0.15, bottom=0.3)
plt.ylim([0, 0.28])
links.plot_score_discributions(values=["eigenvector_centrality"],
                               method="boxplot",
                               save=f"{save_folder}")                              
                               
plt.subplots_adjust(left=0.15, bottom=0.3)
links.plot_network_entropy_distributions(save=f"{save_folder}")

#proceed to in silico gene perturbation with grns
