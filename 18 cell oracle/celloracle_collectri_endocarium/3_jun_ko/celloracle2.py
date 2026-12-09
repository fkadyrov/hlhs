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

# Attention!! Please use the function below when you use your data.
oracle = co.load_hdf5("/Farid/Farid/celloracle_collectri_endocardium/2_grn/endocardium.celloracle.oracle")

# Attention!! Please use the function below when you use your data.
links = co.load_hdf5("/Farid/Farid/celloracle_collectri_endocardium/2_grn/links.celloracle.links")

#fit the ridge regresson models again
links.filter_links()
oracle.get_cluster_specific_TFdict_from_Links(links_object=links)
oracle.fit_GRN_for_simulation(alpha=10,
                              use_cluster_specific_TFdict=True)

# Check gene expression
goi = "JUN"
sc.pl.umap(oracle.adata, color=[goi, oracle.cluster_column_name],
                 layer="imputed_count", use_raw=False, cmap="viridis", save="goi_umap.png")

# Plot gene expression in histogram
sc.get.obs_df(oracle.adata, keys=[goi], layer="imputed_count").hist()
plt.savefig(f"{save_folder}/gene_expression_histogram.png")

# Enter perturbation conditions to simulate signal propagation after the perturbation.
oracle.simulate_shift(perturb_condition={goi: 0.0},
                      n_propagation=3)

#export simulated gene expression shift matrix
simulated_count_matrix = pd.DataFrame(oracle.adata.layers['simulated_count'], 
                                           index=oracle.adata.obs.index, 
                                           columns=oracle.adata.var.index)
simulated_count_matrix.to_csv("simulated_count.csv")

# Get transition probability
oracle.estimate_transition_prob(n_neighbors=200,
                                knn_random=True,
                                sampled_fraction=1)

# Calculate embedding
oracle.calculate_embedding_shift(sigma_corr=0.05)

#Caution: It is very important to find the optimal scale parameter
#If the vectors are not visible, you can try a smaller scale parameter to magnify the vector length.
#However if you see large vectors in the randomized results (right panel), it means that the scale parameter is too small

# Loop through scale values from 1 to 30, stepping by 3
for scale in range(1, 30, 3):
    fig, ax = plt.subplots(1, 2, figsize=[13, 6])

    # Show quiver plot with current scale
    oracle.plot_quiver(scale=scale, ax=ax[0])
    ax[0].set_title(f"Simulated cell identity shift vector: {goi} KO, scale={scale}")

    # Show quiver plot calculated with randomized graph
    oracle.plot_quiver_random(scale=scale, ax=ax[1])
    ax[1].set_title(f"Randomized simulation vector, scale={scale}")

    # Save the plot
    plt.savefig(f"{save_folder}/quiver_plot_scale_{scale}.png")

    # Close the figure to avoid memory issues
    plt.close(fig)

#CHOOSE CORRECT SCALE
fig, ax = plt.subplots(1, 2,  figsize=[13, 6])

scale = 10
# Show quiver plot
oracle.plot_quiver(scale=scale, ax=ax[0])
ax[0].set_title(f"Simulated cell identity shift vector: {goi} KO")

# Show quiver plot that was calculated with randomized graph.
oracle.plot_quiver_random(scale=scale, ax=ax[1])
ax[1].set_title(f"Randomized simulation vector")

#n_grid : Number of grid points
#min_mass: threshold value for the cell density. The appropriate values for these parameters depends on the data
#please find appropriate values using the helper functions below

# n_grid = 40 is a good starting value.
n_grid = 40
oracle.calculate_p_mass(smooth=0.8, n_grid=n_grid, n_neighbors=200)

#Please run below to display a range of min_mass parameter values and choose a value to fit the data.
#Search for best min_mass.
oracle.suggest_mass_thresholds(n_suggestion=12)
plt.savefig(f"{save_folder}/mass_threshold_suggestions.png")

#FIND OPTIMAL MIN MASS
#according to the results the optimal min_mass is around 13
min_mass = 13
oracle.calculate_mass_filter(min_mass=min_mass, plot=True)

#FIND OPTIMAL SCALE PARAMETER

#loop through scale values
scale_values = range(1, 20, 2) 

# Loop over each scale value
for scale_simulation in scale_values:
    # Create a figure and axis for the plot
    fig, ax = plt.subplots(1, 2, figsize=[13, 6])
    
    # Plot simulation flow on grid with current scale value
    oracle.plot_simulation_flow_on_grid(scale=scale_simulation, ax=ax[0])
    ax[0].set_title(f"Simulated cell identity shift vector: Scale={scale_simulation}")
    
    # Plot randomized simulation flow on grid with current scale value
    oracle.plot_simulation_flow_random_on_grid(scale=scale_simulation, ax=ax[1])
    ax[1].set_title(f"Randomized simulation vector: Scale={scale_simulation}")
    
    # Save the plot
    plt.savefig(f"{save_folder}/simulation_flow_scale_{scale_simulation}.png")
    
    # Close the figure to avoid memory issues
    plt.close(fig)

#choose correct scale for later graphs

fig, ax = plt.subplots(1, 2,  figsize=[13, 6])

scale_simulation = 7
# Show quiver plot
oracle.plot_simulation_flow_on_grid(scale=scale_simulation, ax=ax[0])
ax[0].set_title(f"Simulated cell identity shift vector: {goi} KO")

# Show quiver plot that was calculated with randomized graph.
oracle.plot_simulation_flow_random_on_grid(scale=scale_simulation, ax=ax[1])
ax[1].set_title(f"Randomized simulation vector")
    
# Save the plot
plt.savefig(f"{save_folder}/simulation_flow_scale_{scale_simulation}.png")
    


# Plot vector field with cell cluster
fig, ax = plt.subplots(figsize=[8, 8])

oracle.plot_cluster_whole(ax=ax, s=10)
oracle.plot_simulation_flow_on_grid(scale=scale_simulation, ax=ax, show_background=False)

plt.savefig(f"{save_folder}/vector_field_cell_cluster.png")

# Visualize pseudotime
fig, ax = plt.subplots(figsize=[6,6])

sc.pl.embedding(adata=oracle.adata, basis=oracle.embedding_name, ax=ax, cmap="rainbow",
                color=["Pseudotime"], save="pseudotime_umap.png")

from celloracle.applications import Gradient_calculator

# Instantiate Gradient calculator object
gradient = Gradient_calculator(oracle_object=oracle, pseudotime_key="Pseudotime")

gradient.calculate_p_mass(smooth=0.8, n_grid=n_grid, n_neighbors=200)
gradient.calculate_mass_filter(min_mass=min_mass, plot=True)

gradient.transfer_data_into_grid(args={"method": "polynomial", "n_poly":3}, plot=True)

# Calculate graddient
gradient.calculate_gradient()

# Show results
scale_dev = 40

plt.figure(figsize=[8, 6])
gradient.visualize_results(scale=scale_dev, s=5)
plt.savefig(f"{save_folder}/gradient_visualize_results.png")

# Visualize results
fig, ax = plt.subplots(figsize=[6, 6])
gradient.plot_dev_flow_on_grid(scale=scale_dev, ax=ax)
plt.savefig(f"{save_folder}/pseudotime_gradient.png")

# Save gradient object if you want.
gradient.to_hdf5("endocardium.pseudotime.celloracle.gradient")

from celloracle.applications import Oracle_development_module

# Make Oracle_development_module to compare two vector field
dev = Oracle_development_module()

# Load development flow
dev.load_differentiation_reference_data(gradient_object=gradient)

# Load simulation result
dev.load_perturb_simulation_data(oracle_object=oracle)


# Calculate inner produc scores
dev.calculate_inner_product()
dev.calculate_digitized_ip(n_bins=10)

#ADJUST VM PARAMETERS
# Show perturbation scores
vm = .30

fig, ax = plt.subplots(1, 2, figsize=[12, 6])
dev.plot_inner_product_on_grid(vm=vm, s=50, ax=ax[0])
ax[0].set_title(f"PS")

dev.plot_inner_product_random_on_grid(vm=vm, s=50, ax=ax[1])
ax[1].set_title(f"PS calculated with Randomized simulation vector")
    
# Save the plot
plt.savefig(f"{save_folder}/perturbation_scores_vm_{vm}.png")

    
# Show perturbation scores with perturbation simulation vector field
fig, ax = plt.subplots(figsize=[6, 6])
dev.plot_inner_product_on_grid(vm=vm, s=50, ax=ax)
dev.plot_simulation_flow_on_grid(scale=scale_simulation, show_background=False, ax=ax)

plt.savefig(f"{save_folder}/{goi}_KO_simulation_vector_field_on_inner_product_color.png")

# Let's visualize the results
dev.visualize_development_module_layout_0(s=5,
                                          scale_for_simulation=scale_simulation,
                                          s_grid=50,
                                          scale_for_pseudotime=scale_dev,
                                          vm=vm)

plt.savefig(f"{save_folder}/{goi}_KO_all_results.png")
