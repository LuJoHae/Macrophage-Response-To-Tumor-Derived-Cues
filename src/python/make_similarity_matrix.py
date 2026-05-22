import numpy as np
from pathlib import Path
import pandas as pd
import anndata as ad
import seaborn as sns
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from sklearn.metrics import pairwise_distances
from statsmodels.stats.multitest import multipletests
import matplotlib as mpl
import numpy as np
from itertools import cycle
from joblib import Parallel, delayed

from src.python.calc_similarity_scores import calc_mean_distances, \
    calc_second_order_differences, row_standardize_second_order_differences, \
    col_standardize_second_order_differences
from src.python.plotting import p_value_to_astriks, draw_astriks, \
    make_stimulus_cluster_similarity_plot

OUTPUT_DIR = Path("./output-short")

def pipeline(distances, save=False):
    data_big = calc_mean_distances(distances)
    data = pd.merge(data_big, distances.var, on='sample', how='outer')#.groupby(["cytokine", "cluster_label"])["distance"].mean().reset_index()
    data["distance"] = data["distance"].astype(float)
    heatmap_data = calc_second_order_differences(data)
    heatmap_data_row_norm = row_standardize_second_order_differences(heatmap_data)
    heatmap_data_col_norm = col_standardize_second_order_differences(heatmap_data_row_norm)

    # Data
    data.to_csv(OUTPUT_DIR / "00-mean_distances.tsv", float_format='%+.8e', sep="\t", index=False)
    heatmap_data.to_csv(OUTPUT_DIR / "01-mean_second_order_difference.tsv", float_format='%+.8e', sep="\t", index=True)
    heatmap_data_row_norm.to_csv(OUTPUT_DIR / "02-mean_second_order_difference_cytokine_normalized.tsv", float_format='%+.2f', sep="\t", index=True)
    heatmap_data_col_norm.to_csv(OUTPUT_DIR / "03-mean_second_order_difference_cluster_normalized.tsv", float_format='%+.2f', sep="\t", index=True)

    # P-values
    heatmap_data_randoms = []
    heatmap_data_row_norm_randoms = []
    heatmap_data_col_norm_randoms = []
    n = 100_000
    for i in range(n):
        untreated_mask = (data["cytokine"]=="Untreated")
        data.loc[~untreated_mask, "cytokine"] = data.loc[~untreated_mask, "cytokine"].sample(frac=1).values

        heatmap_data_random = calc_second_order_differences(data)
        heatmap_data_randoms.append(heatmap_data_random)

        heatmap_data_row_norm_random = row_standardize_second_order_differences(heatmap_data_random)
        heatmap_data_row_norm_randoms.append(heatmap_data_row_norm_random)

        heatmap_data_col_norm_random = col_standardize_second_order_differences(heatmap_data_row_norm_random)
        heatmap_data_col_norm_randoms.append(heatmap_data_col_norm_random)

    p_values = 1 - ((heatmap_data.values[np.newaxis, :, :] > heatmap_data_randoms).sum(axis=0)/(n+1))
    astriks = pd.DataFrame(np.vectorize(p_value_to_astriks)(p_values), index=heatmap_data.index, columns=heatmap_data.columns)
    p_values_row_norm = 1 - ((heatmap_data_row_norm.values[np.newaxis, :, :] > heatmap_data_row_norm_randoms).sum(axis=0)/n)
    astriks_row_norm = pd.DataFrame(np.vectorize(p_value_to_astriks)(p_values_row_norm), index=heatmap_data_row_norm.index, columns=heatmap_data_row_norm.columns)
    p_values_col_norm = 1 - ((heatmap_data_col_norm.values[np.newaxis, :, :] > heatmap_data_col_norm_randoms).sum(axis=0)/n)
    p_values_col_norm = pd.DataFrame(p_values_col_norm, index=heatmap_data_col_norm.index, columns=heatmap_data_col_norm.columns)
    astriks_col_norm = pd.DataFrame(np.vectorize(
        p_value_to_astriks)(p_values_col_norm.values), index=heatmap_data_col_norm.index, columns=heatmap_data_col_norm.columns)

    cytokines = ["ADO", "K", "LAC-LOW", "OLEATE", "TGFb", "TCM1", "TCM2", "TCM3", "TCM4", "M1", "M2a", "M2c"]
    # cytokines = ["ADO", "K", "LAC-LOW", "OLEATE", "SUCC", "GABA", "BMP7", "CCL2", "CCL5", "IL33", "LIF", "OSM", "TGFb", "VEGF", "TCM1", "TCM2", "TCM3", "TCM4", "M1", "M2a", "M2c", "TGFb-IL33"]
    heatmap_data = heatmap_data.reindex(cytokines)

    # Plots
    rename_dict = {"K": "K+", "TGFb": "TGF-$\\beta$", "LAC-LOW": "Lactate", "TGFb-IL33": "TGF$\\beta$-IL33"}
    stimulus_groups=["Metabolite", "Cytokine", "TCM", "Control", "Complex"]
    y_size = 4.3 # 8
    fig, ax = plt.subplots(1, 1, figsize=(10, y_size))
    make_stimulus_cluster_similarity_plot(heatmap_data, ax, stimulus_groups=stimulus_groups, cytokines=cytokines, vmax=1e6)
    draw_astriks(ax, astriks)
    ax.set_yticklabels([rename_dict.get(x, x) for x in heatmap_data.index])
    if save:
        plt.savefig(OUTPUT_DIR / "01-dotplot.pdf", bbox_inches='tight')

    fig, ax = plt.subplots(1, 1, figsize=(10, y_size))
    make_stimulus_cluster_similarity_plot(heatmap_data_row_norm, ax, stimulus_groups=stimulus_groups, cytokines=cytokines)
    draw_astriks(ax, astriks_row_norm)
    ax.set_yticklabels([rename_dict.get(x, x) for x in heatmap_data.index])
    if save:
        plt.savefig(OUTPUT_DIR / "02-dotplot.pdf", bbox_inches='tight')

    fig, ax = plt.subplots(1, 1, figsize=(10, y_size))
    make_stimulus_cluster_similarity_plot(heatmap_data_col_norm, ax, stimulus_groups=stimulus_groups, cytokines=cytokines)
    draw_astriks(ax, astriks_col_norm)
    ax.set_yticklabels([rename_dict.get(x, x) for x in heatmap_data.index])

    if save:
        plt.savefig(OUTPUT_DIR / "03-dotplot.pdf", bbox_inches='tight')
    return heatmap_data_col_norm

def main():
    distances_ = ad.read_h5ad("distances.h5ad")
    distances = distances_.copy()
    _ = pipeline(distances, save=True)