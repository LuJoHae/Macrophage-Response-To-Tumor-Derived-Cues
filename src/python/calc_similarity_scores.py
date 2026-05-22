def calc_mean_distances(distances):
    data = []
    for cluster_label, cluster in distances.obs["cluster_label"].groupby(distances.obs["cluster_label"], observed=False).apply(lambda g: (distances[g.index])).items():
        for cytokine_label, cytokine in cluster.var["sample"].groupby(cluster.var["sample"], observed=False).apply(lambda g: cluster.copy()[:, g.index]).items():
            data.append((cytokine_label, cluster_label, cytokine.X.mean()))
    data = pd.DataFrame(data, columns=["sample", "cluster_label", "distance"])
    data["distance"] = data["distance"].astype(float)
    return data


def calc_second_order_differences(data):
    # 1. Group by both columns and calculate mean
    group_means = data.groupby(["cluster_label", "cytokine"], observed=False)["distance"].mean()

    # 2. Get the 'untreated' mean for each cluster
    untreated_means = group_means.xs("Untreated", level="cytokine")

    # 3. Calculate differences
    diffs = -group_means.subtract(untreated_means, level="cluster_label")

    # 4. Convert the resulting Series into a clean DataFrame
    final_df = diffs.reset_index(name="distance_diff")

    pivoted_df = final_df.pivot(index="cluster_label", columns="cytokine", values="distance_diff").T
    pivoted_df =  pivoted_df.drop("Untreated")
    return pivoted_df


def row_standardize_second_order_differences(df):
    heatmap_data = df.sub(df.mean(axis=1), axis=0).div(df.std(axis=1), axis=0)
    return heatmap_data


def col_standardize_second_order_differences(df):
    heatmap_data = df.sub(df.mean(axis=0), axis=1).div(df.std(axis=0), axis=1)
    return heatmap_data
