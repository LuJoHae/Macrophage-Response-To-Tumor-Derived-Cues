from src.python.calc_similarity_scores import calc_mean_distances


def randomize_cytokine(var, i):
    rs = np.random.RandomState(seed=i)

    # 1. Define a helper function to shuffle individual groups
    def shuffle_func(group_series):
        # We only want to shuffle non-untreated values
        mask = group_series != "Untreated"
        if mask.any():
            # Extract, shuffle, and put back
            vals = group_series[mask].values
            group_series.loc[mask] = rs.permutation(vals)
        return group_series

    # 2. Use transform to apply this per donor
    # This keeps the original index, so it aligns perfectly with 'var'
    var["cytokine"] = var.groupby("donor", observed=False)["cytokine"].transform(shuffle_func)
    return var


def randomize_both(var, i):
    rs = np.random.RandomState(seed=i)
    untreated_mask = var["cytokine"] == "Untreated"
    var.loc[~untreated_mask, "cytokine"] = rs.permutation(var.loc[~untreated_mask, "cytokine"].values)
    var.loc[untreated_mask, "cytokine"] = "Untreated"
    var["donor"] = rs.permutation(var["donor"].values)
    return var


def shuffle_excluding_val(group, exclude_val, seed):
    # Ensure group is treated as a 1D Series
    s = pd.Series(group).squeeze()

    # If the group is empty or squeeze didn't result in a Series, return as is
    if s.empty or getattr(s, 'ndim', 1) > 1:
        return s

    vals = s.values
    mask = vals != exclude_val

    # Only proceed if there are values to shuffle
    if mask.any():
        to_shuffle = vals[mask]

        rng = np.random.default_rng(seed=seed)
        shuffled = rng.permutation(to_shuffle)

        # Create result and fill
        result_vals = vals.copy()
        result_vals[mask] = shuffled
        return pd.Series(result_vals, index=s.index)

    return s


def calc_random_data(distances_random_, i):
    print(f"This outer seed: {i}")
    distances_random = distances_random_.copy()
    distances.var["cytokine"] = (
        distances.var.groupby('donor', observed=False)['cytokine']
        .transform(lambda x: shuffle_excluding_val(x, exclude_val="Untreated", seed=i))
    )
    data_random = calc_mean_distances(distances_random)
    # data_random.to_hdf(Path(f"./data/data_random/data_random_{i:06d}.h5pd"), key="data_random")
    return data_random
