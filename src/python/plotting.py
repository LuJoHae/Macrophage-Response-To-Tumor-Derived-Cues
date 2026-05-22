from src.python.make_similarity_matrix import OUTPUT_DIR


def p_value_to_astriks(p):
    return "****" if p < 0.0001 else "***" if p < 0.001 else "**" if p < 0.01 else "*"  if p < 0.05 else ""


def calc_astriks(heatmap_data, heatmap_data_random):
    heatmap_data_random = np.array([x.values for x in heatmap_data_random])
    col_means = np.nanmean(heatmap_data_random, axis=0)
    mask = np.isnan(heatmap_data_random)
    heatmap_data_random = np.where(mask, col_means, heatmap_data_random)
    heatmap_data_p_values = 1 - (
                (heatmap_data.values[np.newaxis, :, :] > heatmap_data_random).sum(
                    axis=0) / (heatmap_data_random.shape[0] + 1))
    heatmap_data_p_values = pd.DataFrame(heatmap_data_p_values,
                                         index=heatmap_data.index,
                                         columns=heatmap_data.columns)
    heatmap_data_p_values.to_csv(OUTPUT_DIR / "01-p_values.tsv", float_format='%+.4f',
                                 sep="\t", index=True)
    heatmap_data_astriks = np.vectorize(p_value_to_astriks)(heatmap_data_p_values)
    heatmap_data_astriks = pd.DataFrame(heatmap_data_astriks,
                                        index=heatmap_data_p_values.index,
                                        columns=heatmap_data_p_values.columns)
    heatmap_data_astriks.to_csv(OUTPUT_DIR / "01-significance_levels.tsv", sep="\t",
                                index=True)
    return heatmap_data_astriks


def draw_astriks(ax, heatmap_data_astriks):
    for cytokine in heatmap_data_astriks.index:
        for cluster in heatmap_data_astriks.columns:
            ax.text(
                x=cluster,
                y=cytokine,
                s=heatmap_data_astriks.loc[cytokine, cluster],
                # The column with your asterisks
                color='white',  # Contrast against "Oranges" palette
                va='center',  # Vertical alignment
                ha='center',  # Horizontal alignment
                fontsize=8,
                fontweight='bold'
            )


def add_bar_y(ax, y0, y1, text, y_ext=0.5, x_pad=4.0, color="grey"):
    x, _ = ax.get_xlim()
    x =- x_pad
    line, = ax.plot([x, x],
            [y0-y_ext, y1+y_ext],
            color=color, clip_on=False, linewidth=4)
    line.set_solid_joinstyle("miter")
    line.set_solid_capstyle("butt")
    ax.text(x-0.5, (y0+y1)/2, text, va="center", ha="right", rotation=0)


def make_stimulus_cluster_similarity_plot(heatmap_data, ax, stimulus_groups, cytokines, x_pad=5.5, vmax=2.0):

    heatmap_data_plot = heatmap_data.reset_index().melt(id_vars="cytokine", value_name="similarity_score")
    heatmap_data_plot = heatmap_data_plot.loc[heatmap_data_plot["cytokine"].isin(cytokines)]
    heatmap_data_plot = heatmap_data_plot[heatmap_data_plot["cytokine"].isin(cytokines)]
    heatmap_data_plot["stimulus_group"] = heatmap_data_plot["cytokine"].map({
        'ADO': "Metabolite",
        'BMP7': "Cytokine",
        'CCL2': "Cytokine",
        'CCL5': "Cytokine",
        'GABA': "Metabolite",
        'IL33': "Cytokine",
        'K': "Metabolite",
        'LAC-LOW': "Metabolite",
        'LIF': "Cytokine",
        'M1': "Control",
        'M2a': "Control",
        'M2c': "Control",
        'OLEATE': "Metabolite",
        'OSM': "Cytokine",
        'SUCC': "Metabolite",
        'TCM1': "TCM",
        'TCM2': "TCM",
        'TCM3': "TCM",
        'TCM4': "TCM",
        'TGFb-IL33': "Complex",
        'TGFb': "Cytokine",
        'VEGF': "Cytokine",
        "Untreated": "Control"
    })
    heatmap_data_plot["stimulus_group"] = pd.Categorical(heatmap_data_plot["stimulus_group"], categories=stimulus_groups, ordered=True)
    # heatmap_data_plot['cytokine'] = heatmap_data_plot['cytokine'].cat.remove_unused_categories()
    heatmap_data_plot = heatmap_data_plot.sort_values(by=["stimulus_group", "cytokine"], ascending=False).reset_index()
    heatmap_data_plot['cytokine'] = pd.Categorical(heatmap_data_plot['cytokine'], categories=cytokines, ordered=True)

    norm = mcolors.Normalize(vmin=0, vmax=vmax, clip=True)


    # heatmap_data_plot["cytokine"] = heatmap_data_plot["cytokine"].cat.remove_unused_categories()
    # heatmap_data_plot["cytokine"].cat.remove_unused_categories()

    heatmap_data_plot['cytokine'] = pd.Categorical(
        heatmap_data_plot['cytokine'],
        categories=cytokines,
        ordered=True
    )

    sns.scatterplot(
        data=heatmap_data_plot,
        x="cluster_label", y="cytokine", hue="similarity_score",
        legend=False, s=180, palette="Oranges",
        marker="s", edgecolor="black", linewidth=1,
        hue_norm=norm,
        sizes=(1, 120),
        ax=ax
    )

    # Add colorbar linked to this axes
    sm = mpl.cm.ScalarMappable(cmap="Oranges", norm=norm)
    _ = plt.colorbar(sm, ax=ax)

    ax.set_xlim(-0.5, 22.5)
    ax.set_ylim(-0.5, len(cytokines) - 0.5)
    ax.tick_params(axis='x', rotation=90)
    ax.set_xlabel(None)
    ax.set_ylabel(None)

    stimulus_groups = heatmap_data_plot.drop_duplicates(subset="cytokine").value_counts("stimulus_group").sort_index(ascending=True)
    print("stim groups", stimulus_groups)
    ax.set_ylim(ax.get_ylim()[::-1])
    pos_y = 0
    color_toggle = cycle(["#505050", "#a0a0a0"])
    for name, value in stimulus_groups.items():
        print(name, value)
        add_bar_y(ax, pos_y, pos_y+value-1, name, color=next(color_toggle))
        pos_y += value

    for spine in ax.spines.values():
        spine.set_visible(False)

    ax.grid()
    ax.set_axisbelow(True)
