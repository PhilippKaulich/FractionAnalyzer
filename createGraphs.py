# -*- coding: utf-8 -*-
"""
Created on Sat Nov  6 13:55:41 2021

@author: Phili

All plots of the Fraction Analyzer. Every plot function creates its own
figure; the GUI collects the new figures and shows them embedded, scripts
get normal matplotlib windows.
"""

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.stats
import seaborn as sns
from matplotlib_venn import venn2, venn2_circles

from Settings import Settings
from Exporter import Exporter
import MyTools


# --------------------------------------------------------------------------
# Common style
# --------------------------------------------------------------------------
COLOR_1 = Settings.color_dataset_1
COLOR_2 = Settings.color_dataset_2

plt.rcParams.update({
    "figure.dpi": 110,
    "figure.figsize": (7.5, 4.6),
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "axes.grid.axis": "y",
    "grid.color": "#e3e6ea",
    "grid.linewidth": 0.8,
    "axes.axisbelow": True,
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "axes.labelsize": 10,
    "xtick.labelsize": 8,
    "ytick.labelsize": 9,
    "legend.frameon": False,
    "font.family": "sans-serif",
})


def _show():
    """plt.show() only for interactive backends (the GUI uses Agg and embeds
    the figures itself)."""
    if mpl.get_backend().lower() not in ("agg", "pdf", "svg", "ps", "cairo",
                                         "template"):
        plt.show()


def calculate_orthogonality(x, y, number_of_bins):
    """Orthogonality according to Gilar et al. (2005), Anal. Chem. 77, 6426.

    O = (sum(bins) - sqrt(P_max)) / (0.63 * P_max)
    with P_max = number_of_bins**2 (total number of bins of the 2D grid).
    """
    hist = np.histogram2d(np.asarray(x, dtype=float),
                          np.asarray(y, dtype=float), bins=number_of_bins)[0]
    p_max = number_of_bins ** 2
    occupied = np.count_nonzero(hist)
    return (occupied - number_of_bins) / (0.63 * p_max)


def pvalue_to_stars(p_value, thresholds = None):
    """Map a p-value to '***', '**', '*' or 'ns' (Settings.pvalue_thresholds)."""
    for threshold, stars in (thresholds or Settings.pvalue_thresholds):
        if p_value <= threshold:
            return stars
    return "ns"


def ttest_pvalue(values_1, values_2):
    """Two sided independent t-test; nan if it cannot be computed."""
    if len(values_1) < 2 or len(values_2) < 2:
        return float("nan")
    return float(scipy.stats.ttest_ind(values_1, values_2).pvalue)


def set_fraction_labels(ax, names, positions = None, axis = "x"):
    """Readable fraction labels: common prefix/suffix of the raw file names
    removed, rotated if long."""
    labels = MyTools.MyTools.short_labels(names)
    positions = list(range(len(labels))) if positions is None else positions
    longest = max((len(l) for l in labels), default=0)
    rotation = 0 if longest <= 3 and len(labels) <= 30 else 90
    if axis == "x":
        ax.set_xticks(positions)
        ax.set_xticklabels(labels, rotation=rotation)
    else:
        ax.set_yticks(positions)
        ax.set_yticklabels(labels, rotation=0)
    return labels


class createGraphs:
    """Plots of the analyses; tables are exported to save_path if
    export_enabled."""
    def __init__(self, save_path):
        self.path = save_path
        self.MyTools = MyTools.MyTools()
        self.Exporter = Exporter(save_path)
        # controlled by the "Export" checkbox of the GUI
        self.export_enabled = True


    # ------------------------------------------------------------------
    # Single dataset
    # ------------------------------------------------------------------
    def plot_orthogonality(self, x, y, number_of_bins = 100, show_plot = True,
                           labels = ("1st Dimension", "2nd Dimension")):
        """Scatter plot with linear fit and 2D histogram; returns
        (r_squared, orthogonality)."""
        x = np.asarray(x, dtype=float)
        y = np.asarray(y, dtype=float)
        slope, intercept, r_value, p_value, std_err = scipy.stats.linregress(x, y)
        orthogonality = calculate_orthogonality(x, y, number_of_bins)
        if show_plot:
            fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.6))
            ax1.scatter(x, y, s=4, alpha=0.25, color=COLOR_1, linewidths=0)
            xs = np.array([x.min(), x.max()])
            ax1.plot(xs, slope * xs + intercept, color=COLOR_2, lw=1.5)
            ax1.set_title("Correlation (R² = {:.3f})".format(r_value**2))
            ax1.set_xlabel(labels[0])
            ax1.set_ylabel(labels[1])

            hist, x_edges, y_edges = np.histogram2d(x, y, bins=number_of_bins)
            mesh = ax2.pcolormesh(x_edges, y_edges, hist.T,
                                  cmap=Settings.heatmap_colormap)
            fig.colorbar(mesh, ax=ax2, label="Count")
            ax2.grid(False)
            ax2.set_title("Orthogonality = {:.1%}".format(orthogonality))
            ax2.set_xlabel(labels[0])
            ax2.set_ylabel(labels[1])
            fig.tight_layout()
            _show()
        print("R^2 = {:.3f}, orthogonality = {:.3f}".format(r_value**2,
                                                          orthogonality))
        return r_value**2, orthogonality


    def plot_number_peptides_in_fractions(self, count_dict, export = True):
        count_dict = dict(sorted(count_dict.items()))
        x, y = list(count_dict.keys()), list(count_dict.values())
        fig, ax = plt.subplots()
        bars = ax.bar([str(i) for i in x], y, color=COLOR_1)
        total = sum(y)
        for bar, value in zip(bars, y):
            ax.annotate("{:.1f}%".format(value / total * 100),
                        (bar.get_x() + bar.get_width() / 2, bar.get_height()),
                        xytext=(0, 2), textcoords="offset points",
                        ha="center", va="bottom", fontsize=7)
        ax.set_title("Peptides identified in n fractions")
        ax.set_xlabel("#Fractions")
        ax.set_ylabel("#Peptides")
        fig.tight_layout()
        _show()
        if export and self.export_enabled:
            self.Exporter.export_dict(count_dict,
                                      Settings.peptides_in_number_fractions)


    def plot_feature_distribution(self, name_list, feature_distribution,
                                  feature, show_data_points = True,
                                  export = True):
        fig, ax = plt.subplots()
        positions = list(range(len(name_list)))
        data = [np.asarray(values, dtype=float) for values in feature_distribution]
        non_empty = [(p, d) for p, d in zip(positions, data) if len(d)]
        if non_empty:
            ax.boxplot([d for _, d in non_empty],
                       positions=[p for p, _ in non_empty], widths=0.6,
                       showfliers=False, patch_artist=True,
                       boxprops=dict(facecolor="#dbe4ee", color=COLOR_1),
                       medianprops=dict(color=COLOR_2, lw=1.5),
                       whiskerprops=dict(color=COLOR_1),
                       capprops=dict(color=COLOR_1))
        if show_data_points:
            rng = np.random.default_rng(0)
            for p, d in non_empty:
                ax.scatter(p + rng.uniform(-0.2, 0.2, len(d)), d, s=2,
                           alpha=0.15, color=COLOR_1, linewidths=0)
        set_fraction_labels(ax, name_list, positions)
        ax.set_xlim(-0.6, len(name_list) - 0.4)
        ax.set_title("{} per fraction".format(feature))
        ax.set_xlabel("Fraction")
        ax.set_ylabel(feature)
        fig.tight_layout()
        _show()
        if export and self.export_enabled:
            self.Exporter.export_list_of_lists(feature_distribution,
                                        Settings.fractions_feature_distribution,
                                        name_list)


    def plot_elution_distribution(self, count_dict, peptide):
        names, counts = list(count_dict.keys()), list(count_dict.values())
        fig, ax = plt.subplots()
        ax.bar(range(len(names)), counts, color=COLOR_1)
        set_fraction_labels(ax, names)
        ax.set_title(peptide)
        ax.set_xlabel("Fraction")
        ax.set_ylabel("#PSMs")
        fig.tight_layout()
        _show()


    def plot_overlap_heatmap(self, df, title = "Overlap coefficient"):
        n = len(df.index)
        fig, ax = plt.subplots(figsize=(7, 6))
        annot = n <= 12
        sns.heatmap(df * 100, vmin=0, vmax=100, cmap=Settings.heatmap_colormap,
                    annot=annot, fmt=".0f", ax=ax,
                    annot_kws={"size": 7},
                    cbar_kws={"shrink": 0.8, "ticks": [0, 50, 100],
                              "format": "%.0f%%",
                              "label": "Overlap coefficient"})
        set_fraction_labels(ax, list(df.columns),
                            [i + 0.5 for i in range(n)])
        set_fraction_labels(ax, list(df.index), [i + 0.5 for i in range(n)],
                            axis="y")
        ax.grid(False)
        ax.set_title(title)
        ax.set_xlabel("Fraction")
        ax.set_ylabel("Fraction")
        fig.tight_layout()
        _show()


    def plot_feature_identifications(self, df):
        names = list(df.index)
        x = np.arange(len(names))
        width = 0.4
        fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7.5, 7), sharex=True)
        ax1.bar(x - width / 2, df["#PSMs"], width, label="PSMs", color=COLOR_1)
        ax1.bar(x + width / 2, df["#Peptides"], width, label="Peptides",
                color=COLOR_2)
        ax1.set_ylabel("#Identifications")
        ax1.set_title("Identifications per fraction")
        ax1.legend(ncol=2)

        ax2.plot(x, df["#CumulativePeptides"], "o-", ms=4,
                 label="Peptides (cumulative)", color=COLOR_1)
        ax2.plot(x, df["#CumulativeProteins"], "s-", ms=4,
                 label="Proteins (cumulative)", color=COLOR_2)
        ax2.set_ylabel("#Identifications")
        ax2.set_xlabel("Fraction")
        ax2.set_title("Cumulative identifications")
        ax2.legend()
        set_fraction_labels(ax2, names, list(x))
        fig.tight_layout()
        _show()


    def plot_distributions_histogram(self, data, feature):
        fig, ax = plt.subplots()
        ax.hist(data, 50, color=COLOR_1, alpha=0.85)
        ax.set_title("Distribution of {} (n = {})".format(feature, len(data)))
        ax.set_xlabel(feature)
        ax.set_ylabel("Count")
        fig.tight_layout()
        _show()


    # ------------------------------------------------------------------
    # Comparison of datasets
    # ------------------------------------------------------------------
    def plot_elution_difference(self, difference_list):
        fig, ax = plt.subplots()
        ax.hist(difference_list, bins=50, color=COLOR_1, alpha=0.85)
        ax.axvline(0, color=COLOR_2, lw=1)
        ax.set_title("Elution difference of shared peptides (n = {})"
                     .format(len(difference_list)))
        ax.set_xlabel("Mean fraction dataset 2 - mean fraction dataset 1")
        ax.set_ylabel("#Peptides")
        fig.tight_layout()
        _show()


    def plot_comparison_distributions_histogram(self, data_1, data_2, feature,
                                        density = False, labels = ["1", "2"],
                                        show_boxplot = False):
        if show_boxplot:
            fig, (ax, ax_box) = plt.subplots(
                1, 2, figsize=(10, 4.6), gridspec_kw={"width_ratios": [3, 1]})
        else:
            fig, ax = plt.subplots()
        bins = np.histogram_bin_edges(np.concatenate(
            [np.asarray(data_1, dtype=float), np.asarray(data_2, dtype=float)]),
            bins=50)
        ax.hist(data_1, bins, density=density, color=COLOR_1, alpha=0.55,
                label=labels[0])
        ax.hist(data_2, bins, density=density, color=COLOR_2, alpha=0.55,
                label=labels[1])
        ax.legend()
        ax.set_xlabel(feature)
        ax.set_ylabel("Density" if density else "Count")
        ax.set_title("Distribution of {}".format(feature))
        if show_boxplot:
            box = ax_box.boxplot([data_1, data_2], widths=0.6,
                                 showfliers=False, patch_artist=True,
                                 medianprops=dict(color="black"))
            for patch, color in zip(box["boxes"], [COLOR_1, COLOR_2]):
                patch.set_facecolor(color)
                patch.set_alpha(0.55)
            ax_box.set_xticks([1, 2])
            ax_box.set_xticklabels(labels[:2])
            ax_box.set_ylabel(feature)
        fig.tight_layout()
        _show()


    @staticmethod
    def _combine(dataframes):
        return pd.concat(dataframes, ignore_index=True, sort=False)


    def plot_comparison_distributions_boxplot(self, datasets, feature):
        """ """
        combined_df = self._combine(datasets)
        fig, ax = plt.subplots()
        sns.boxplot(data=combined_df, x="Dataset", y=feature, hue="Dataset",
                    showfliers=False, palette="colorblind", ax=ax,
                    legend=False)
        ax.set_title("{} of all datasets".format(feature))
        ax.set_xlabel("Dataset")
        ax.set_ylabel(feature)
        fig.tight_layout()
        _show()


    def plot_comparison_fractions_identifications(self, list_1, list_2,
                                        name_list, ident, labels = ["1", "2"]):
        x = np.arange(len(name_list))
        width = 0.4
        fig, ax = plt.subplots()
        ax.bar(x - width / 2, list_1, width, label=labels[0], color=COLOR_1)
        ax.bar(x + width / 2, list_2, width, label=labels[1], color=COLOR_2)
        set_fraction_labels(ax, name_list, list(x))
        ax.set_title(ident.replace("#", "") + " per fraction")
        ax.set_ylabel(ident)
        ax.set_xlabel("Fraction")
        ax.set_xlim(-0.6, len(name_list) - 0.4)
        ax.legend(ncol=2)
        fig.tight_layout()
        _show()


    def plot_comparison_fractions_feature(self, df_1, df_2, feature,
                                          labels = ["1", "2"],
                                          show_data = True,
                                          show_statistics = True):
        combined_df = self._combine([df_1, df_2])
        # all fractions of both datasets (different fractionations possible)
        combined_df["name"] = combined_df["name"].astype(str)
        order = MyTools.MyTools.fraction_union(combined_df["name"].unique())
        x, y, hue = "name", feature, "Dataset"
        palette = {"Dataset_1": COLOR_1, "Dataset_2": COLOR_2}
        fig, ax = plt.subplots(figsize=(max(7.5, 0.45 * len(order) + 2), 4.8))
        bp = sns.boxplot(data=combined_df, x=x, y=y, hue=hue, palette=palette,
                         order=order, hue_order=["Dataset_1", "Dataset_2"],
                         showfliers=False, ax=ax, boxprops=dict(alpha=0.6))
        if show_data:
            sns.stripplot(data=combined_df, x=x, y=y, hue=hue,
                          palette=palette, alpha=0.1, size=2, dodge=True,
                          order=order, hue_order=["Dataset_1", "Dataset_2"],
                          ax=ax, legend=False)
        set_fraction_labels(ax, order)
        ax.set_xlabel("Fraction")
        ax.set_ylabel(feature)
        ax.set_title("{} per fraction".format(feature), loc="left")
        handles, _ = bp.get_legend_handles_labels()
        ax.legend(handles[0:2], labels[0:2], loc="lower right",
                  bbox_to_anchor=(1, 1.0), ncol=2, borderaxespad=0.2)
        test_results = []
        values_1 = df_1.groupby(df_1["name"].astype(str))[feature].apply(list)
        values_2 = df_2.groupby(df_2["name"].astype(str))[feature].apply(list)
        for index, fraction in enumerate(order):
            feature_list_1 = values_1.get(fraction, [])
            feature_list_2 = values_2.get(fraction, [])
            cohens_d = self.MyTools.calculate_cohens_d(feature_list_1,
                                                       feature_list_2)
            p_value = ttest_pvalue(feature_list_1, feature_list_2)
            test_results.append((fraction, p_value, cohens_d))
            if show_statistics:
                self._annotate_pair(bp, index, feature_list_1, feature_list_2,
                                    p_value)
        if show_statistics:
            for fraction, p_value, cohens_d in test_results:
                print("{}: t-test p = {:.3g} ({}), Cohen's d = {:.2f}".format(
                    fraction, p_value, pvalue_to_stars(p_value), cohens_d))
        fig.tight_layout()
        _show()
        return test_results

    @staticmethod
    def _annotate_pair(ax, position, values_1, values_2, p_value,
                       offset = 0.2):
        """Bracket with significance stars above two dodged boxes."""
        values = np.asarray(list(values_1) + list(values_2), dtype=float)
        if values.size == 0 or np.isnan(p_value):
            return
        q1, q3 = np.percentile(values, [25, 75])
        top = values[values <= q3 + 1.5 * (q3 - q1)].max()
        y_min, y_max = ax.get_ylim()
        height = 0.02 * (y_max - y_min)
        y = top + height
        ax.plot([position - offset, position - offset, position + offset,
                 position + offset], [y, y + height, y + height, y],
                lw=0.8, color="black")
        ax.text(position, y + height, pvalue_to_stars(p_value),
                ha="center", va="bottom", fontsize=7)


    def _venn(self, ax, l1, l2, labels, title):
        unique_1, unique_2, overlap = self.MyTools.calculate_overlap(l1, l2)
        subset = (len(unique_1), len(unique_2), len(overlap))
        total = max(sum(subset), 1)
        venn2(subsets=subset, set_labels=(labels[0], labels[1]),
              set_colors=(COLOR_1, COLOR_2), alpha=0.45, ax=ax,
              subset_label_formatter=lambda x: "{}\n({:.0%})".format(x, x / total))
        venn2_circles(subsets=subset, linewidth=0.8, color="#333333", ax=ax)
        ax.set_title(title)
        return subset

    def plot_comparison_overlap(self, l1, l2 , labels = ["1", "2"],
                                title = ""):
        fig, ax = plt.subplots(figsize=(5.5, 4.6))
        self._venn(ax, l1, l2, labels, title)
        fig.tight_layout()
        _show()

    def plot_comparison_overlaps(self, pairs, labels = ["1", "2"]):
        """Several Venn diagrams side by side; pairs = {title: (l1, l2)}"""
        fig, axes = plt.subplots(1, len(pairs), figsize=(5 * len(pairs), 4.6))
        axes = np.atleast_1d(axes)
        for ax, (title, (l1, l2)) in zip(axes, pairs.items()):
            self._venn(ax, l1, l2, labels, title)
        fig.tight_layout()
        _show()


    def plot_comparison_elution_distribution(self, count_dict_1, count_dict_2,
                                             feature, labels):
        """count dicts on the same fractions (see CompareData._align)"""
        x1, y1 = list(count_dict_1.keys()), list(count_dict_1.values())
        y2 = [count_dict_2.get(name, 0) for name in x1]
        x = np.arange(len(x1))
        fig, ax = plt.subplots()
        ax.bar(x - 0.2, y1, 0.4, label=labels[0], color=COLOR_1)
        ax.bar(x + 0.2, y2, 0.4, label=labels[1], color=COLOR_2)
        set_fraction_labels(ax, x1, list(x))
        ax.legend(ncol=2)
        ax.set_title(feature)
        ax.set_xlabel("Fraction")
        ax.set_ylabel("#PSMs")
        fig.tight_layout()
        _show()
