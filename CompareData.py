# -*- coding: utf-8 -*-
"""
Created on Fri Dec  2 22:47:36 2022

@author: Phili
"""


import pandas as pd

import createGraphs
import MyTools


def _union(names_1, names_2):
    """Fraction names of both datasets (see MyTools.fraction_union); warns
    if they have nothing in common."""
    if not {str(n) for n in names_1} & {str(n) for n in names_2}:
        print("The datasets have no fraction name in common - did you "
              "assign fraction numbers (tab Fractions)?")
    return MyTools.MyTools.fraction_union(names_1, names_2)


def _align(count_1, count_2):
    """{fraction: #PSMs} of both datasets on the union of the fractions."""
    union = MyTools.MyTools.fraction_union(count_1, count_2)
    count_1 = {str(k): v for k, v in count_1.items()}
    count_2 = {str(k): v for k, v in count_2.items()}
    return ({name: count_1.get(name, 0) for name in union},
            {name: count_2.get(name, 0) for name in union})


def dataset_labels(dataset_1, dataset_2):
    """Names of the datasets for legends and table columns."""
    return [dataset_1.ReadPSMs.dataset_name, dataset_2.ReadPSMs.dataset_name]


class CompareData:
    def __init__(self, save_path = "Results"):
        self.createGraphs = createGraphs.createGraphs(save_path)
        self.MyTools = MyTools.MyTools()


    @staticmethod
    def _labelled_copy(dataset, label, feature = None):
        """Copy of the PSM table with a 'Dataset' column (the original
        dataset is not modified) and, if needed, pI / GRAVY columns."""
        df = dataset.ReadPSMs.psms_df
        if feature is None:
            return df.assign(Dataset=label)
        df = dataset._with_feature(df, feature)
        return df.assign(**{"Dataset": label,
                            feature: dataset.MyTools.to_float_list(df[feature])})


    def all_feature_distributions(self, dataset_1, dataset_2, feature):
        feature_list_1 = dataset_1.analyze_distribution_all_identifications(
                                    dataset_1.ReadPSMs.psms_df, feature = feature,
                                    show_plot = False)
        feature_list_2 = dataset_2.analyze_distribution_all_identifications(
                                    dataset_2.ReadPSMs.psms_df, feature = feature,
                                    show_plot = False)
        labels = dataset_labels(dataset_1, dataset_2)
        self.createGraphs.plot_comparison_distributions_histogram(feature_list_1,
            feature_list_2, feature, labels = labels, show_boxplot = True)
        self.createGraphs.plot_comparison_distributions_histogram(feature_list_1,
            feature_list_2, feature, density = True, labels = labels,
            show_boxplot = False)
        return feature_list_1, feature_list_2


    def fractions_identifications(self, dataset_1, dataset_2):
        identifications_df_1 = dataset_1.analyze_fractions_by_identifications(
                                    dataset_1.ReadPSMs.psms_df, False)
        identifications_df_2 = dataset_2.analyze_fractions_by_identifications(
                                    dataset_2.ReadPSMs.psms_df, False)
        identifications_df_1.index = identifications_df_1.index.astype(str)
        identifications_df_2.index = identifications_df_2.index.astype(str)
        union = _union(identifications_df_1.index, identifications_df_2.index)
        identifications_df_1 = identifications_df_1.reindex(union, fill_value=0)
        identifications_df_2 = identifications_df_2.reindex(union, fill_value=0)
        labels = dataset_labels(dataset_1, dataset_2)
        for ident in list(identifications_df_1.columns):
            self.createGraphs.plot_comparison_fractions_identifications(
                identifications_df_1[ident],  identifications_df_2[ident],
                list(identifications_df_1.index), ident, labels = labels)
        return identifications_df_1, identifications_df_2


    def fractions_feature_identifications(self, dataset_1, dataset_2, feature,
                                          show_data = True, show_statistics = True):
        dataset_1_df = self._labelled_copy(dataset_1, "Dataset_1", feature)
        dataset_2_df = self._labelled_copy(dataset_2, "Dataset_2", feature)
        labels = dataset_labels(dataset_1, dataset_2)
        return self.createGraphs.plot_comparison_fractions_feature(
                dataset_1_df, dataset_2_df, feature, labels = labels,
                show_data = show_data, show_statistics = show_statistics)


    def all_datasets(self, datasets, feature):
        """Boxplot of a feature for all datasets; returns {name: values}."""
        all_datasets_df = [self._labelled_copy(data, data.ReadPSMs.dataset_name,
                                               feature)
                           for data in datasets]
        self.createGraphs.plot_comparison_distributions_boxplot(all_datasets_df,
                                                                feature)
        return {data.ReadPSMs.dataset_name: list(df[feature])
                for data, df in zip(datasets, all_datasets_df)}


    def all_identifications_overlap(self, dataset_1, dataset_2):
        """ Venn diagrams of proteins and peptides """
        labels = dataset_labels(dataset_1, dataset_2)
        pairs = {}
        result = {}
        for level, give in (("Proteins", "give_all_proteins"),
                            ("Peptides", "give_all_peptides")):
            l1 = getattr(dataset_1, give)(dataset_1.ReadPSMs.psms_df)
            l2 = getattr(dataset_2, give)(dataset_2.ReadPSMs.psms_df)
            pairs[level] = (l1, l2)
            unique_1, unique_2, overlap = self.MyTools.calculate_overlap(l1, l2)
            result[level] = (len(unique_1), len(overlap), len(unique_2))
        self.createGraphs.plot_comparison_overlaps(pairs, labels = labels)
        return result


    def elution_profile_peptide(self, dataset_1, dataset_2, peptide):
        labels = dataset_labels(dataset_1, dataset_2)
        elution_1 = dataset_1.analyze_peptides(dataset_1.ReadPSMs.psms_df,
                                               peptide, False)
        elution_2 = dataset_2.analyze_peptides(dataset_2.ReadPSMs.psms_df,
                                               peptide, False)
        elution_1, elution_2 = _align(elution_1, elution_2)
        self.createGraphs.plot_comparison_elution_distribution(elution_1,
                        elution_2, peptide, labels)
        return elution_1, elution_2


    def elution_profile_top10_peptides(self, dataset_1, dataset_2):
        """Elution profiles of the 10 peptides with most PSMs in dataset 1."""
        df_1, df_2 = dataset_1.ReadPSMs.psms_df, dataset_2.ReadPSMs.psms_df
        peptides = dataset_1.most_abundant_peptides(df_1, 10)
        counts_1 = dataset_1.peptide_counts(df_1, peptides)
        counts_2 = dataset_2.peptide_counts(df_2, peptides)
        labels = dataset_labels(dataset_1, dataset_2)
        result = {peptide: _align(counts_1[peptide], counts_2[peptide])
                  for peptide in peptides}
        for peptide, (count_1, count_2) in result.items():
            self.createGraphs.plot_comparison_elution_distribution(
                count_1, count_2, peptide, labels)
        return result


    def elution_difference_peptides(self, dataset_1, dataset_2, show_plot = True):
        """Difference of the mean elution fraction (dataset 2 - dataset 1) for
        all peptides identified in both datasets."""
        mean_1 = dataset_1.mean_elution_fractions(dataset_1.ReadPSMs.psms_df)
        mean_2 = dataset_2.mean_elution_fractions(dataset_2.ReadPSMs.psms_df)
        overlap_peptides = sorted(set(mean_1) & set(mean_2))
        all_differences = [mean_2[p] - mean_1[p] for p in overlap_peptides]
        if show_plot:
            self.createGraphs.plot_elution_difference(all_differences)
        return all_differences


    def shared_peptide_retention_times(self, dataset_1, dataset_2,
                                       show_plot = True):
        """Mean retention time of all peptides identified in both datasets
        (plotted as orthogonality of the two LC separations)."""
        def mean_rt(dataset):
            df = dataset.ReadPSMs.psms_df
            rt = pd.Series(dataset.MyTools.to_float_list(
                df[dataset.ReadPSMs.retention_time]), index=df.index)
            return rt.groupby(df[dataset.ReadPSMs.sequence]).mean()

        rt_1, rt_2 = mean_rt(dataset_1), mean_rt(dataset_2)
        overlap_peptides = sorted(set(rt_1.index) & set(rt_2.index))
        retention_times_1 = list(rt_1[overlap_peptides])
        retention_times_2 = list(rt_2[overlap_peptides])
        if show_plot and len(overlap_peptides) > 1:
            self.createGraphs.plot_orthogonality(retention_times_1,
                                                 retention_times_2)
        return retention_times_1, retention_times_2
