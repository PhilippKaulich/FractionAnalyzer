# -*- coding: utf-8 -*-
"""
All analyses offered by the GUI, independent of Qt.

Every analysis returns a pandas DataFrame (the table shown in the GUI and
exported as csv) or None; the figures are created by createGraphs.
"""

from dataclasses import dataclass, field
from typing import Callable, Optional

import numpy as np
import pandas as pd

from Settings import Settings
from MyTools import MyTools
from CompareData import dataset_labels
from createGraphs import calculate_orthogonality, pvalue_to_stars

FEATURE = "feature"
PEPTIDE = "peptide"


@dataclass
class Analysis:
    name: str
    description: str
    run: Callable
    parameter: Optional[str] = None          # None, FEATURE or PEPTIDE
    options: tuple = field(default=())       # "show_data", "statistics"


# --------------------------------------------------------------------------
# Result tables
# --------------------------------------------------------------------------
def summarize(values, name = None):
    """n, mean, median, SD, min, max of a list of numbers."""
    values = np.asarray(MyTools.to_float_list(values), dtype=float)
    row = {"n": len(values)}
    if len(values):
        row.update({"mean": values.mean(), "median": np.median(values),
                    "SD": values.std(ddof=1) if len(values) > 1 else 0.0,
                    "min": values.min(), "max": values.max()})
    if name is not None:
        row = {"": name, **row}
    return row


def summarize_lists(names, lists, first_column = "Fraction"):
    rows = []
    for name, values in zip(names, lists):
        row = summarize(values)
        rows.append({first_column: name, **row})
    return pd.DataFrame(rows)


def counts_table(count_dict, key = "Fraction", value = "#PSMs"):
    return pd.DataFrame({key: list(count_dict.keys()),
                         value: list(count_dict.values())})


# --------------------------------------------------------------------------
# Single dataset
# --------------------------------------------------------------------------
def _identifications(ds, df, param, opt):
    res = ds.analyze_fractions_by_identifications(df, True)
    return res.rename_axis("Fraction").reset_index()


def _fraction_feature(ds, df, feature, opt):
    lists = ds.analyze_fractions_by_feature(df, feature, True,
                                            opt.get("show_data", False))
    return summarize_lists(ds.ReadPSMs.give_file_name_list(df), lists)


def _all_feature(ds, df, feature, opt):
    values = ds.analyze_distribution_all_identifications(df, feature, True)
    return pd.DataFrame([summarize(values, feature)])


def _overlap(column):
    def run(ds, df, param, opt):
        res = ds.analyze_overlap_coefficient(
            df, getattr(ds.ReadPSMs, column), True)
        return res.rename_axis("Fraction").reset_index()
    return run


def _peptides_in_fractions(ds, df, param, opt):
    res = ds.analyze_unique_peptide_fraction(df, ds.ReadPSMs.sequence, True)
    table = counts_table(dict(sorted(res.items())), "#Fractions", "#Peptides")
    table["%"] = table["#Peptides"] / max(table["#Peptides"].sum(), 1) * 100
    return table


def _elution_peptide(ds, df, peptide, opt):
    return counts_table(ds.analyze_peptides(df, peptide, True))


def _top10(ds, df, param, opt):
    peptides, counts = ds.analyze_topn_peptide_distribution(df, 10, True)
    if not peptides:
        return None
    return pd.DataFrame(counts, index=peptides).rename_axis(
        "Peptide").reset_index()


def _protein_features(ds, df, param, opt):
    if not ds.fasta_file_name:
        raise ValueError("This analysis needs a fasta file.")
    properties = ds.analyze_fractions_by_protein_feature(df, True)
    names = ds.ReadPSMs.give_file_name_list(df)
    tables = []
    for prop, lists in properties.items():
        table = summarize_lists(names, lists)
        table.insert(0, "Property", prop)
        tables.append(table)
    return pd.concat(tables, ignore_index=True)


def _orthogonality(ds, df, param, opt):
    r2, orthogonality = ds.analyze_orthogonality(df, True)
    return pd.DataFrame({"Metric": ["R²", "Orthogonality"],
                         "Value": [r2, orthogonality]})


SINGLE_ANALYSES = [
    Analysis(Settings.fractions_identifications,
             "Number of PSMs, peptides and proteins per fraction "
             "(absolute and cumulative).", _identifications),
    Analysis(Settings.fractions_feature_distribution,
             "Distribution of a property (mass, XCorr, RT, pI, GRAVY ...) "
             "in every fraction.", _fraction_feature, FEATURE, ("show_data",)),
    Analysis(Settings.all_feature_distribution,
             "Histogram of a property for all PSMs.", _all_feature, FEATURE),
    Analysis(Settings.fractions_peptide_overlap,
             "Overlap coefficient of the identified peptides between all "
             "fractions.", _overlap("sequence")),
    Analysis(Settings.fractions_protein_overlap,
             "Overlap coefficient of the identified proteins between all "
             "fractions.", _overlap("master_protein")),
    Analysis(Settings.peptides_in_number_fractions,
             "In how many fractions is a peptide identified?",
             _peptides_in_fractions),
    Analysis(Settings.fractions_elution_peptide,
             "Number of PSMs of one peptide in every fraction.",
             _elution_peptide, PEPTIDE),
    Analysis(Settings.fractions_elution_peptides_top10,
             "Elution profile of the 10 peptides with most PSMs.", _top10),
    Analysis(Settings.fractions_protein_feature_distribution,
             "Mass, pI and GRAVY of the identified proteins per fraction "
             "(needs the fasta file).", _protein_features),
    Analysis(Settings.analyze_orthogonality,
             "Orthogonality of fractionation and LC-MS/MS (Gilar et al. "
             "2005). Fraction names must be numbers - use 'Number "
             "fractions' in the assignment table.", _orthogonality),
]


# --------------------------------------------------------------------------
# Comparison of datasets
# --------------------------------------------------------------------------



def _summary_per_dataset(values_per_dataset):
    """{dataset name: values} -> one summary row per dataset"""
    return pd.DataFrame([summarize(values, name) for name, values in
                         values_per_dataset.items()]).rename(
                             columns={"": "Dataset"})


def _cmp_all_feature(cd, ds1, ds2, datasets, feature, opt):
    values = cd.all_feature_distributions(ds1, ds2, feature)
    return _summary_per_dataset(dict(zip(dataset_labels(ds1, ds2), values)))


def _cmp_fraction_feature(cd, ds1, ds2, datasets, feature, opt):
    results = cd.fractions_feature_identifications(
        ds1, ds2, feature, opt.get("show_data", False),
        opt.get("statistics", True))
    return pd.DataFrame(
        [{"Fraction": f, "p (t-test)": p,
          "Significance": "" if pd.isna(p) else pvalue_to_stars(p),
          "Cohen's d": d} for f, p, d in results])


def _cmp_identifications(cd, ds1, ds2, datasets, param, opt):
    res = cd.fractions_identifications(ds1, ds2)
    l1, l2 = dataset_labels(ds1, ds2)
    table = res[0].add_suffix(" " + l1).join(res[1].add_suffix(" " + l2))
    return table.rename_axis("Fraction").reset_index()


def _cmp_overlap(cd, ds1, ds2, datasets, param, opt):
    res = cd.all_identifications_overlap(ds1, ds2)
    l1, l2 = dataset_labels(ds1, ds2)
    return pd.DataFrame([{"Level": level, "only " + l1: a, "shared": b,
                          "only " + l2: c} for level, (a, b, c) in res.items()])


def _cmp_elution_peptide(cd, ds1, ds2, datasets, peptide, opt):
    e1, e2 = cd.elution_profile_peptide(ds1, ds2, peptide)
    l1, l2 = dataset_labels(ds1, ds2)
    names = list(dict.fromkeys(list(e1) + list(e2)))
    return pd.DataFrame({"Fraction": names,
                         l1: [e1.get(n, 0) for n in names],
                         l2: [e2.get(n, 0) for n in names]})


def _cmp_top10(cd, ds1, ds2, datasets, param, opt):
    res = cd.elution_profile_top10_peptides(ds1, ds2)
    l1, l2 = dataset_labels(ds1, ds2)
    rows = []
    for peptide, (e1, e2) in res.items():
        rows.append({"Peptide": peptide, "Dataset": l1, **e1})
        rows.append({"Peptide": peptide, "Dataset": l2, **e2})
    return pd.DataFrame(rows) if rows else None


def _cmp_elution_difference(cd, ds1, ds2, datasets, param, opt):
    differences = cd.elution_difference_peptides(ds1, ds2)
    return pd.DataFrame([summarize(differences, "Elution difference")])


def _cmp_orthogonality(cd, ds1, ds2, datasets, param, opt):
    rt1, rt2 = cd.shared_peptide_retention_times(ds1, ds2)
    if len(rt1) < 2:
        raise ValueError("Less than two shared peptides.")
    r2 = float(np.corrcoef(rt1, rt2)[0, 1] ** 2)
    return pd.DataFrame({
        "Metric": ["Shared peptides", "R²", "Orthogonality"],
        "Value": [len(rt1), r2, calculate_orthogonality(rt1, rt2, 100)]})


def _cmp_all_datasets(cd, ds1, ds2, datasets, feature, opt):
    return _summary_per_dataset(cd.all_datasets(datasets, feature))


COMPARISON_ANALYSES = [
    Analysis(Settings.number_identifications,
             "PSMs, peptides and proteins per fraction of both datasets.",
             _cmp_identifications),
    Analysis(Settings.fractions_feature_distribution,
             "Property per fraction for both datasets with t-test and "
             "Cohen's d.", _cmp_fraction_feature, FEATURE,
             ("show_data", "statistics")),
    Analysis(Settings.all_feature_distribution,
             "Histogram (absolute and density) of a property for both "
             "datasets.", _cmp_all_feature, FEATURE),
    Analysis(Settings.all_identifications_overlap,
             "Venn diagrams of the identified proteins and peptides.",
             _cmp_overlap),
    Analysis(Settings.fractions_elution_peptide,
             "Elution profile of one peptide in both datasets.",
             _cmp_elution_peptide, PEPTIDE),
    Analysis(Settings.fractions_elution_peptides_top10,
             "Elution profiles of the 10 peptides with most PSMs (dataset 1).",
             _cmp_top10),
    Analysis(Settings.peptide_elution_difference,
             "Shift of the mean elution fraction of shared peptides.",
             _cmp_elution_difference),
    Analysis(Settings.analyze_orthogonality,
             "Retention time of shared peptides in dataset 1 vs dataset 2.",
             _cmp_orthogonality),
    Analysis(Settings.all_feature_distribution_all_datasets,
             "Box plot of a property for all loaded datasets.",
             _cmp_all_datasets, FEATURE),
]


def find(analyses, name):
    for analysis in analyses:
        if analysis.name == name:
            return analysis
    raise KeyError(name)


def run_single(name, dataset, psms_df, parameter = None, options = None):
    return find(SINGLE_ANALYSES, name).run(dataset, psms_df, parameter,
                                            options or {})


def run_comparison(name, compare_data, dataset_1, dataset_2, datasets,
                   parameter = None, options = None):
    return find(COMPARISON_ANALYSES, name).run(
        compare_data, dataset_1, dataset_2, datasets, parameter, options or {})
