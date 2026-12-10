import math

import numpy as np
import pandas as pd
import pytest

from conftest import DEMO_FASTA, DEMO_PSMS
from MyTools import MyTools
from ReadFastaFile import ReadFastaFile
from ReadPSMs import ReadPSMs
from PDAnalyzer import PDAnalyzer
from CompareData import CompareData
from Exporter import Exporter
from createGraphs import calculate_orthogonality


# --------------------------------------------------------------------------
# MyTools
# --------------------------------------------------------------------------
class TestMyTools:
    def test_cohens_d_regular(self):
        d = MyTools().calculate_cohens_d([1, 2, 3], [4, 5, 6])
        assert d == pytest.approx(3.0)

    @pytest.mark.parametrize("l1,l2", [([], [1, 2]), ([1], [2, 3]),
                                        ([1, 1], [1, 1])])
    def test_cohens_d_degenerate_input_returns_zero(self, l1, l2):
        assert MyTools().calculate_cohens_d(l1, l2) == 0

    def test_natural_sort(self):
        names = ["f_10.raw", "f_2.raw", "f_1.raw"]
        assert sorted(names, key=MyTools.natural_sort_key) == \
            ["f_1.raw", "f_2.raw", "f_10.raw"]

    @pytest.mark.parametrize("value,expected", [
        ("-0.48", True), ("2,801618E-19", True), ("1.5", True), ("12", True),
        ("PEPTIDE", False), ("", False), (None, False), ("nan", False)])
    def test_string_is_number(self, value, expected):
        assert MyTools().string_is_number(value) is expected

    def test_to_float_handles_decimal_comma(self):
        assert MyTools.to_float_list(["1,5", 2, "3.25"]) == [1.5, 2.0, 3.25]

    def test_overlap_coefficient(self):
        t = MyTools()
        assert t.calculate_overlap_coefficient([1, 2, 3], [2, 3, 4, 5]) == \
            pytest.approx(2 / 3)
        assert t.calculate_overlap_coefficient([], [1]) == 0


# --------------------------------------------------------------------------
# Reading input
# --------------------------------------------------------------------------
class TestReading:
    def test_find_accession(self):
        d = {"P1": "MK", "P2": "MA"}
        find = ReadFastaFile().find_accession
        assert find(d, "P1") == "P1"
        assert find(d, "sp|P2|NAME_HUMAN") == "P2"
        assert find(d, "xx|P2") == "P2"
        assert find(d, "P2; P1") == "P2"
        assert find(d, "P9") is None

    def test_fasta_with_and_without_uniprot_header(self, small_fasta):
        d = ReadFastaFile().read_fasta_file(small_fasta)
        assert d == {"P1": "MKPEPTIDEKLL", "P2": "MANOTHERRGG",
                     "P3": "MTHIRDKAA"}

    def test_file_names_are_naturally_sorted(self, small_psm_file):
        r = ReadPSMs(small_psm_file)
        assert r.give_file_name_list(r.psms_df) == \
            ["f_1.raw", "f_2.raw", "f_10.raw"]

    def test_numeric_columns_include_negative_and_comma_values(
            self, small_psm_file):
        r = ReadPSMs(small_psm_file)
        cols = r.give_all_digit_columns(r.psms_df)
        assert "DeltaM [ppm]" in cols       # negative numbers
        assert "XCorr" in cols              # decimal comma
        assert "Annotated Sequence" not in cols

    def test_demo_numeric_columns(self):
        r = ReadPSMs(DEMO_PSMS)
        cols = r.give_all_digit_columns(r.psms_df)
        for c in ["DeltaM [ppm]", "Deltam/z [Da]", "Percolator PEP",
                  "XCorr", "RT [min]", "MH+ [Da]"]:
            assert c in cols


# --------------------------------------------------------------------------
# PDAnalyzer
# --------------------------------------------------------------------------
@pytest.fixture
def analyzer(small_psm_file, small_fasta, tmp_path):
    return PDAnalyzer(small_psm_file, small_fasta, str(tmp_path / "out"), "A")


class TestPDAnalyzer:
    def test_requires_explicit_paths(self):
        with pytest.raises(TypeError):
            PDAnalyzer()

    def test_overlap_coefficient_matrix_is_filled(self, analyzer):
        df = analyzer.ReadPSMs.psms_df
        ov = analyzer.analyze_overlap_coefficient(
            df, analyzer.ReadPSMs.sequence, show_plot=False)
        assert list(ov.index) == ["f_1.raw", "f_2.raw", "f_10.raw"]
        assert np.allclose(np.diag(ov.values), 1.0)
        # f_1 = {THIRDK}, f_2 = {PEPTIDEK, THIRDK} -> 1/1
        assert ov.loc["f_1.raw", "f_2.raw"] == pytest.approx(1.0)
        # f_2 vs f_10 = {PEPTIDEK, ANOTHERR} -> 1/2
        assert ov.loc["f_2.raw", "f_10.raw"] == pytest.approx(0.5)
        # symmetric
        assert np.allclose(ov.values, ov.values.T)

    def test_identifications(self, analyzer):
        res = analyzer.analyze_fractions_by_identifications(
            analyzer.ReadPSMs.psms_df, show_plot=False)
        assert list(res["#PSMs"]) == [1, 3, 2]
        assert list(res["#Peptides"]) == [1, 2, 2]
        assert list(res["#CumulativePeptides"]) == [1, 2, 3]

    def test_feature_distribution_not_mutated_by_export(self, analyzer,
                                                         tmp_path):
        analyzer.createGraphs.export_enabled = True
        res = analyzer.analyze_fractions_by_feature(
            analyzer.ReadPSMs.psms_df, "XCorr", show_plot=True,
            show_data_points=False)
        assert res == [[2.0], [2.5, 3.5, 2.2], [1.0, 4.0]]
        assert (tmp_path / "out" /
                "Fractions Feature Distribution.csv").exists()

    def test_export_can_be_disabled(self, analyzer, tmp_path):
        analyzer.createGraphs.export_enabled = False
        analyzer.analyze_fractions_by_feature(
            analyzer.ReadPSMs.psms_df, "XCorr", show_plot=True)
        assert not (tmp_path / "out" /
                    "Fractions Feature Distribution.csv").exists()

    def test_gravy_and_pi(self, analyzer):
        df = analyzer.calculate_properties(analyzer.ReadPSMs.psms_df)
        assert "GRAVY score" in df.columns and "pI" in df.columns
        assert "GRAVY score" not in analyzer.ReadPSMs.psms_df.columns
        values = analyzer.analyze_distribution_all_identifications(
            analyzer.ReadPSMs.psms_df, "pI", show_plot=False)
        assert len(values) == 6 and all(0 < v < 14 for v in values)

    def test_mean_elution_fraction_uses_natural_order(self, analyzer):
        df = analyzer.ReadPSMs.psms_df
        # PEPTIDEK: 2x in f_2 (position 2), 1x in f_10 (position 3)
        assert analyzer.calculate_mean_elution_fraction(df, "PEPTIDEK") == \
            pytest.approx((2 + 2 + 3) / 3)

    def test_unique_peptide_fraction(self, analyzer):
        res = analyzer.analyze_unique_peptide_fraction(
            analyzer.ReadPSMs.psms_df, analyzer.ReadPSMs.sequence,
            show_plot=False)
        assert dict(res) == {2: 2, 1: 1}

    def test_protein_feature(self, analyzer):
        props = analyzer.analyze_fractions_by_protein_feature(
            analyzer.ReadPSMs.psms_df, show_plot=False)
        assert set(props) == {"pi", "gravy", "mass"}
        assert [len(x) for x in props["mass"]] == [1, 2, 2]


# --------------------------------------------------------------------------
# Orthogonality (Gilar et al. 2005)
# --------------------------------------------------------------------------
class TestOrthogonality:
    def test_perfectly_correlated_is_zero(self):
        x = np.arange(100) + 0.5
        assert calculate_orthogonality(x, x, 10) == pytest.approx(0.0)

    def test_fully_occupied_grid(self):
        n = 10
        x, y = np.meshgrid(np.arange(n) + 0.5, np.arange(n) + 0.5)
        o = calculate_orthogonality(x.ravel(), y.ravel(), n)
        assert o == pytest.approx((n * n - n) / (0.63 * n * n))

    def test_legacy_value_for_100_bins(self):
        rng = np.random.default_rng(0)
        x, y = rng.random(5000), rng.random(5000)
        hist = np.histogram2d(x, y, bins=100)[0]
        legacy = (np.count_nonzero(hist) - 100) / (0.63 * 10000)
        assert calculate_orthogonality(x, y, 100) == pytest.approx(legacy)


# --------------------------------------------------------------------------
# CompareData
# --------------------------------------------------------------------------
class TestCompareData:
    def test_compare_does_not_mutate_input(self, analyzer, small_psm_file,
                                           small_fasta, tmp_path):
        other = PDAnalyzer(small_psm_file, small_fasta, str(tmp_path), "B")
        before = list(analyzer.ReadPSMs.psms_df.columns)
        cd = CompareData(str(tmp_path))
        cd.fractions_feature_identifications(analyzer, other, "pI",
                                             show_statistics=False)
        cd.all_datasets([analyzer, other], "GRAVY score")
        assert list(analyzer.ReadPSMs.psms_df.columns) == before

    def test_comparison_orthogonality_mean_rt(self, analyzer, small_psm_file,
                                              small_fasta, tmp_path):
        other = PDAnalyzer(small_psm_file, small_fasta, str(tmp_path), "B")
        rt1, rt2 = CompareData(str(tmp_path)).shared_peptide_retention_times(
            analyzer, other)
        assert sorted(rt1) == sorted([17.0, 40.0, 10.0])
        assert rt1 == rt2

    def test_elution_difference_identical_is_zero(self, analyzer,
                                                  small_psm_file,
                                                  small_fasta, tmp_path):
        other = PDAnalyzer(small_psm_file, small_fasta, str(tmp_path), "B")
        diffs = CompareData(str(tmp_path)).elution_difference_peptides(
            analyzer, other)
        assert diffs == [0, 0, 0]


# --------------------------------------------------------------------------
# Exporter
# --------------------------------------------------------------------------
def test_exporter_pads_without_mutating(tmp_path):
    ll = [[1, 2, 3], [4]]
    Exporter(str(tmp_path / "new")).export_list_of_lists(ll, "x", ["a", "b"])
    assert ll == [[1, 2, 3], [4]]
    df = pd.read_csv(tmp_path / "new" / "x.csv")
    assert list(df.columns) == ["a", "b"] and len(df) == 3


# --------------------------------------------------------------------------
# Demo dataset smoke test
# --------------------------------------------------------------------------
def test_demo_dataset_smoke(tmp_path):
    a = PDAnalyzer(DEMO_PSMS, DEMO_FASTA, str(tmp_path), "Demo")
    df = a.ReadPSMs.psms_df
    files = a.ReadPSMs.give_file_name_list(df)
    assert len(files) == 20
    res = a.analyze_fractions_by_identifications(df, show_plot=False)
    assert res["#PSMs"].sum() == len(df) == 88417
    ov = a.analyze_overlap_coefficient(df, a.ReadPSMs.master_protein,
                                       show_plot=False)
    assert np.allclose(np.diag(ov.values), 1.0)
    assert ((ov.values >= 0) & (ov.values <= 1)).all()


# --------------------------------------------------------------------------
# Statistics (replacement for statannot)
# --------------------------------------------------------------------------
@pytest.mark.parametrize("p,stars", [(1e-5, "***"), (5e-4, "**"),
                                     (5e-3, "*"), (0.2, "ns")])
def test_pvalue_to_stars(p, stars):
    from createGraphs import pvalue_to_stars
    assert pvalue_to_stars(p) == stars


def test_comparison_with_statistics(analyzer, small_psm_file, small_fasta,
                                    tmp_path):
    other = PDAnalyzer(small_psm_file, small_fasta, str(tmp_path), "B")
    cd = CompareData(str(tmp_path))
    df_1 = cd._labelled_copy(analyzer, "Dataset_1", "XCorr")
    df_2 = cd._labelled_copy(other, "Dataset_2", "XCorr")
    res = cd.createGraphs.plot_comparison_fractions_feature(
        df_1, df_2, "XCorr", show_data=True, show_statistics=True)
    assert [r[0] for r in res] == ["f_1.raw", "f_2.raw", "f_10.raw"]
    assert math.isnan(res[0][1])          # single value -> no test
    assert res[1][1] == pytest.approx(1.0)  # identical samples
