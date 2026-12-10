import os

import pandas as pd
import pytest

import AnalysisRegistry as registry
from CompareData import CompareData
from MyTools import MyTools
from PDAnalyzer import PDAnalyzer


@pytest.fixture
def datasets(small_psm_file, small_fasta, tmp_path):
    a = PDAnalyzer(small_psm_file, small_fasta, str(tmp_path), "A")
    b = PDAnalyzer(small_psm_file, small_fasta, str(tmp_path), "B")
    for ds in (a, b):
        ds.createGraphs.export_enabled = False
    return a, b


def _parameter(analysis):
    if analysis.parameter == registry.FEATURE:
        return "XCorr"
    if analysis.parameter == registry.PEPTIDE:
        return "PEPTIDEK"
    return None


@pytest.mark.parametrize("analysis", registry.SINGLE_ANALYSES,
                         ids=lambda a: a.name)
def test_every_single_analysis_returns_table(analysis, datasets):
    a, _ = datasets
    df = a.ReadPSMs.psms_df
    if analysis.name == "Analyze Orthogonality":
        names = a.ReadPSMs.give_file_name_list(df)
        a.ReadPSMs.set_assignment(
            {name: str(i) for i, name in enumerate(names, start=1)}, {}, {})
        df = a.ReadPSMs.psms_df
    table = registry.run_single(analysis.name, a, df, _parameter(analysis),
                                {"show_data": True})
    assert isinstance(table, pd.DataFrame) and not table.empty


@pytest.mark.parametrize("analysis", registry.COMPARISON_ANALYSES,
                         ids=lambda a: a.name)
def test_every_comparison_returns_table(analysis, datasets, tmp_path):
    a, b = datasets
    table = registry.run_comparison(
        analysis.name, CompareData(str(tmp_path)), a, b, [a, b],
        _parameter(analysis), {"show_data": True, "statistics": True})
    assert isinstance(table, pd.DataFrame) and not table.empty


def test_orthogonality_requires_numeric_fractions(datasets):
    a, _ = datasets
    with pytest.raises(ValueError, match="numeric"):
        registry.run_single("Analyze Orthogonality", a, a.ReadPSMs.psms_df)


def test_protein_features_need_fasta(small_psm_file, tmp_path):
    a = PDAnalyzer(small_psm_file, "", str(tmp_path), "A")
    with pytest.raises(ValueError, match="fasta"):
        registry.run_single("Fractions Protein Feature Distribution", a,
                            a.ReadPSMs.psms_df)


@pytest.mark.parametrize("names,expected", [
    (["run_frac07.raw", "run_frac10.raw"], ["07", "10"]),
    (["x_1.raw", "x_2.raw", "x_10.raw"], ["1", "2", "10"]),
    (["A", "B"], ["A", "B"]),
    (["same", "same"], ["same", "same"]),
    (["only"], ["only"]),
])
def test_short_labels(names, expected):
    assert MyTools.short_labels(names) == expected


# --------------------------------------------------------------------------
# GUI (offscreen)
# --------------------------------------------------------------------------
from conftest import wait_until_idle as _wait  # noqa: E402


def test_gui_workflow(qapp, small_psm_file, small_fasta, tmp_path):
    import GUI
    window = GUI.Ui(capture_output=False)
    errors = []
    window._show_error = lambda text, details="": errors.append(text)

    window.set_psm_file(small_psm_file)
    window.edit_fasta.setText(small_fasta)
    window.edit_save_path.setText(str(tmp_path / "results"))
    window.add_dataset()
    _wait(qapp, window)
    assert errors == []
    assert list(window.data_sets) == ["psms"]
    assert window.table_file_names.rowCount() == 3

    # assignment with replicate filter
    window.number_fractions()
    window.table_file_names.item(0, 3).setText("R1")
    window.assign_replicate_conditions()
    df = window.data_sets["psms"].ReadPSMs.psms_df
    assert window.data_sets["psms"].ReadPSMs.give_file_name_list(df) == \
        ["1", "2", "3"]
    replicates = [window.combo_selection_replicate.itemText(i)
                  for i in range(window.combo_selection_replicate.count())]
    assert replicates == ["All", "R1"]

    # every single analysis through the GUI
    window.check_export.setChecked(True)
    for analysis in registry.SINGLE_ANALYSES:
        window.combo_selection_analysis.setCurrentText(analysis.name)
        if analysis.parameter == registry.PEPTIDE:
            window.combo_analysis.setCurrentText("PEPTIDEK")
        window.process_selection()
        _wait(qapp, window)
    assert errors == []
    assert window.results.count() == len(registry.SINGLE_ANALYSES)
    assert any(f.endswith(".png") for f in os.listdir(tmp_path / "results"))

    # comparison with itself (a second dataset with another name)
    window.set_psm_file(small_psm_file)
    window.edit_name.setText("second")
    window.add_dataset()
    _wait(qapp, window)
    window.combo_comparison_2.setCurrentText("second")
    window.combo_comparison_analysis.setCurrentText(
        "All Identifications Overlap")
    window.comparison_process()
    _wait(qapp, window)
    assert errors == []
    view = window.results.currentWidget()
    assert list(view.table["shared"]) == [3, 3]

    window.close_all_results()
    assert window.results.count() == 1  # welcome page
    window.close()


def test_gui_rejects_invalid_input(qapp, tmp_path):
    import GUI
    window = GUI.Ui(capture_output=False)
    errors = []
    window._show_error = lambda text, details="": errors.append(text)
    window.edit_psm.setText(str(tmp_path / "missing.txt"))
    window.add_dataset()
    assert errors and "PSM file" in errors[0]
    window.close()
