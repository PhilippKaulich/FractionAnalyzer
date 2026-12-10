"""Reading of the different search engine outputs (small hand-made files
with the column layout of the respective programs)."""

import os

import pandas as pd
import pytest

import AnalysisRegistry as registry
import InputFormats as fmt
from PDAnalyzer import PDAnalyzer


def write(path, text):
    path.write_text(text, encoding="utf-8")
    return str(path)


def tsv(rows):
    return "\n".join("\t".join(str(v) for v in row) for row in rows) + "\n"


# --------------------------------------------------------------------------
# Example files
# --------------------------------------------------------------------------
@pytest.fixture
def fragpipe_file(tmp_path):
    header = ["Spectrum", "Spectrum File", "Peptide", "Modified Peptide",
              "Charge", "Retention", "Observed Mass",
              "Calibrated Observed Mass", "Observed M/Z",
              "Calibrated Observed M/Z", "Calculated Peptide Mass",
              "Calculated M/Z", "Delta Mass", "Expectation", "Hyperscore",
              "PeptideProphet Probability", "Number of Missed Cleavages",
              "Intensity", "Protein", "Protein ID", "Entry Name"]
    rows = [header]
    for run, peptide, rt, protein in [
            ("run_frac01", "PEPTIDEK", 600, "sp|P1|A_HUMAN"),
            ("run_frac01", "PEPTIDEK", 612, "sp|P1|A_HUMAN"),
            ("run_frac02", "ANOTHERR", 1800, "sp|P2|B_HUMAN"),
            ("run_frac10", "THIRDK", 2400, "sp|P3|C_HUMAN")]:
        rows.append(["{}.1000.1000.2".format(run),
                     "C:\\fp\\exp\\interact-{}.pep.xml".format(run), peptide,
                     "", 2, rt, 900.0, 900.001, 451.0, 451.0005, 900.0,
                     451.0, 0.0009, 1e-5, 30.1, 0.99, 0, 1e6,
                     protein, protein.split("|")[1], protein.split("|")[2]])
    return write(tmp_path / "psm.tsv", tsv(rows))


@pytest.fixture
def msfragger_files(tmp_path):
    header = ["scannum", "precursor_neutral_mass", "retention_time", "charge",
              "hit_rank", "peptide", "protein", "calc_neutral_pep_mass",
              "massdiff", "num_missed_cleavages", "hyperscore", "expectscore"]
    paths = []
    for run, peptides in [("run_frac01", ["PEPTIDEK", "THIRDK"]),
                          ("run_frac02", ["ANOTHERR", "PEPTIDEK"])]:
        rows = [header]
        for i, peptide in enumerate(peptides):
            rows.append([100 + i, 900.0, 12.5 + i, 2, 1, peptide,
                         "sp|P{}|X_HUMAN desc".format(i), 900.0, 0.001, 0,
                         25.0, 0.001])
            rows.append([100 + i, 900.0, 12.5 + i, 2, 2, "WRONGHIT", "sp|Q|Y",
                         900.0, 0.5, 0, 5.0, 10])
        paths.append(write(tmp_path / (run + ".tsv"), tsv(rows)))
    return paths


@pytest.fixture
def maxquant_file(tmp_path):
    header = ["Raw file", "Scan number", "Sequence", "Modified sequence",
              "Proteins", "Leading razor protein", "Charge", "m/z", "Mass",
              "Mass error [ppm]", "Retention time", "Score", "PEP",
              "Missed cleavages", "Reverse", "Potential contaminant"]
    rows = [header,
            ["frac_1", 1, "PEPTIDEK", "_PEPTIDEK_", "P1;P9", "P1", 2, 451.0,
             900.0, 0.5, 10.2, 120, 0.001, 0, "", ""],
            ["frac_2", 2, "ANOTHERR", "_ANOTHERR_", "P2", "P2", 2, 501.0,
             1000.0, -0.3, 20.4, 90, 0.002, 0, "", ""],
            ["frac_2", 3, "REVERSEK", "_REVERSEK_", "REV__P5", "REV__P5", 2,
             501.0, 1000.0, 0.1, 21.0, 10, 0.5, 0, "+", ""],
            ["frac_2", 4, "CONTAMK", "_CONTAMK_", "CON__P6", "CON__P6", 2,
             501.0, 1000.0, 0.1, 21.0, 10, 0.5, 0, "", "+"]]
    return write(tmp_path / "msms.txt", tsv(rows))


@pytest.fixture
def sage_file(tmp_path):
    header = ["psm_id", "peptide", "proteins", "num_proteins", "filename",
              "scannr", "rank", "label", "expmass", "calcmass", "charge",
              "missed_cleavages", "precursor_ppm", "hyperscore", "rt",
              "spectrum_q", "peptide_q", "protein_q"]
    rows = [header,
            [1, "C[+57.0215]PEPTIDEK", "sp|P1|A_HUMAN", 1, "frac01.mzML", 10,
             1, 1, 1000.0, 1000.0, 2, 0, 1.2, 40, 12.3, 0.001, 0.001, 0.001],
            [2, "ANOTHERR", "sp|P2|B_HUMAN;sp|P3|C_HUMAN", 2, "frac02.mzML",
             11, 1, 1, 900.0, 900.0, 3, 0, -0.5, 35, 25.0, 0.002, 0.002, 0.002],
            [3, "DECOYK", "rev_sp|P4|D", 1, "frac02.mzML", 12, 1, -1, 900.0,
             900.0, 2, 0, 0.1, 10, 26.0, 0.5, 0.5, 0.5],
            [4, "BADQK", "sp|P5|E", 1, "frac02.mzML", 13, 1, 1, 900.0, 900.0,
             2, 0, 0.1, 10, 26.0, 0.2, 0.2, 0.2]]
    return write(tmp_path / "results.sage.tsv", tsv(rows))


@pytest.fixture
def toppic_file(tmp_path):
    parameters = ("********************** Parameters **********************\n"
                  "Protein database file:\tecoli.fasta\n"
                  "Spectrum file:\tsample_ms2.msalign\n"
                  "Number of combined spectra:\t1\n"
                  "Fragmentation method:\tFILE\n"
                  "********************** Parameters **********************\n")
    header = ["Data file name", "Prsm ID", "Spectrum ID", "Fragmentation",
              "Scan(s)", "Retention time", "#peaks", "Charge",
              "Precursor mass", "Adjusted precursor mass", "Proteoform ID",
              "Feature intensity", "#Protein hits", "Protein accession",
              "Protein description", "First residue", "Last residue",
              "Proteoform", "Proteoform mass", "#unexpected modifications",
              "MIScore", "#matched peaks", "#matched fragment ions",
              "E-value", "Spectrum-level Q-value", "Proteoform-level Q-value"]
    rows = [header]
    for run, proteoform, rt in [
            ("C:/data/frac_01_ms2.msalign", "M.(A)[Acetyl]TVSKGEEL.F", 1200),
            ("C:/data/frac_01_ms2.msalign", "M.ATVSKGEEL.F", 1260),
            ("C:/data/frac_02_ms2.msalign", ".MSKGEELFTGVVPILVELDGDVNGHK.", 2400)]:
        rows.append([run, 0, 10, "HCD", 10, rt, 120, 8, 10000.0, 10000.01, 1,
                     1e7, 1, "sp|P0A7V0|RS2_ECOLI", "30S protein", 2, 50,
                     proteoform, 10000.0, 0, "-", 30, 25, 1e-10, 0, 0])
    return write(tmp_path / "frac_ms2_toppic_prsm_single.tsv",
                 parameters + tsv(rows))


@pytest.fixture
def generic_csv(tmp_path):
    df = pd.DataFrame({
        "Run": ["a_01", "a_01", "a_02", "a_10"],
        "Stripped Sequence": ["PEPTIDEK", "THIRDK", "ANOTHERR", "PEPTIDEK"],
        "Protein Group": ["P1", "P3", "P2", "P1"],
        "RT (sec)": [600, 900, 1500, 2400],
        "MyScore": ["1,5", "2,5", "3,0", "4,0"],
    })
    path = tmp_path / "custom export.csv"
    df.to_csv(path, sep=";", index=False)
    return str(path)


# --------------------------------------------------------------------------
# Tests
# --------------------------------------------------------------------------
def test_fragpipe(fragpipe_file):
    df, name = fmt.load_psm_table(fragpipe_file)
    assert name == "FragPipe (psm.tsv)"
    assert sorted(set(df[fmt.FILE])) == ["run_frac01", "run_frac02", "run_frac10"]
    assert list(df[fmt.PROTEIN]) == ["P1", "P1", "P2", "P3"]
    assert list(df[fmt.RT]) == [10.0, 10.2, 30.0, 40.0]          # s -> min
    assert df[fmt.MASS].iloc[0] == pytest.approx(900.001 + fmt.PROTON)
    assert df[fmt.DELTA_PPM].iloc[0] == pytest.approx(1.0)
    assert "Hyperscore" in df.columns                            # kept


def test_msfragger_several_files(msfragger_files):
    df, name = fmt.load_psm_table(msfragger_files)
    assert name == "MSFragger (.tsv)"
    assert "WRONGHIT" not in set(df[fmt.SEQUENCE])               # rank 1 only
    assert sorted(set(df[fmt.FILE])) == ["run_frac01", "run_frac02"]
    assert set(df[fmt.PROTEIN]) == {"P0", "P1"}
    assert list(df[fmt.RT]) == [12.5, 13.5, 12.5, 13.5]          # minutes


def test_maxquant(maxquant_file):
    df, name = fmt.load_psm_table(maxquant_file)
    assert name == "MaxQuant (msms/evidence)"
    assert list(df[fmt.SEQUENCE]) == ["PEPTIDEK", "ANOTHERR"]    # no REV/CON
    assert list(df[fmt.PROTEIN]) == ["P1", "P2"]


def test_sage(sage_file):
    df, name = fmt.load_psm_table(sage_file)
    assert name == "Sage"
    assert list(df[fmt.SEQUENCE]) == ["CPEPTIDEK", "ANOTHERR"]   # filtered
    assert list(df[fmt.FILE]) == ["frac01", "frac02"]
    assert list(df[fmt.PROTEIN]) == ["P1", "P2; P3"]


def test_toppic_with_parameter_block(toppic_file):
    df, name = fmt.load_psm_table(toppic_file)
    assert name == "TopPIC (top-down)"
    assert list(df[fmt.FILE]) == ["frac_01", "frac_01", "frac_02"]
    assert list(df[fmt.RT]) == [20.0, 21.0, 40.0]
    assert list(df[fmt.PROTEIN]) == ["P0A7V0"] * 3
    # proteoforms with different modifications stay different
    assert df[fmt.SEQUENCE].nunique() == 3


def test_generic_table_auto_mapping(generic_csv):
    df, name = fmt.load_psm_table(generic_csv)
    assert name == "Generic table"
    assert list(df[fmt.FILE]) == ["a_01", "a_01", "a_02", "a_10"]
    assert list(df[fmt.RT]) == [10.0, 15.0, 25.0, 40.0]          # "(sec)"
    assert list(df[fmt.PROTEIN]) == ["P1", "P3", "P2", "P1"]


def test_generic_table_manual_mapping(generic_csv):
    mapping = {fmt.SEQUENCE: "Stripped Sequence", fmt.FILE: "Run"}
    df, _ = fmt.load_psm_table(generic_csv, fmt.GENERIC, mapping)
    assert set(df[fmt.PROTEIN]) == {""}                          # not mapped
    assert fmt.RT not in df.columns or df[fmt.RT].isna().all()


def test_generic_table_without_sequence_fails(tmp_path):
    path = write(tmp_path / "x.tsv", "a\tb\n1\t2\n")
    with pytest.raises(ValueError, match="Peptide"):
        fmt.load_psm_table(path)


def test_wrong_explicit_format(maxquant_file):
    with pytest.raises(ValueError, match="no Sage file"):
        fmt.load_psm_table(maxquant_file, "Sage")


@pytest.mark.parametrize("text,expected", [
    ("[K].PEPtIDEK.[R]", "PEPTIDEK"),
    ("M.(A)[Acetyl]TVSK.L", "ATVSK"),
    (".MSKGEEL.", "MSKGEEL"),
    ("C[+57.0215]PEPTIDE", "CPEPTIDE"),
    ("_M(ox)PEK_", "MPEK"),
    ("n[42]PEPTIDE", "PEPTIDE"),
])
def test_plain_sequence(text, expected):
    assert fmt.plain_sequence(text) == expected


@pytest.mark.parametrize("text,expected", [
    ("C:\\data\\run_07.raw", "run_07"),
    ("frac_01_ms2.msalign", "frac_01"),
    ("x/frac_ms2_toppic_prsm_single.tsv", "frac"),
    ("frac01.mzML", "frac01"),
])
def test_run_name(text, expected):
    assert fmt.run_name(text) == expected


@pytest.mark.parametrize("fixture", ["fragpipe_file", "maxquant_file",
                                     "sage_file", "toppic_file",
                                     "generic_csv"])
def test_all_analyses_run_on_every_format(fixture, request, tmp_path):
    path = request.getfixturevalue(fixture)
    analyzer = PDAnalyzer(path, "", str(tmp_path), fixture)
    analyzer.createGraphs.export_enabled = False
    df = analyzer.ReadPSMs.psms_df
    feature = analyzer.ReadPSMs.retention_time
    peptide = df[analyzer.ReadPSMs.sequence].iloc[0]
    for analysis in registry.SINGLE_ANALYSES:
        if analysis.name in ("Fractions Protein Feature Distribution",
                             "Analyze Orthogonality"):
            continue
        parameter = {registry.FEATURE: feature,
                     registry.PEPTIDE: peptide}.get(analysis.parameter)
        table = registry.run_single(analysis.name, analyzer, df, parameter)
        assert table is None or isinstance(table, pd.DataFrame)


def test_gui_loads_msfragger_and_generic(qapp, msfragger_files,
                                         generic_csv, tmp_path):
    import GUI
    from conftest import wait_until_idle as _wait
    window = GUI.Ui(capture_output=False)
    errors = []
    window._show_error = lambda text, details="": errors.append(text)

    window.set_psm_file(msfragger_files)
    assert window.edit_name.text() == "run"
    window.edit_name.setText("fragger")
    window.edit_save_path.setText(str(tmp_path / "out"))
    window.add_dataset()
    _wait(qapp, window)
    assert errors == []
    assert window.table_file_names.rowCount() == 2

    # generic table: the column dialog is answered automatically
    asked = []
    window._ask_column_mapping = lambda f: asked.append(f) or {
        fmt.SEQUENCE: "Stripped Sequence", fmt.FILE: "Run",
        fmt.PROTEIN: "Protein Group"}
    window.set_psm_file(generic_csv)
    window.add_dataset()
    _wait(qapp, window)
    assert errors == [] and asked == [generic_csv]
    assert "custom export" in window.data_sets
    window.close()


def test_column_mapping_dialog(qapp, generic_csv):
    import GUI
    preview = fmt.read_table(generic_csv, nrows=5)
    dialog = GUI.ColumnMappingDialog(generic_csv, preview)
    mapping = dialog.mapping()
    assert mapping[fmt.SEQUENCE] == "Stripped Sequence"
    assert mapping[fmt.FILE] == "Run"
    assert mapping[fmt.RT] == "RT (sec)"
    dialog.combos[fmt.PROTEIN].setCurrentText(dialog.NONE_OPTION)
    assert fmt.PROTEIN not in dialog.mapping()




# --------------------------------------------------------------------------
# Layout of real files (TopPIC 2.1 with FLASHDeconv, FragPipe 22+)
# --------------------------------------------------------------------------
TOPPIC21_HEADER = [
    "Data file name", "Prsm ID", "Spectrum ID", "Precursor ID", "Fragmentation",
    "Scan(s)", "Retention time", "# Masses", "Charge", "Precursor mass",
    "Adjusted precursor mass", "N-terminal label mass", "Proteoform ID",
    "Proteoform intensity", "Feature ID", "Feature intensity", "Feature score",
    "Feature apex time", "# Protein hits", "Protein accession",
    "Protein description", "First residue", "Last residue",
    "Special amino acids", "Database protein sequence", "Previous amino acid",
    "Proteoform", "Next amino acid", "ProForma", "Proteoform mass",
    "Protein N-terminal form", "Fixed PTMs", "# Unexpected modifications",
    "Unexpected modifications", "# Variable PTMs", "Variable PTMs", "MIScore",
    "Alternative PTM explanation", "# Matched exp fragments",
    "# Matched theo fragments", "E-value", "Spectrum-level Q-value",
    "Proteoform-level Q-value", "Protein-level Q-value",
    "Proteoform classification"]


def toppic21_folder(root, run, rows):
    """<root>/<run>/r_ms2_toppic_prsm_single.tsv like TopPIC 2.1 writes it:
    'Data file name' is only '...\\r_ms2.msalign'."""
    folder = root / run
    folder.mkdir(parents=True)
    lines = ["********************** Parameters **********************",
             "Protein database file:                        \thuman.fasta",
             "Spectrum file:                                \tG:\\X~1\\r_ms2.msalign",
             "Search type:                                  \tTARGET+DECOY",
             "Version:                                      \t2.1.0",
             "********************** Parameters **********************", ""]
    table = [TOPPIC21_HEADER]
    for accession, proteoform, rt, q in rows:
        values = dict.fromkeys(TOPPIC21_HEADER, "-")
        values.update({
            "Data file name": "G:\\PXD038~1\\results\\atlas\\202112~2\\r_ms2.msalign",
            "Retention time": rt, "Charge": 9, "Precursor mass": 9000.0,
            "Adjusted precursor mass": 9000.0, "Proteoform mass": 9000.0,
            "Protein accession": accession, "Proteoform": proteoform,
            "E-value": 1e-9, "Spectrum-level Q-value": q})
        table.append([values[c] for c in TOPPIC21_HEADER])
    path = folder / "r_ms2_toppic_prsm_single.tsv"
    path.write_text("\n".join(lines) + tsv(table), encoding="utf-8")
    return str(path)


@pytest.fixture
def toppic21_files(tmp_path):
    root = tmp_path / "atlas"
    return [
        toppic21_folder(root, "Caco_highPH_Fr_01", [
            ("sp|P62328|TYB4_HUMAN", "[Acetyl]-SDKPDMAEIEK", 15.1, 0.0),
            ("DECOY_sp|Q86VZ2|WDR5B_HUMAN", "ACENTIDLHLL", 16.3, 0.0),
            ("sp|Q9BYV7|BCDO2_HUMAN", "FYGCGFRHLV", 16.1, 0.05)]),
        toppic21_folder(root, "Caco_highPH_Fr_02", [
            ("sp|P62328|TYB4_HUMAN", "SDKPD(M)[Oxidation]AEIEK", 40.5, 0.001)]),
        toppic21_folder(root, "Caco_highPH_Fr_10", [
            ("sp|P0CG48|UBC_HUMAN", "MQIFVKTLTGK", 70.2, 0.0)]),
    ]


def test_toppic21_real_layout(toppic21_files):
    df, name = fmt.load_psm_table(toppic21_files)
    assert name == "TopPIC (top-down)"
    # run = folder name, decoys and q > 0.01 removed, RT already in minutes
    assert list(df[fmt.FILE]) == ["Caco_highPH_Fr_01", "Caco_highPH_Fr_02",
                                  "Caco_highPH_Fr_10"]
    assert list(df[fmt.PROTEIN]) == ["P62328", "P62328", "P0CG48"]
    assert list(df[fmt.RT]) == [15.1, 40.5, 70.2]


def test_find_result_files_and_dataset_name(toppic21_files, tmp_path):
    found = fmt.find_result_files(str(tmp_path / "atlas"))
    assert [os.path.normpath(f) for f in found] == \
        [os.path.normpath(f) for f in toppic21_files]       # natural order
    assert fmt.suggest_dataset_name(found) == "Caco_highPH"


def test_fragpipe_decoys_and_contaminants(tmp_path):
    header = ["Spectrum", "Peptide", "Retention", "Protein", "Protein ID",
              "Is Decoy", "Is Contaminant"]
    rows = [header,
            ["A_01.1.1.2", "PEPTIDEK", 600, "sp|P1|A", "P1", "false", "false"],
            ["A_01.2.2.2", "KEDITPEP", 600, "rev_sp|P1|A", "P1", "true", "false"],
            ["A_01.3.3.2", "KERATINK", 600, "contam_sp|P04264|K2C1",
             "P04264", "false", "true"]]
    path = write(tmp_path / "psm.tsv", tsv(rows))
    df, _ = fmt.load_psm_table(path)
    assert list(df[fmt.SEQUENCE]) == ["PEPTIDEK"]


def test_same_run_name_in_several_files(tmp_path):
    """Generic tables without run column: every file is one run."""
    paths = []
    for i in (1, 2):
        folder = tmp_path / "F{}".format(i)
        folder.mkdir()
        paths.append(write(folder / "psm export.csv",
                           "Sequence,Protein\nPEPTIDEK,P1\n"))
    df, _ = fmt.load_psm_table(paths)
    assert list(df[fmt.FILE]) == ["F1", "F2"]


def test_comparison_of_different_fractionations(tmp_path, toppic21_files):
    from CompareData import CompareData
    a = PDAnalyzer(toppic21_files, "", str(tmp_path), "three")
    b = PDAnalyzer(toppic21_files[:2], "", str(tmp_path), "two")
    for d in (a, b):
        d.createGraphs.export_enabled = False
    cd = CompareData(str(tmp_path))
    df1, df2 = cd.fractions_identifications(a, b)
    assert list(df1.index) == list(df2.index)
    assert df2.iloc[-1].sum() == 0                       # missing fraction
    # every comparison uses all fractions of both datasets, in any order
    fractions = list(df1.index)
    results = cd.fractions_feature_identifications(b, a, fmt.MASS)
    assert [f for f, _, _ in results] == fractions
    peptide = a.ReadPSMs.psms_df[fmt.SEQUENCE].iloc[-1]
    e1, e2 = cd.elution_profile_peptide(b, a, peptide)
    assert list(e1) == list(e2) == fractions
    assert e1[fractions[-1]] == 0
    for count_1, count_2 in cd.elution_profile_top10_peptides(b, a).values():
        assert list(count_1) == list(count_2) == fractions


def test_gui_folder_dialog_and_run_table(qapp, toppic21_files, tmp_path):
    import GUI
    from conftest import wait_until_idle as _wait
    root = str(tmp_path / "atlas")
    dialog = GUI.FileSelectionDialog(root, fmt.find_result_files(root))
    dialog.edit_filter.setText("Fr_0")
    assert len(dialog.selected()) == 2
    dialog.edit_filter.setText("")
    assert len(dialog.selected()) == 3

    window = GUI.Ui(capture_output=False)
    errors = []
    window._show_error = lambda text, details="": errors.append(text)
    window.set_psm_file(dialog.selected())
    assert window.edit_name.text() == "Caco_highPH"
    window.edit_save_path.setText(str(tmp_path / "out"))
    window.add_dataset()
    _wait(qapp, window)
    assert errors == []
    runs = tmp_path / "runs.tsv"
    runs.write_text("run\tinclude\tseparation\tcondition\tfraction\treplicate\n"
                    "Caco_highPH_Fr_01\tyes\thighPH\thighPH\t01\t\n"
                    "Caco_highPH_Fr_10\tyes\thighPH\thighPH\t10\t\n",
                    encoding="utf-8")
    assert window.apply_assignment_file(str(runs)) == (2, 3)
    table = window.table_file_names
    values = {table.item(r, 1).text(): (table.item(r, 2).text(),
                                        table.item(r, 4).text())
              for r in range(table.rowCount())}
    assert values["Caco_highPH_Fr_10"] == ("10", "highPH")
    window.close()
