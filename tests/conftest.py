import os
import sys

import matplotlib

matplotlib.use("Agg")  # no GUI windows during tests

import pandas as pd
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

DEMO_PSMS = os.path.join(ROOT, "Datasets", "DEMO_Dataset.txt")
DEMO_FASTA = os.path.join(ROOT, "Datasets", "DEMO_FastaFile.fasta")


@pytest.fixture(autouse=True)
def _close_figures():
    yield
    import matplotlib.pyplot as plt
    plt.close("all")


def write_psm_file(path, rows):
    """Write a minimal Proteome Discoverer PSM export (tab separated)."""
    columns = ["Annotated Sequence", "Master Protein Accessions",
               "Spectrum File", "RT [min]", "XCorr", "MH+ [Da]",
               "DeltaM [ppm]", "Charge"]
    pd.DataFrame(rows, columns=columns).to_csv(path, sep="\t", index=False)
    return str(path)


@pytest.fixture
def small_psm_file(tmp_path):
    rows = [
        # sequence, protein, file, RT, XCorr, MH+, DeltaM, charge
        ["PEPTIDEK", "P1", "f_2.raw", 10.0, "2,5", 900.1, -1.2, 2],
        ["PEPTIDEK", "P1", "f_2.raw", 11.0, "3,5", 900.1, 0.5, 2],
        ["PEPTIDEK", "P1", "f_10.raw", 30.0, "1,0", 900.1, 1.0, 2],
        ["ANOTHERR", "P2", "f_10.raw", 40.0, "4,0", 1000.2, -0.3, 3],
        ["THIRDK", "P3", "f_1.raw", 5.0, "2,0", 700.3, 0.1, 2],
        ["THIRDK", "P3", "f_2.raw", 15.0, "2,2", 700.3, 0.2, 2],
    ]
    return write_psm_file(tmp_path / "psms.txt", rows)


@pytest.fixture
def small_fasta(tmp_path):
    path = tmp_path / "db.fasta"
    path.write_text(
        ">sp|P1|PROT1 test\nMKPEPTIDEKLL\n"
        ">sp|P2|PROT2 test\nMANOTHERRGG\n"
        ">P3 plain header\nMTHIRDKAA\n")
    return str(path)


# --------------------------------------------------------------------------
# GUI (offscreen)
# --------------------------------------------------------------------------
@pytest.fixture(scope="session")
def qapp():
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    QtWidgets = pytest.importorskip("PyQt5.QtWidgets")
    return QtWidgets.QApplication.instance() or QtWidgets.QApplication([])


def wait_until_idle(app, window, timeout=60):
    """Process Qt events until the background job of the window is done."""
    import time
    start = time.time()
    while window._busy and time.time() - start < timeout:
        app.processEvents()
        time.sleep(0.01)
    app.processEvents()
