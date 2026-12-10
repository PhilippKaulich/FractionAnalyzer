# -*- coding: utf-8 -*-
"""
Graphical user interface of the Fraction Analyzer.

Left: workflow (data -> fractions -> analysis -> comparison).
Right: results (embedded plots + table) and a log.

@author: Philipp T. Kaulich
"""

import os
import re
import sys
import threading
import traceback

import matplotlib

matplotlib.use("Agg")  # figures are created in a worker and embedded

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.backends.backend_qtagg import (
    FigureCanvasQTAgg, NavigationToolbar2QT)
from PyQt5 import QtCore, QtGui, QtWidgets
from PyQt5.QtCore import Qt

import AnalysisRegistry as registry
import InputFormats
from CompareData import CompareData
from MyTools import MyTools
from PDAnalyzer import PDAnalyzer
from Settings import Settings


ACCENT = Settings.color_dataset_1
HIGHLIGHT = Settings.color_dataset_2
ALL = "All"
FASTA_EXTENSIONS = (".fasta", ".fa", ".faa", ".fas")

STYLESHEET = """
QWidget { font-size: 10pt; }
QMainWindow { background: #eef1f5; }
QWidget#sidePanel { background: #eef1f5; }
QLabel#appTitle { font-size: 16pt; font-weight: 700; color: %(accent)s; }
QLabel#appVersion { color: #7a8490; }
QLabel#hint { color: #6b7580; }
QLabel#description { color: #4d5864; background: #f4f7fa;
    border-left: 3px solid %(highlight)s; padding: 6px 8px; }
QLabel#resultTitle { font-size: 13pt; font-weight: 700; color: %(accent)s; }
QGroupBox { background: white; border: 1px solid #dbe1e8; border-radius: 8px;
    margin-top: 16px; padding: 12px 10px 10px 10px; font-weight: 600; }
QGroupBox::title { subcontrol-origin: margin; left: 12px; padding: 0 4px;
    color: %(accent)s; }
QPushButton { background: white; border: 1px solid #c5ced8; border-radius: 6px;
    padding: 5px 12px; }
QPushButton:hover { background: #eef3f8; border-color: #94a9bf; }
QPushButton:pressed { background: #dfe8f1; }
QPushButton:disabled { color: #a3abb4; background: #f3f5f7; border-color: #dde2e7; }
QPushButton[primary="true"] { background: %(accent)s; color: white; border: none;
    font-weight: 600; padding: 8px 16px; }
QPushButton[primary="true"]:hover { background: #2d567d; }
QPushButton[primary="true"]:disabled { background: #9aabbd; color: #eef2f6; }
QLineEdit, QComboBox { background: white; border: 1px solid #c5ced8;
    border-radius: 5px; padding: 4px 6px; min-height: 20px; }
QLineEdit:focus, QComboBox:focus { border: 1px solid %(accent)s; }
QLineEdit, QComboBox, QListWidget, QTableView, QPlainTextEdit { color: #1d2733; }
QComboBox QAbstractItemView { background: white; color: #1d2733;
    border: 1px solid #c5ced8; outline: 0;
    selection-background-color: #d6e2ee; selection-color: #1d2733; }
QComboBox QAbstractItemView::item { min-height: 24px; }
QComboBox QAbstractItemView::item:selected,
QComboBox QAbstractItemView::item:hover { background: #d6e2ee; color: #1d2733; }
QComboBox:disabled, QLineEdit:disabled { color: #9aa3ad; background: #f3f5f7; }
QLineEdit[readOnly="true"] { background: #f6f8fa; }
QTabWidget::pane { border: 1px solid #dbe1e8; border-radius: 6px;
    background: white; top: -1px; }
QTabBar::tab { background: transparent; color: #5a6672; padding: 6px 10px;
    border: none; border-bottom: 3px solid transparent; margin-right: 1px; }
QTabBar::tab:selected { color: %(accent)s;
    border-bottom: 3px solid %(highlight)s; }
QTabBar::tab:hover:!selected { color: %(accent)s; }
QTableView { background: white; gridline-color: #e7ebf0; border: 1px solid #dbe1e8;
    alternate-background-color: #f7f9fb; selection-background-color: #d6e2ee;
    selection-color: black; }
QHeaderView::section { background: #f0f3f7; border: none;
    border-bottom: 1px solid #dbe1e8; border-right: 1px solid #e7ebf0;
    padding: 4px 6px; font-weight: 600; }
QListWidget { background: white; border: 1px solid #dbe1e8; border-radius: 6px; }
QListWidget::item { padding: 5px; }
QListWidget::item:selected { background: #d6e2ee; color: black; }
QPlainTextEdit#log { background: #fbfcfd; border: 1px solid #dbe1e8;
    border-radius: 6px; font-family: Consolas, "Courier New", monospace;
    font-size: 9pt; color: #33404d; }
QScrollArea { border: none; background: transparent; }
QStatusBar { background: white; border-top: 1px solid #dbe1e8; }
QSplitter::handle { background: #eef1f5; }
""" % {"accent": ACCENT, "highlight": HIGHLIGHT}


# ==========================================================================
# Helpers
# ==========================================================================
def filter_psms(psms_df, condition, replicate):
    """Restrict the PSM table to a condition / replicate ('All' = no filter)."""
    no_filter = ("", "all", "none")
    if condition and condition.lower() not in no_filter:
        psms_df = psms_df[psms_df["condition"] == condition]
    if replicate and replicate.lower() not in no_filter:
        psms_df = psms_df[psms_df["replicate"] == replicate]
    return psms_df


def safe_file_name(text):
    return re.sub(r'[\\/:*?"<>|#]+', "_", text).strip() or "result"


def capture_figures(function, *args, **kwargs):
    """Run `function` and return (result, figures created meanwhile)."""
    before = set(plt.get_fignums())
    result = function(*args, **kwargs)
    figures = []
    for number in plt.get_fignums():
        if number not in before:
            figure = plt.figure(number)
            plt.close(figure)  # detach from pyplot, keep the Figure object
            figures.append(figure)
    return result, figures


class LogStream(QtCore.QObject):
    """File-like object that forwards print() output to the log widget
    (thread safe through a queued signal)."""
    text_written = QtCore.pyqtSignal(str)

    def __init__(self, original=None):
        super().__init__()
        self.original = original

    def write(self, text):
        if text:
            self.text_written.emit(str(text))
            if self.original is not None:
                try:
                    self.original.write(text)
                except Exception:
                    pass

    def flush(self):
        if self.original is not None:
            try:
                self.original.flush()
            except Exception:
                pass


class WorkerSignals(QtCore.QObject):
    finished = QtCore.pyqtSignal(object)
    failed = QtCore.pyqtSignal(str, str)


class Worker(QtCore.QRunnable):
    """Runs a function in the thread pool. Only one worker runs at a time
    (pyplot is not thread safe)."""
    lock = threading.Lock()

    def __init__(self, function, *args, **kwargs):
        super().__init__()
        self.function, self.args, self.kwargs = function, args, kwargs
        self.signals = WorkerSignals()

    def run(self):
        with Worker.lock:
            try:
                result = self.function(*self.args, **self.kwargs)
            except Exception as error:
                self.signals.failed.emit(str(error), traceback.format_exc())
                return
        self.signals.finished.emit(result)


class PandasModel(QtCore.QAbstractTableModel):
    def __init__(self, df):
        super().__init__()
        self.df = df

    def rowCount(self, parent=QtCore.QModelIndex()):
        return 0 if parent.isValid() else len(self.df)

    def columnCount(self, parent=QtCore.QModelIndex()):
        return 0 if parent.isValid() else len(self.df.columns)

    def data(self, index, role=Qt.DisplayRole):
        if not index.isValid():
            return None
        value = self.df.iat[index.row(), index.column()]
        if role == Qt.DisplayRole:
            if isinstance(value, float):
                if value != value:
                    return ""
                return "{:.4g}".format(value) if abs(value) < 1e5 else \
                    "{:.1f}".format(value)
            return str(value)
        if role == Qt.TextAlignmentRole and isinstance(value, (int, float)):
            return int(Qt.AlignRight | Qt.AlignVCenter)
        return None

    def headerData(self, section, orientation, role=Qt.DisplayRole):
        if role != Qt.DisplayRole:
            return None
        if orientation == Qt.Horizontal:
            return str(self.df.columns[section])
        return str(section + 1)

    def sort(self, column, order=Qt.AscendingOrder):
        if column < 0:
            return
        values = self.df.iloc[:, column]
        numeric = pd.to_numeric(values, errors="coerce")
        if numeric.notna().all():
            keys = list(numeric)
        else:
            keys = [MyTools.natural_sort_key(v) for v in values]
        positions = sorted(range(len(keys)), key=keys.__getitem__,
                           reverse=order == Qt.DescendingOrder)
        self.layoutAboutToBeChanged.emit()
        self.df = self.df.iloc[positions].reset_index(drop=True)
        self.layoutChanged.emit()


def primary_button(text):
    button = QtWidgets.QPushButton(text)
    button.setProperty("primary", True)
    button.setCursor(Qt.PointingHandCursor)
    return button


def hint_label(text):
    label = QtWidgets.QLabel(text)
    label.setObjectName("hint")
    label.setWordWrap(True)
    return label


# ==========================================================================
# Result view
# ==========================================================================
class ResultView(QtWidgets.QWidget):
    """One analysis result: figures (with matplotlib toolbar) and table."""

    def __init__(self, title, subtitle, figures, table, save_path, parent=None):
        super().__init__(parent)
        self.title, self.figures, self.table = title, figures, table
        self.save_path = save_path

        layout = QtWidgets.QVBoxLayout(self)
        layout.setContentsMargins(10, 10, 10, 10)

        header = QtWidgets.QHBoxLayout()
        text = QtWidgets.QVBoxLayout()
        title_label = QtWidgets.QLabel(title)
        title_label.setObjectName("resultTitle")
        text.addWidget(title_label)
        text.addWidget(hint_label(subtitle))
        header.addLayout(text, 1)
        if figures:
            button = QtWidgets.QPushButton("Save figures…")
            button.clicked.connect(self.save_figures)
            header.addWidget(button)
        if table is not None:
            button = QtWidgets.QPushButton("Export table…")
            button.clicked.connect(self.export_table)
            header.addWidget(button)
        layout.addLayout(header)

        splitter = QtWidgets.QSplitter(Qt.Vertical)
        if figures:
            scroll = QtWidgets.QScrollArea()
            scroll.setWidgetResizable(True)
            container = QtWidgets.QWidget()
            container.setStyleSheet("background: white;")
            figure_layout = QtWidgets.QVBoxLayout(container)
            for figure in figures:
                try:  # re-layout on every resize of the canvas
                    figure.set_layout_engine("tight")
                except RuntimeError:
                    pass
                canvas = FigureCanvasQTAgg(figure)
                canvas.setSizePolicy(QtWidgets.QSizePolicy.Expanding,
                                     QtWidgets.QSizePolicy.Expanding)
                canvas.setMinimumHeight(300 if len(figures) == 1 else 460)
                figure_layout.addWidget(NavigationToolbar2QT(canvas, container))
                figure_layout.addWidget(canvas)
            if len(figures) > 1:
                figure_layout.addStretch()
            scroll.setWidget(container)
            splitter.addWidget(scroll)
        if table is not None:
            view = QtWidgets.QTableView()
            view.setModel(PandasModel(table))
            view.setAlternatingRowColors(True)
            view.horizontalHeader().setSortIndicator(-1, Qt.AscendingOrder)
            view.setSortingEnabled(True)
            view.horizontalHeader().setStretchLastSection(True)
            view.verticalHeader().setDefaultSectionSize(24)
            view.resizeColumnsToContents()
            splitter.addWidget(view)
        if figures and table is not None:
            splitter.setStretchFactor(0, 3)
            splitter.setStretchFactor(1, 1)
        layout.addWidget(splitter, 1)

    def file_stem(self):
        return safe_file_name(self.title)

    def export_table(self):
        default = os.path.join(self.save_path or "", self.file_stem() + ".csv")
        file_name, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, Settings.export_file_open_dialog, default,
            Settings.export_file_filter)
        if file_name:
            self.table.to_csv(file_name, index=False)
            print("Table saved:", file_name)

    def save_figures(self):
        folder = QtWidgets.QFileDialog.getExistingDirectory(
            self, "Save figures to", self.save_path or "")
        if folder:
            for path in self.write_files(folder, tables=False):
                print("Figure saved:", path)

    def write_files(self, folder, tables=True, figures=True):
        os.makedirs(folder, exist_ok=True)
        written = []
        stem = self.file_stem()
        if figures:
            for index, figure in enumerate(self.figures, start=1):
                suffix = "" if len(self.figures) == 1 else "_{}".format(index)
                path = os.path.join(folder, "{}{}.png".format(stem, suffix))
                figure.savefig(path, dpi=300, bbox_inches="tight")
                written.append(path)
        if tables and self.table is not None:
            path = os.path.join(folder, stem + ".csv")
            self.table.to_csv(path, index=False)
            written.append(path)
        return written


class FileSelectionDialog(QtWidgets.QDialog):
    """Choose result files found in a folder (with a text filter, e.g.
    'highPH' to take only one fractionation series)."""

    def __init__(self, folder, files, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Select result files")
        self.resize(760, 560)
        self.folder = folder
        layout = QtWidgets.QVBoxLayout(self)
        layout.addWidget(hint_label(
            "{} result files found in <b>{}</b>. All checked files are "
            "combined into <b>one</b> dataset; add every fractionation series "
            "as its own dataset to compare them.".format(len(files), folder)))
        self.edit_filter = QtWidgets.QLineEdit()
        self.edit_filter.setPlaceholderText(
            "Filter, e.g. highPH or Trypsin (several words: all must match)")
        self.edit_filter.textChanged.connect(self._apply_filter)
        layout.addWidget(self.edit_filter)
        self.list = QtWidgets.QListWidget()
        for path in files:
            item = QtWidgets.QListWidgetItem(os.path.relpath(path, folder))
            item.setData(Qt.UserRole, path)
            item.setFlags(item.flags() | Qt.ItemIsUserCheckable)
            item.setCheckState(Qt.Checked)
            self.list.addItem(item)
        self.list.itemChanged.connect(self._update_count)
        layout.addWidget(self.list, 1)
        row = QtWidgets.QHBoxLayout()
        for text, state in (("Check visible", Qt.Checked),
                            ("Uncheck visible", Qt.Unchecked)):
            button = QtWidgets.QPushButton(text)
            button.clicked.connect(lambda _, s=state: self._check_visible(s))
            row.addWidget(button)
        row.addStretch(1)
        self.label_count = QtWidgets.QLabel()
        row.addWidget(self.label_count)
        layout.addLayout(row)
        buttons = QtWidgets.QDialogButtonBox(
            QtWidgets.QDialogButtonBox.Ok | QtWidgets.QDialogButtonBox.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)
        self._update_count()

    def _items(self):
        return [self.list.item(i) for i in range(self.list.count())]

    def _apply_filter(self, text):
        words = text.lower().split()
        for item in self._items():
            visible = all(w in item.text().lower() for w in words)
            item.setHidden(not visible)
            item.setCheckState(Qt.Checked if visible else Qt.Unchecked)
        self._update_count()

    def _check_visible(self, state):
        for item in self._items():
            if not item.isHidden():
                item.setCheckState(state)

    def _update_count(self, *args):
        self.label_count.setText("{} of {} files selected".format(
            len(self.selected()), self.list.count()))

    def selected(self):
        return [item.data(Qt.UserRole) for item in self._items()
                if item.checkState() == Qt.Checked]


class ColumnMappingDialog(QtWidgets.QDialog):
    """Assign the columns of an unknown table (generic format)."""
    FILE_NAME_OPTION = "(file name = one run)"
    NONE_OPTION = "(not available)"
    SELECT_OPTION = "(please select)"

    def __init__(self, file_name, preview, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Assign columns")
        self.resize(820, 560)
        columns = [str(c) for c in preview.columns]
        guess = InputFormats.guess_mapping(columns)

        layout = QtWidgets.QVBoxLayout(self)
        layout.addWidget(hint_label(
            "<b>{}</b> was not recognized as a known format. Please tell "
            "which column contains what. Fields marked with * are required; "
            "all other numeric columns can be used as properties."
            .format(os.path.basename(file_name))))

        form = QtWidgets.QFormLayout()
        self.combos = {}
        for field, label, required in InputFormats.MAPPING_FIELDS:
            combo = QtWidgets.QComboBox()
            combo.setItemDelegate(QtWidgets.QStyledItemDelegate(combo))
            if field == InputFormats.FILE:
                combo.addItem(self.FILE_NAME_OPTION)
            elif not required:
                combo.addItem(self.NONE_OPTION)
            else:
                combo.addItem(self.SELECT_OPTION)
            combo.addItems(columns)
            if guess.get(field):
                combo.setCurrentText(guess[field])
            self.combos[field] = combo
            form.addRow(label + (" *" if required and
                                 field != InputFormats.FILE else ""), combo)
        layout.addLayout(form)

        layout.addWidget(QtWidgets.QLabel("<b>Preview</b>"))
        view = QtWidgets.QTableView()
        view.setModel(PandasModel(preview.head(20).astype(str)))
        view.setAlternatingRowColors(True)
        view.verticalHeader().setDefaultSectionSize(22)
        layout.addWidget(view, 1)

        buttons = QtWidgets.QDialogButtonBox(
            QtWidgets.QDialogButtonBox.Ok | QtWidgets.QDialogButtonBox.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)

    def mapping(self):
        result = {}
        for field, combo in self.combos.items():
            text = combo.currentText()
            if text not in (self.FILE_NAME_OPTION, self.NONE_OPTION,
                            self.SELECT_OPTION):
                result[field] = text
        return result

    def accept(self):
        if not self.mapping().get(InputFormats.SEQUENCE):
            QtWidgets.QMessageBox.warning(
                self, "Assign columns", "Please select the sequence column.")
            return
        super().accept()


class WelcomePage(QtWidgets.QWidget):
    def __init__(self, parent=None):
        super().__init__(parent)
        layout = QtWidgets.QVBoxLayout(self)
        layout.setAlignment(Qt.AlignCenter)
        title = QtWidgets.QLabel("Welcome to the {}".format(Settings.app_name))
        title.setObjectName("resultTitle")
        title.setAlignment(Qt.AlignCenter)
        steps = QtWidgets.QLabel(
            "<ol style='line-height:150%'>"
            "<li><b>Data</b> – choose the result file(s) of the search "
            "(Proteome Discoverer, FragPipe/MSFragger, MaxQuant, Sage, TopPIC "
            "or any table) and optionally the fasta file, then add the "
            "dataset. You can also drop the files onto this window.</li>"
            "<li><b>Fractions</b> – assign fraction numbers, replicates and "
            "conditions to the raw files.</li>"
            "<li><b>Analysis</b> – analyze one dataset.</li>"
            "<li><b>Comparison</b> – compare two or more datasets.</li>"
            "</ol>Results appear here as tabs with plots and tables.")
        steps.setObjectName("hint")
        steps.setWordWrap(True)
        steps.setMaximumWidth(520)
        layout.addWidget(title)
        layout.addWidget(steps)


# ==========================================================================
# Main window
# ==========================================================================
# columns of the fraction assignment table
ASSIGNMENT_COLUMNS = ["Dataset", "Raw file", "Fraction", "Replicate",
                      "Condition"]
COL_DATASET, COL_RAW, COL_FRACTION, COL_REPLICATE, COL_CONDITION = range(5)


class Ui(QtWidgets.QMainWindow):

    def __init__(self, capture_output=True):
        super().__init__()
        self.setWindowTitle(Settings.app_name)
        self.resize(1380, 860)
        self.setAcceptDrops(True)

        self.settings = QtCore.QSettings("FractionAnalyzer", "FractionAnalyzer")
        self.data_sets = {}
        self.thread_pool = QtCore.QThreadPool.globalInstance()
        self._busy = False
        self._current_worker = None   # keeps the signals of the running job

        self._build_ui()
        self._build_menu()
        # the default combo delegate ignores the stylesheet (no highlight)
        for combo in self.findChildren(QtWidgets.QComboBox):
            combo.setItemDelegate(QtWidgets.QStyledItemDelegate(combo))

        if capture_output:
            self.log_stream = LogStream(sys.__stdout__)
            self.log_stream.text_written.connect(self._append_log)
            sys.stdout = self.log_stream
        self.selection_analysis()
        self.comparison_analysis()
        self._update_format_hint()

    # ------------------------------------------------------------------
    # Construction
    # ------------------------------------------------------------------
    def _build_ui(self):
        splitter = QtWidgets.QSplitter(Qt.Horizontal)
        splitter.setChildrenCollapsible(False)
        splitter.addWidget(self._build_side_panel())

        right = QtWidgets.QSplitter(Qt.Vertical)
        self.results = QtWidgets.QTabWidget()
        self.results.setTabsClosable(True)
        self.results.setMovable(True)
        self.results.setDocumentMode(True)
        self.results.setElideMode(Qt.ElideNone)
        self.results.setUsesScrollButtons(True)
        self.results.tabBar().setExpanding(False)
        self.results.tabCloseRequested.connect(self._close_result)
        self.results.addTab(WelcomePage(), "Start")
        right.addWidget(self.results)

        log_box = QtWidgets.QWidget()
        log_layout = QtWidgets.QVBoxLayout(log_box)
        log_layout.setContentsMargins(0, 4, 0, 0)
        log_header = QtWidgets.QHBoxLayout()
        log_header.addWidget(QtWidgets.QLabel("<b>Log</b>"))
        log_header.addStretch()
        clear = QtWidgets.QPushButton("Clear")
        clear.clicked.connect(lambda: self.log.clear())
        log_header.addWidget(clear)
        log_layout.addLayout(log_header)
        self.log = QtWidgets.QPlainTextEdit()
        self.log.setObjectName("log")
        self.log.setReadOnly(True)
        self.log.setMaximumBlockCount(5000)
        log_layout.addWidget(self.log)
        right.addWidget(log_box)
        right.setStretchFactor(0, 5)
        right.setStretchFactor(1, 1)
        right.setSizes([700, 140])
        splitter.addWidget(right)
        splitter.setStretchFactor(1, 1)
        splitter.setSizes([470, 910])

        wrapper = QtWidgets.QWidget()
        wrapper_layout = QtWidgets.QHBoxLayout(wrapper)
        wrapper_layout.setContentsMargins(8, 8, 8, 0)
        wrapper_layout.addWidget(splitter)
        self.setCentralWidget(wrapper)

        self.progress = QtWidgets.QProgressBar()
        self.progress.setRange(0, 0)
        self.progress.setMaximumWidth(160)
        self.progress.setMaximumHeight(14)
        self.progress.setTextVisible(False)
        self.progress.hide()
        self.statusBar().addPermanentWidget(self.progress)
        self.statusBar().showMessage("Ready")

    def _build_side_panel(self):
        panel = QtWidgets.QWidget()
        panel.setObjectName("sidePanel")
        panel.setMinimumWidth(420)
        layout = QtWidgets.QVBoxLayout(panel)
        layout.setContentsMargins(0, 0, 0, 0)

        header = QtWidgets.QHBoxLayout()
        title = QtWidgets.QLabel(Settings.app_name)
        title.setObjectName("appTitle")
        version = QtWidgets.QLabel("v" + Settings.version)
        version.setObjectName("appVersion")
        header.addWidget(title)
        header.addWidget(version, 0, Qt.AlignBottom)
        header.addStretch()
        layout.addLayout(header)

        self.steps = QtWidgets.QTabWidget()
        self.steps.setUsesScrollButtons(False)
        self.steps.tabBar().setExpanding(True)
        self.steps.addTab(self._scrollable(self._build_data_page()), "1  Data")
        self.steps.addTab(self._build_fraction_page(), "2  Fractions")
        self.steps.addTab(self._scrollable(self._build_analysis_page()),
                          "3  Analysis")
        self.steps.addTab(self._scrollable(self._build_comparison_page()),
                          "4  Comparison")
        layout.addWidget(self.steps, 1)
        return panel

    @staticmethod
    def _scrollable(widget):
        scroll = QtWidgets.QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setWidget(widget)
        return scroll

    def _file_row(self, line_edit, callback, tooltip):
        row = QtWidgets.QHBoxLayout()
        line_edit.setToolTip(tooltip)
        row.addWidget(line_edit, 1)
        button = QtWidgets.QPushButton("Browse…")
        button.clicked.connect(callback)
        row.addWidget(button)
        return row

    def _build_data_page(self):
        page = QtWidgets.QWidget()
        layout = QtWidgets.QVBoxLayout(page)

        box = QtWidgets.QGroupBox("New dataset")
        form = QtWidgets.QFormLayout(box)
        form.setLabelAlignment(Qt.AlignLeft)
        self.edit_psm = QtWidgets.QLineEdit()
        self.edit_psm.setPlaceholderText("PSM / PrSM table(s): .txt, .tsv, .csv")
        row = self._file_row(
            self.edit_psm, self.load_psm_file,
            "PSM / PrSM table of the search engine. Several files (e.g. one "
            "per fraction) are combined into one dataset; separate them with ';'.")
        button = QtWidgets.QPushButton("Folder…")
        button.setToolTip("Search a folder (with subfolders) for result files, "
                          "e.g. one TopPIC or FragPipe folder per fraction")
        button.clicked.connect(self.load_psm_folder)
        row.addWidget(button)
        form.addRow("Result file(s)", row)
        self.combo_format = QtWidgets.QComboBox()
        self.combo_format.addItem(InputFormats.AUTO)
        for input_format in InputFormats.FORMATS:
            self.combo_format.addItem(input_format.name)
        self.combo_format.currentIndexChanged.connect(self._update_format_hint)
        form.addRow("Format", self.combo_format)
        self.label_format = QtWidgets.QLabel()
        self.label_format.setObjectName("description")
        self.label_format.setWordWrap(True)
        form.addRow(self.label_format)
        self.edit_fasta = QtWidgets.QLineEdit()
        self.edit_fasta.setPlaceholderText("optional, needed for protein properties")
        form.addRow("Fasta file", self._file_row(
            self.edit_fasta, self.load_fasta_file,
            "Fasta file used for the database search"))
        self.edit_name = QtWidgets.QLineEdit()
        self.edit_name.setPlaceholderText("Name used in plots and legends")
        form.addRow("Name", self.edit_name)
        self.edit_save_path = QtWidgets.QLineEdit()
        self.edit_save_path.setPlaceholderText("Folder for exported results")
        form.addRow("Results", self._file_row(
            self.edit_save_path, self.load_save_path,
            "Folder in which exported tables and figures are saved"))
        self.button_add = primary_button("Add dataset")
        self.button_add.clicked.connect(self.add_dataset)
        form.addRow(self.button_add)
        layout.addWidget(box)

        box = QtWidgets.QGroupBox("Loaded datasets")
        box_layout = QtWidgets.QVBoxLayout(box)
        self.list_datasets = QtWidgets.QListWidget()
        self.list_datasets.setMinimumHeight(120)
        box_layout.addWidget(self.list_datasets)
        row = QtWidgets.QHBoxLayout()
        self.button_remove = QtWidgets.QPushButton("Remove")
        self.button_remove.clicked.connect(self.remove_dataset)
        row.addStretch()
        row.addWidget(self.button_remove)
        box_layout.addLayout(row)
        layout.addWidget(box)
        layout.addWidget(hint_label(
            "Supported: Proteome Discoverer, FragPipe (psm.tsv), MSFragger "
            "(.tsv), MaxQuant (msms.txt / evidence.txt), Sage, TopPIC "
            "(top-down) and any other table via column assignment.<br>"
            "Tip: drag & drop result files and a fasta file onto the window."))
        layout.addStretch()
        return page

    def _build_fraction_page(self):
        page = QtWidgets.QWidget()
        layout = QtWidgets.QVBoxLayout(page)
        layout.addWidget(hint_label(
            "Give every raw file a fraction name (e.g. 1, 2, 3 …). Raw files "
            "with the same fraction name are analyzed together. Replicates "
            "and conditions can be used as filters in the analysis."))
        self.table_file_names = QtWidgets.QTableWidget(0, len(ASSIGNMENT_COLUMNS))
        self.table_file_names.setHorizontalHeaderLabels(ASSIGNMENT_COLUMNS)
        self.table_file_names.setAlternatingRowColors(True)
        self.table_file_names.setTextElideMode(Qt.ElideLeft)
        self.table_file_names.setWordWrap(False)
        self.table_file_names.verticalHeader().setDefaultSectionSize(24)
        self.table_file_names.horizontalHeader().setSectionResizeMode(
            QtWidgets.QHeaderView.Interactive)
        self.table_file_names.horizontalHeader().setStretchLastSection(True)
        self.table_file_names.setSelectionMode(
            QtWidgets.QAbstractItemView.ExtendedSelection)
        layout.addWidget(self.table_file_names, 1)

        row = QtWidgets.QHBoxLayout()
        number = QtWidgets.QPushButton("Number fractions")
        number.setToolTip("Fraction names 1, 2, 3 … in the order of the raw files")
        number.clicked.connect(self.number_fractions)
        reset = QtWidgets.QPushButton("Reset")
        reset.setToolTip("Raw file names as fraction names, no replicates/conditions")
        reset.clicked.connect(self.delete_all_replicate)
        row.addWidget(number)
        row.addWidget(reset)
        row.addStretch()
        load = QtWidgets.QPushButton("Load…")
        load.setToolTip("Load an assignment from a csv file")
        load.clicked.connect(self.load_assignment)
        save = QtWidgets.QPushButton("Save…")
        save.setToolTip("Save the assignment as csv file")
        save.clicked.connect(self.save_assignment)
        row.addWidget(load)
        row.addWidget(save)
        layout.addLayout(row)
        self.button_assign = primary_button("Apply assignment")
        self.button_assign.clicked.connect(self.assign_replicate_conditions)
        layout.addWidget(self.button_assign)
        return page

    def _analysis_controls(self, analyses):
        combo = QtWidgets.QComboBox()
        for analysis in analyses:
            combo.addItem(analysis.name)
        description = QtWidgets.QLabel()
        description.setObjectName("description")
        description.setWordWrap(True)
        parameter_label = QtWidgets.QLabel("Property")
        parameter = QtWidgets.QComboBox()
        parameter.setEditable(True)
        parameter.setInsertPolicy(QtWidgets.QComboBox.NoInsert)
        completer = parameter.completer()
        completer.setFilterMode(Qt.MatchContains)
        completer.setCaseSensitivity(Qt.CaseInsensitive)
        completer.setCompletionMode(QtWidgets.QCompleter.PopupCompletion)
        return combo, description, parameter_label, parameter

    def _build_analysis_page(self):
        page = QtWidgets.QWidget()
        layout = QtWidgets.QVBoxLayout(page)

        box = QtWidgets.QGroupBox("Selection")
        form = QtWidgets.QFormLayout(box)
        self.combo_selection_dataset = QtWidgets.QComboBox()
        self.combo_selection_dataset.currentIndexChanged.connect(
            self.selection_analysis)
        form.addRow("Dataset", self.combo_selection_dataset)
        self.combo_selection_condition = QtWidgets.QComboBox()
        form.addRow("Condition", self.combo_selection_condition)
        self.combo_selection_replicate = QtWidgets.QComboBox()
        form.addRow("Replicate", self.combo_selection_replicate)
        layout.addWidget(box)

        box = QtWidgets.QGroupBox("Analysis")
        form = QtWidgets.QFormLayout(box)
        (self.combo_selection_analysis, self.label_selection_description,
         self.label_selection_parameter, self.combo_analysis) = \
            self._analysis_controls(registry.SINGLE_ANALYSES)
        self.combo_selection_analysis.currentIndexChanged.connect(
            self.selection_analysis)
        form.addRow("Type", self.combo_selection_analysis)
        form.addRow(self.label_selection_description)
        form.addRow(self.label_selection_parameter, self.combo_analysis)
        self.check_show_data = QtWidgets.QCheckBox("Show data points")
        form.addRow(self.check_show_data)
        self.check_export = QtWidgets.QCheckBox(
            "Save table and figures to the results folder")
        form.addRow(self.check_export)
        layout.addWidget(box)

        self.button_selection_process = primary_button("Run analysis")
        self.button_selection_process.clicked.connect(self.process_selection)
        layout.addWidget(self.button_selection_process)
        layout.addStretch()
        return page

    def _build_comparison_page(self):
        page = QtWidgets.QWidget()
        layout = QtWidgets.QVBoxLayout(page)

        box = QtWidgets.QGroupBox("Datasets")
        form = QtWidgets.QFormLayout(box)
        self.combo_comparison_1 = QtWidgets.QComboBox()
        self.combo_comparison_2 = QtWidgets.QComboBox()
        self.combo_comparison_1.currentIndexChanged.connect(self.comparison_analysis)
        form.addRow("Dataset 1", self.combo_comparison_1)
        form.addRow("Dataset 2", self.combo_comparison_2)
        layout.addWidget(box)

        box = QtWidgets.QGroupBox("Comparison")
        form = QtWidgets.QFormLayout(box)
        (self.combo_comparison_analysis, self.label_comparison_description,
         self.label_comparison_parameter, self.combo_comparison) = \
            self._analysis_controls(registry.COMPARISON_ANALYSES)
        self.combo_comparison_analysis.currentIndexChanged.connect(
            self.comparison_analysis)
        form.addRow("Type", self.combo_comparison_analysis)
        form.addRow(self.label_comparison_description)
        form.addRow(self.label_comparison_parameter, self.combo_comparison)
        self.check_comparison_data = QtWidgets.QCheckBox("Show data points")
        form.addRow(self.check_comparison_data)
        self.check_comparison_statistic = QtWidgets.QCheckBox(
            "Statistics (t-test, Cohen's d)")
        self.check_comparison_statistic.setChecked(True)
        form.addRow(self.check_comparison_statistic)
        self.check_comparison_export = QtWidgets.QCheckBox(
            "Save table and figures to the results folder")
        form.addRow(self.check_comparison_export)
        layout.addWidget(box)

        self.button_comparison_process = primary_button("Run comparison")
        self.button_comparison_process.clicked.connect(self.comparison_process)
        layout.addWidget(self.button_comparison_process)
        layout.addStretch()
        return page

    def _build_menu(self):
        menu = self.menuBar().addMenu("&File")
        action = menu.addAction("Add dataset…", self.load_psm_file)
        action.setShortcut(QtGui.QKeySequence.Open)
        menu.addAction("Open results folder", self.open_results_folder)
        menu.addAction("Export PSM table…", self.export_data)
        menu.addSeparator()
        action = menu.addAction("Quit", self.close)
        action.setShortcut(QtGui.QKeySequence.Quit)

        menu = self.menuBar().addMenu("&View")
        menu.addAction("Close all results", self.close_all_results)
        menu.addAction("Clear log", lambda: self.log.clear())

        menu = self.menuBar().addMenu("&Help")
        menu.addAction("About", self.show_about)

    # ------------------------------------------------------------------
    # State
    # ------------------------------------------------------------------
    def _update_state(self):
        idle = not self._busy
        ready = idle and bool(self.data_sets)
        self.button_add.setEnabled(idle)
        for button in (self.button_remove, self.button_assign,
                       self.button_selection_process,
                       self.button_comparison_process):
            button.setEnabled(ready)
        self._update_description(self.combo_selection_analysis,
                                 registry.SINGLE_ANALYSES,
                                 self.label_selection_description)
        self._update_description(self.combo_comparison_analysis,
                                 registry.COMPARISON_ANALYSES,
                                 self.label_comparison_description)

    @staticmethod
    def _update_description(combo, analyses, label):
        name = combo.currentText()
        try:
            label.setText(registry.find(analyses, name).description)
        except KeyError:
            label.setText("")

    def _set_busy(self, busy, message=""):
        self._busy = busy
        self.progress.setVisible(busy)
        if busy:
            QtWidgets.QApplication.setOverrideCursor(Qt.BusyCursor)
        else:
            QtWidgets.QApplication.restoreOverrideCursor()
        self.statusBar().showMessage(message or ("Working…" if busy else "Ready"))
        self._update_state()

    def _start(self, message, function, on_finished, *args):
        if self._busy:
            return
        self._set_busy(True, message)
        worker = Worker(function, *args)

        def finished(result):
            self._set_busy(False)
            try:
                on_finished(result)
            except Exception as error:
                self._show_error(str(error), traceback.format_exc())

        def failed(message_text, details):
            self._set_busy(False, "Failed")
            self._show_error(message_text, details)

        worker.signals.finished.connect(finished)
        worker.signals.failed.connect(failed)
        self._current_worker = worker  # keep the signals alive
        self.thread_pool.start(worker)

    def _show_error(self, text, details=""):
        print("ERROR:", text)
        if details:
            print(details)
        box = QtWidgets.QMessageBox(self)
        box.setIcon(QtWidgets.QMessageBox.Warning)
        box.setWindowTitle(Settings.app_name)
        box.setText(text)
        if details:
            box.setDetailedText(details)
        box.open()

    def _append_log(self, text):
        self.log.moveCursor(QtGui.QTextCursor.End)
        self.log.insertPlainText(text)
        self.log.ensureCursorVisible()

    # ------------------------------------------------------------------
    # Files
    # ------------------------------------------------------------------
    def _last_dir(self):
        return self.settings.value("last_dir", "")

    def _remember_dir(self, path):
        self.settings.setValue("last_dir", os.path.dirname(path))

    @property
    def psm_file_name(self):
        return self.edit_psm.text().strip()

    @property
    def fasta_file_name(self):
        return self.edit_fasta.text().strip()

    def set_psm_file(self, file_name):
        files = InputFormats.split_files(file_name)
        if not files:
            return
        self.edit_psm.setText("; ".join(files))
        try:
            path_name = os.path.commonpath(
                [os.path.dirname(os.path.abspath(f)) for f in files])
        except ValueError:  # different drives
            path_name = os.path.dirname(files[0])
        name = InputFormats.suggest_dataset_name(files)
        unique, i = name, 2
        while unique in self.data_sets:
            unique, i = "{} ({})".format(name, i), i + 1
        self.edit_name.setText(unique)
        if not self.edit_save_path.text().strip():
            self.edit_save_path.setText(path_name + Settings.save_path)

    def load_psm_file(self):
        self.steps.setCurrentIndex(0)
        file_names, _ = QtWidgets.QFileDialog.getOpenFileNames(
            self, Settings.psm_file_open_dialog, self._last_dir(),
            Settings.psm_file_filter)
        if file_names:
            self._remember_dir(file_names[0])
            self.set_psm_file(file_names)

    def load_psm_folder(self):
        self.steps.setCurrentIndex(0)
        folder = QtWidgets.QFileDialog.getExistingDirectory(
            self, "Folder with result files", self._last_dir())
        if not folder:
            return
        self.settings.setValue("last_dir", folder)
        QtWidgets.QApplication.setOverrideCursor(Qt.WaitCursor)
        try:
            files = InputFormats.find_result_files(folder)
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        if not files:
            self._show_error("No result files (e.g. *_toppic_prsm_single.tsv, "
                             "psm.tsv, results.sage.tsv, msms.txt) found in "
                             "{}.".format(folder))
            return
        dialog = FileSelectionDialog(folder, files, self)
        if dialog.exec_() == QtWidgets.QDialog.Accepted and dialog.selected():
            self.set_psm_file(dialog.selected())

    def load_fasta_file(self):
        file_name, _ = QtWidgets.QFileDialog.getOpenFileName(
            self, Settings.fasta_file_open_dialog, self._last_dir(),
            Settings.fasta_file_filter)
        if file_name:
            self._remember_dir(file_name)
            self.edit_fasta.setText(file_name)

    def load_save_path(self):
        folder = QtWidgets.QFileDialog.getExistingDirectory(
            self, "Select folder for results",
            self.edit_save_path.text() or self._last_dir())
        if folder:
            self.edit_save_path.setText(folder)

    def dragEnterEvent(self, event):
        if event.mimeData().hasUrls():
            event.acceptProposedAction()

    def dropEvent(self, event):
        result_files = []
        for url in event.mimeData().urls():
            path = url.toLocalFile()
            if not os.path.isfile(path):
                continue
            if path.lower().endswith(FASTA_EXTENSIONS):
                self.edit_fasta.setText(path)
            else:
                result_files.append(path)
        if result_files:
            self.set_psm_file(result_files)
        self.steps.setCurrentIndex(0)

    def _update_format_hint(self):
        name = self.combo_format.currentText()
        if name == InputFormats.AUTO:
            text = ("The format is recognized from the column names. Unknown "
                    "tables: the columns can be assigned manually.")
        else:
            text = InputFormats.find_format(name).description
        self.label_format.setText(text)

    def _ask_column_mapping(self, file_name):
        """Column mapping dialog for generic tables; None if cancelled."""
        preview = InputFormats.read_table(file_name, nrows=20)
        dialog = ColumnMappingDialog(file_name, preview, self)
        if dialog.exec_() != QtWidgets.QDialog.Accepted:
            return None
        return dialog.mapping()

    def open_results_folder(self):
        dataset = self._current_dataset()
        folder = dataset.createGraphs.path if dataset else \
            self.edit_save_path.text().strip()
        if folder:
            os.makedirs(folder, exist_ok=True)
            QtGui.QDesktopServices.openUrl(QtCore.QUrl.fromLocalFile(
                os.path.abspath(folder)))

    def export_data(self):
        dataset = self._current_dataset()
        if dataset is None:
            self._show_error("Please add a dataset first.")
            return
        file_name, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, Settings.export_file_open_dialog,
            os.path.join(dataset.createGraphs.path,
                         safe_file_name(dataset.ReadPSMs.dataset_name) + ".csv"),
            Settings.export_file_filter)
        if file_name:
            dataset.ReadPSMs.psms_df.to_csv(file_name, index=False)
            print("PSM table saved:", file_name)

    # ------------------------------------------------------------------
    # Datasets
    # ------------------------------------------------------------------
    def add_dataset(self):
        psm_files = InputFormats.split_files(self.psm_file_name)
        fasta_file = self.fasta_file_name
        dataset_name = self.edit_name.text().strip()
        missing_files = [f for f in psm_files if not os.path.isfile(f)]
        if not psm_files or missing_files:
            self._show_error("Please select an existing PSM file."
                             + ("\nNot found: " + ", ".join(missing_files)
                                if missing_files else ""))
            return
        save_path = self.edit_save_path.text().strip() or \
            os.path.join(os.path.dirname(psm_files[0]), "Results")
        if fasta_file and not os.path.isfile(fasta_file):
            self._show_error("The fasta file does not exist.")
            return
        if not dataset_name:
            self._show_error("Please enter a name for the dataset.")
            return
        if dataset_name in self.data_sets:
            self._show_error("A dataset named '{}' already exists."
                             .format(dataset_name))
            return

        input_format = self.combo_format.currentText()
        mapping = None
        try:
            ask_columns = InputFormats.needs_mapping(psm_files, input_format)
        except Exception as error:
            self._show_error("Could not read {}:\n{}".format(psm_files[0], error))
            return
        if ask_columns:
            mapping = self._ask_column_mapping(psm_files[0])
            if mapping is None:
                return
            input_format = InputFormats.GENERIC

        def load():
            analyzer = PDAnalyzer(file_name=psm_files, fasta_file=fasta_file,
                                  save_path=save_path,
                                  dataset_name=dataset_name,
                                  input_format=input_format,
                                  column_mapping=mapping, export=False)
            if analyzer.ReadPSMs.psms_df.empty:
                raise ValueError("No identifications found in the file(s).")
            return analyzer

        label = os.path.basename(psm_files[0]) + \
            (" (+{} files)".format(len(psm_files) - 1) if len(psm_files) > 1 else "")
        self._start("Loading {}…".format(label), load, self._dataset_loaded)

    def _dataset_loaded(self, analyzer):
        name = analyzer.ReadPSMs.dataset_name
        self.data_sets[name] = analyzer
        df = analyzer.ReadPSMs.psms_df
        files = analyzer.ReadPSMs.give_file_name_list(df)
        item = QtWidgets.QListWidgetItem("{}\n{:,} PSMs · {} runs · {}{}".format(
            name, len(df), len(files), analyzer.ReadPSMs.input_format,
            "" if analyzer.fasta_file_name else " · no fasta"))
        item.setData(Qt.UserRole, name)
        item.setToolTip("\n".join(analyzer.ReadPSMs.file_names))
        self.list_datasets.addItem(item)
        for combo in (self.combo_selection_dataset, self.combo_comparison_1,
                      self.combo_comparison_2):
            combo.addItem(name)
        if self.combo_comparison_2.count() > 1 and \
                self.combo_comparison_2.currentIndex() == 0:
            self.combo_comparison_2.setCurrentIndex(self.combo_comparison_2.count() - 1)
        self._add_assignment_rows(name, files)
        self.selection_analysis()   # also refreshes the filters
        self.comparison_analysis()
        self.edit_psm.clear()
        self.edit_name.clear()
        print("Dataset '{}' loaded ({}): {} PSMs, {} sequences, {} runs."
              .format(name, analyzer.ReadPSMs.input_format, len(df),
                      df[analyzer.ReadPSMs.sequence].nunique(), len(files)))
        self.statusBar().showMessage("Dataset '{}' loaded".format(name), 5000)
        self.steps.setCurrentIndex(1)
        self._update_state()

    def remove_dataset(self):
        item = self.list_datasets.currentItem()
        if item is None:
            return
        name = item.data(Qt.UserRole)
        self.data_sets.pop(name, None)
        self.list_datasets.takeItem(self.list_datasets.row(item))
        for combo in (self.combo_selection_dataset, self.combo_comparison_1,
                      self.combo_comparison_2):
            index = combo.findText(name)
            if index >= 0:
                combo.removeItem(index)
        for row in reversed(range(self.table_file_names.rowCount())):
            if self.table_file_names.item(row, COL_DATASET).text() == name:
                self.table_file_names.removeRow(row)
        self._refresh_filters()
        self._update_state()

    def _current_dataset(self):
        return self.data_sets.get(self.combo_selection_dataset.currentText())

    # ------------------------------------------------------------------
    # Fraction assignment
    # ------------------------------------------------------------------
    @staticmethod
    def _item(text, editable=True):
        item = QtWidgets.QTableWidgetItem(text)
        if not editable:
            item.setFlags(item.flags() & ~Qt.ItemIsEditable)
            item.setForeground(QtGui.QBrush(QtGui.QColor("#4d5864")))
        return item

    def _add_assignment_rows(self, dataset_name, file_names):
        table = self.table_file_names
        for file_name in file_names:
            row = table.rowCount()
            table.insertRow(row)
            table.setItem(row, COL_DATASET, self._item(dataset_name, False))
            raw = self._item(file_name, False)
            raw.setToolTip(file_name)
            table.setItem(row, COL_RAW, raw)
            table.setItem(row, COL_FRACTION, self._item(file_name))
            table.setItem(row, COL_REPLICATE, self._item(""))
            table.setItem(row, COL_CONDITION, self._item(""))
        table.resizeColumnsToContents()
        table.setColumnWidth(COL_DATASET, min(table.columnWidth(COL_DATASET), 90))
        table.setColumnWidth(COL_RAW, 150)
        table.setColumnWidth(COL_FRACTION, 82)
        table.setColumnWidth(COL_REPLICATE, 90)

    def _read_table(self):
        table = self.table_file_names
        rows = []
        for row in range(table.rowCount()):
            rows.append([table.item(row, col).text().strip()
                         if table.item(row, col) else ""
                         for col in range(table.columnCount())])
        return rows

    def number_fractions(self):
        table = self.table_file_names
        counters = {}
        for row in range(table.rowCount()):
            dataset = table.item(row, COL_DATASET).text()
            counters[dataset] = counters.get(dataset, 0) + 1
            table.item(row, COL_FRACTION).setText(str(counters[dataset]))

    def _set_replicates_and_conditions(self):
        """Write the assignment table into the datasets."""
        def clean(value):
            return None if value.lower() in ("", "none") else value
        per_dataset = {}
        for dataset_name, raw_file, name, replicate, condition in self._read_table():
            names, replicates, conditions = per_dataset.setdefault(
                dataset_name, ({}, {}, {}))
            names[raw_file] = name or raw_file
            replicates[raw_file] = clean(replicate)
            conditions[raw_file] = clean(condition)
        for dataset_name, assignment in per_dataset.items():
            if dataset_name in self.data_sets:
                self.data_sets[dataset_name].ReadPSMs.set_assignment(*assignment)
        self._refresh_filters()

    def assign_replicate_conditions(self):
        self._set_replicates_and_conditions()
        print("Fraction assignment applied.")
        self.statusBar().showMessage("Fraction assignment applied", 5000)
        self.steps.setCurrentIndex(2)

    def delete_all_replicate(self):
        table = self.table_file_names
        for row in range(table.rowCount()):
            table.item(row, COL_FRACTION).setText(table.item(row, COL_RAW).text())
            table.item(row, COL_REPLICATE).setText("")
            table.item(row, COL_CONDITION).setText("")
        self._set_replicates_and_conditions()

    def save_assignment(self):
        file_name, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, "Save assignment", self._last_dir(), Settings.export_file_filter)
        if file_name:
            pd.DataFrame(self._read_table(), columns=ASSIGNMENT_COLUMNS) \
                .to_csv(file_name, index=False)
            print("Assignment saved:", file_name)

    def load_assignment(self):
        file_name, _ = QtWidgets.QFileDialog.getOpenFileName(
            self, "Load assignment", self._last_dir(),
            "Tables (*.csv *.tsv *.txt);; All Files (*)")
        if not file_name:
            return
        try:
            matched, total = self.apply_assignment_file(file_name)
        except Exception as error:
            self._show_error("Could not read the assignment:\n{}".format(error))
            return
        print("Assignment loaded: {} of {} raw files matched.".format(
            matched, total))

    def apply_assignment_file(self, file_name):
        """Fill the assignment table from a table with the columns raw
        file/run, fraction, replicate, condition (and optionally dataset);
        column names are recognized without case, e.g. the file saved with
        'Save…' or a run table like 'run, fraction, replicate, condition'."""
        df = InputFormats.read_table(file_name).astype(str)
        df = df.replace({"nan": "", "None": ""})
        columns = list(df.columns)
        run_column = InputFormats.find_column(
            columns, ["Raw file"] + InputFormats.SYNONYMS[InputFormats.FILE])
        if run_column is None:
            raise ValueError("No column for the raw file / run found.")
        fields = {header: InputFormats.find_column(columns, names) for
                  header, names in (("Fraction", ["Fraction", "fr", "frac"]),
                                    ("Replicate", ["Replicate", "rep"]),
                                    ("Condition", ["Condition", "group",
                                                   "separation"]))}
        dataset_column = InputFormats.find_column(columns, ["Dataset"])
        lookup, lookup_raw = {}, {}
        for _, entry in df.iterrows():
            run = InputFormats.run_name(entry[run_column])
            lookup_raw[run] = entry
            if dataset_column:
                lookup[(entry[dataset_column], run)] = entry
        table, matched = self.table_file_names, 0
        for row in range(table.rowCount()):
            key = (table.item(row, COL_DATASET).text(),
                   table.item(row, COL_RAW).text())
            entry = lookup.get(key, lookup_raw.get(key[1]))
            if entry is None:
                continue
            matched += 1
            for column, header in ((COL_FRACTION, "Fraction"),
                                   (COL_REPLICATE, "Replicate"),
                                   (COL_CONDITION, "Condition")):
                if fields[header]:
                    table.item(row, column).setText(
                        str(entry[fields[header]]).strip())
        return matched, table.rowCount()

    def _refresh_filters(self):
        dataset = self._current_dataset()
        for combo, column in ((self.combo_selection_condition, "condition"),
                              (self.combo_selection_replicate, "replicate")):
            current = combo.currentText()
            combo.clear()
            combo.addItem(ALL)
            if dataset is not None:
                values = dataset.ReadPSMs.psms_df[column].dropna().unique()
                combo.addItems(sorted(map(str, values),
                                      key=MyTools.natural_sort_key))
            index = combo.findText(current)
            combo.setCurrentIndex(max(index, 0))
            combo.setEnabled(combo.count() > 1)

    # ------------------------------------------------------------------
    # Parameters
    # ------------------------------------------------------------------
    @staticmethod
    def _feature_options(dataset):
        features = [c for c in dataset.ReadPSMs.give_all_digit_columns()
                    if not c.endswith(" ID") and c != "File ID"]
        return features + [Settings.gravy, Settings.pi]

    @staticmethod
    def _peptide_options(dataset):
        sequences = dataset.ReadPSMs.psms_df[dataset.ReadPSMs.sequence]
        return [str(p) for p in sequences.value_counts().index]

    def _fill_parameter(self, analyses, analysis_combo, dataset, label, combo):
        try:
            analysis = registry.find(analyses, analysis_combo.currentText())
        except KeyError:
            return
        kind = analysis.parameter
        label.setVisible(kind is not None)
        combo.setVisible(kind is not None)
        if kind is None or dataset is None:
            combo.clear()
            combo.setProperty("kind", None)
            return
        label.setText("Property" if kind == registry.FEATURE else "Sequence")
        if combo.property("kind") == kind and combo.count() and \
                combo.property("dataset") == dataset.ReadPSMs.dataset_name:
            return
        previous = combo.currentText()
        if kind == registry.FEATURE:
            items = self._feature_options(dataset)
            default = dataset.ReadPSMs.mass
        else:
            items = self._peptide_options(dataset)
            default = items[0] if items else ""
        combo.blockSignals(True)
        combo.clear()
        combo.addItems(items)
        combo.setProperty("kind", kind)
        combo.setProperty("dataset", dataset.ReadPSMs.dataset_name)
        index = combo.findText(previous if previous in items else default)
        combo.setCurrentIndex(max(index, 0))
        combo.blockSignals(False)

    def selection_analysis(self):
        dataset = self._current_dataset()
        self._fill_parameter(registry.SINGLE_ANALYSES,
                             self.combo_selection_analysis, dataset,
                             self.label_selection_parameter, self.combo_analysis)
        analysis = registry.find(registry.SINGLE_ANALYSES,
                                 self.combo_selection_analysis.currentText())
        self.check_show_data.setVisible("show_data" in analysis.options)
        self._refresh_filters()
        self._update_state()

    def comparison_analysis(self):
        dataset = self.data_sets.get(self.combo_comparison_1.currentText())
        self._fill_parameter(registry.COMPARISON_ANALYSES,
                             self.combo_comparison_analysis, dataset,
                             self.label_comparison_parameter,
                             self.combo_comparison)
        analysis = registry.find(registry.COMPARISON_ANALYSES,
                                 self.combo_comparison_analysis.currentText())
        self.check_comparison_data.setVisible("show_data" in analysis.options)
        self.check_comparison_statistic.setVisible("statistics" in analysis.options)
        self._update_state()

    # ------------------------------------------------------------------
    # Running analyses
    # ------------------------------------------------------------------
    def _parameter(self, analysis, combo):
        if analysis.parameter is None:
            return None
        value = combo.currentText().strip()
        if not value:
            raise ValueError("Please choose a {}.".format(analysis.parameter))
        if combo.findText(value) < 0:
            raise ValueError("'{}' is not a valid {}.".format(
                value, analysis.parameter))
        return value

    def process_selection(self):
        dataset = self._current_dataset()
        if dataset is None:
            self._show_error("Please add a dataset first.")
            return
        analysis = registry.find(registry.SINGLE_ANALYSES,
                                 self.combo_selection_analysis.currentText())
        condition = self.combo_selection_condition.currentText()
        replicate = self.combo_selection_replicate.currentText()
        psms_df = filter_psms(dataset.ReadPSMs.psms_df, condition, replicate)
        if psms_df.empty:
            self._show_error("No PSMs left for this condition/replicate.")
            return
        try:
            parameter = self._parameter(analysis, self.combo_analysis)
        except ValueError as error:
            self._show_error(str(error))
            return
        options = {"show_data": self.check_show_data.isChecked()}
        filters = [f for f in (condition, replicate) if f and f != ALL]
        subtitle = " · ".join([dataset.ReadPSMs.dataset_name] + filters +
                              ([parameter] if parameter else []))
        export = self.check_export.isChecked()
        print("\n> {} ({})".format(analysis.name, subtitle))
        self._start("Running {}…".format(analysis.name), capture_figures,
                    lambda res: self._show_result(analysis.name, subtitle, res,
                                                  dataset.createGraphs.path,
                                                  export),
                    registry.run_single, analysis.name, dataset, psms_df,
                    parameter, options)

    def comparison_process(self):
        name_1 = self.combo_comparison_1.currentText()
        name_2 = self.combo_comparison_2.currentText()
        if name_1 not in self.data_sets or name_2 not in self.data_sets:
            self._show_error("Please add datasets first.")
            return
        analysis = registry.find(registry.COMPARISON_ANALYSES,
                                 self.combo_comparison_analysis.currentText())
        if name_1 == name_2 and \
                analysis.name != Settings.all_feature_distribution_all_datasets:
            answer = QtWidgets.QMessageBox.question(
                self, Settings.app_name,
                "Dataset 1 and dataset 2 are the same. Continue anyway?")
            if answer != QtWidgets.QMessageBox.Yes:
                return
        try:
            parameter = self._parameter(analysis, self.combo_comparison)
        except ValueError as error:
            self._show_error(str(error))
            return
        dataset_1, dataset_2 = self.data_sets[name_1], self.data_sets[name_2]
        options = {"show_data": self.check_comparison_data.isChecked(),
                   "statistics": self.check_comparison_statistic.isChecked()}
        compare_data = CompareData(dataset_1.createGraphs.path)
        compare_data.createGraphs.export_enabled = False
        if analysis.name == Settings.all_feature_distribution_all_datasets:
            subtitle = ", ".join(self.data_sets)
        else:
            subtitle = "{} vs. {}".format(name_1, name_2)
        if parameter:
            subtitle += " · " + parameter
        export = self.check_comparison_export.isChecked()
        print("\n> {} ({})".format(analysis.name, subtitle))
        self._start("Running {}…".format(analysis.name), capture_figures,
                    lambda res: self._show_result(analysis.name, subtitle, res,
                                                  dataset_1.createGraphs.path,
                                                  export),
                    registry.run_comparison, analysis.name, compare_data,
                    dataset_1, dataset_2, list(self.data_sets.values()),
                    parameter, options)

    def _show_result(self, title, subtitle, result, save_path, export=False):
        table, figures = result
        if not figures and table is None:
            print("Nothing to show.")
            return
        view = ResultView(title, subtitle, figures, table, save_path)
        if self.results.count() == 1 and \
                isinstance(self.results.widget(0), WelcomePage):
            self.results.removeTab(0)
        short = title if len(title) <= 28 else title[:26] + "…"
        index = self.results.addTab(view, short)
        self.results.setTabToolTip(index, subtitle)
        self.results.setCurrentIndex(index)
        if export:
            for path in view.write_files(save_path):
                print("Saved:", path)
        self.statusBar().showMessage("{} finished".format(title), 5000)

    def _close_result(self, index):
        widget = self.results.widget(index)
        self.results.removeTab(index)
        if isinstance(widget, ResultView):
            for figure in widget.figures:
                figure.clear()
        widget.deleteLater()
        if self.results.count() == 0:
            self.results.addTab(WelcomePage(), "Start")

    def close_all_results(self):
        for index in reversed(range(self.results.count())):
            if isinstance(self.results.widget(index), ResultView):
                self._close_result(index)

    # ------------------------------------------------------------------
    # Misc
    # ------------------------------------------------------------------
    def show_about(self):
        QtWidgets.QMessageBox.about(
            self, "About " + Settings.app_name,
            "<h3>{}</h3><p>Version {} ({})</p>"
            "<p>Analysis and comparison of fractionated bottom-up and "
            "top-down proteomics datasets (Proteome Discoverer, FragPipe/MSFragger, "
            "MaxQuant, Sage, TopPIC or any PSM table)."
            "</p><p>by {}<br>Contact: <a href='mailto:{c}'>{c}</a></p>"
            "<p>Orthogonality according to Gilar et al., Anal. Chem. 2005, "
            "77, 6426–6434.</p>".format(
                Settings.app_name, Settings.version, Settings.date,
                Settings.author, c=Settings.contact))

    def closeEvent(self, event):
        if sys.stdout is getattr(self, "log_stream", None):
            sys.stdout = sys.__stdout__
        super().closeEvent(event)


def apply_style(app):
    """Fusion style with a fixed light palette, independent of the Windows
    theme (dark mode would otherwise give white text on white fields)."""
    app.setStyle("Fusion")
    palette = QtGui.QPalette()
    colors = {
        QtGui.QPalette.Window: "#eef1f5",
        QtGui.QPalette.WindowText: "#1d2733",
        QtGui.QPalette.Base: "#ffffff",
        QtGui.QPalette.AlternateBase: "#f7f9fb",
        QtGui.QPalette.Text: "#1d2733",
        QtGui.QPalette.Button: "#ffffff",
        QtGui.QPalette.ButtonText: "#1d2733",
        QtGui.QPalette.Highlight: "#d6e2ee",
        QtGui.QPalette.HighlightedText: "#1d2733",
        QtGui.QPalette.ToolTipBase: "#ffffff",
        QtGui.QPalette.ToolTipText: "#1d2733",
        QtGui.QPalette.PlaceholderText: "#9aa3ad",
        QtGui.QPalette.Link: ACCENT,
    }
    for role, color in colors.items():
        palette.setColor(role, QtGui.QColor(color))
    for role in (QtGui.QPalette.Text, QtGui.QPalette.WindowText,
                 QtGui.QPalette.ButtonText):
        palette.setColor(QtGui.QPalette.Disabled, role, QtGui.QColor("#9aa3ad"))
    app.setPalette(palette)
    app.setStyleSheet(STYLESHEET)


def main():
    QtWidgets.QApplication.setAttribute(Qt.AA_EnableHighDpiScaling, True)
    QtWidgets.QApplication.setAttribute(Qt.AA_UseHighDpiPixmaps, True)
    app = QtWidgets.QApplication(sys.argv)
    app.setApplicationName(Settings.app_name)
    apply_style(app)
    window = Ui()
    window.show()
    return app.exec_()


if __name__ == "__main__":
    sys.exit(main())
