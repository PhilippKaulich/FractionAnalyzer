# -*- coding: utf-8 -*-
"""
Reading of PSM / PrSM tables of different search engines.

Every table is converted to the same internal columns (the column names of
Proteome Discoverer are used internally), all other columns are kept and can
be used as features (e.g. Hyperscore, Expectation, PEP, Intensity ...).

Supported (auto-detected from the column names):
    - Proteome Discoverer   PSM / PrSM export (.txt)
    - FragPipe              psm.tsv (MSFragger + Philosopher)
    - MSFragger             <raw file>.tsv (standalone MSFragger output)
    - MaxQuant              msms.txt / evidence.txt
    - Sage                  results.sage.tsv
    - TopPIC (top-down)     *_prsm_single.tsv / *_prsm.tsv /
                            *_proteoform_single.tsv
    - Generic               any table (tsv/csv) - columns recognized by name
                            or assigned by the user (column mapping)
Several files can be combined into one dataset (e.g. one file per fraction).

Reading a file = read_table -> format specific `convert` (filters hits and
fills the internal columns) -> common steps in load_psm_table (retention time
in minutes, unique run names, clean-up).
"""

import glob
import os
import re
from dataclasses import dataclass
from typing import Callable, Dict, List, Optional

import numpy as np
import pandas as pd

from MyTools import MyTools

PROTON = 1.007276
MAX_Q_VALUE = 0.01          # FDR threshold for tables that contain decoys
SECONDS_ABOVE = 300         # 'auto' RT unit: larger values are seconds
DECOY_PREFIXES = ("decoy_", "rev_", "xxx_", "##")

# internal (canonical) columns
FILE = "Spectrum File"
SEQUENCE = "Annotated Sequence"
PROTEIN = "Master Protein Accessions"
RT = "RT [min]"
CHARGE = "Charge"
MASS = "MH+ [Da]"
MZ = "m/z [Da]"
DELTA_PPM = "DeltaM [ppm]"
MISSED_CLEAVAGES = "# Missed Cleavages"

# fields offered in the column mapping (internal name, label, required);
# without a run column every file is one run
MAPPING_FIELDS = [
    (FILE, "Raw file / run", False),
    (SEQUENCE, "Peptide / proteoform sequence", True),
    (PROTEIN, "Protein accession", False),
    (RT, "Retention time", False),
    (CHARGE, "Charge", False),
]

# column names that are recognized for the generic format (compared without
# case, spaces and special characters)
SYNONYMS = {
    FILE: ["spectrum file", "raw file", "rawfile", "filename", "file name",
           "file", "run", "source file", "ms run", "raw"],
    SEQUENCE: ["annotated sequence", "peptide", "sequence", "peptide sequence",
               "stripped peptide", "stripped sequence", "pep sequence",
               "base sequence", "proteoform", "proteoform sequence",
               "modified sequence", "modified peptide"],
    PROTEIN: ["master protein accessions", "protein id", "protein accessions",
              "leading razor protein", "proteins", "protein", "accession",
              "protein accession", "protein group", "protein ids"],
    RT: ["rt [min]", "retention time", "rt", "retention", "rt (min)",
         "retention time [min]", "scan start time"],
    CHARGE: ["charge", "z", "precursor charge", "charge state"],
}

# file names that do not tell the run (the folder does)
GENERIC_FILE_NAMES = ("psm", "msms", "evidence", "results.sage", "results",
                      "r", "prsm", "proteoform", "peptide")
RAW_EXTENSIONS = (".raw", ".mzml", ".mzxml", ".mgf", ".d", ".wiff",
                  ".pep.xml", ".pepxml", ".msalign", ".tsv", ".txt", ".csv")
RUN_SUFFIXES = ("_ms2_toppic_prsm_single", "_ms2_toppic_prsm",
                "_ms2_toppic_proteoform_single", "_ms2_toppic_proteoform",
                "_ms2")


# --------------------------------------------------------------------------
# Small helpers
# --------------------------------------------------------------------------
def _key(text):
    return re.sub(r"[^a-z0-9]", "", str(text).lower())


def find_column(columns, candidates):
    """First column of `columns` that matches one of the candidate names."""
    lookup = {_key(c): c for c in columns}
    for candidate in candidates:
        if _key(candidate) in lookup:
            return lookup[_key(candidate)]
    return None


def guess_mapping(columns):
    """{internal field: column of the table} for all recognized fields."""
    mapping = {}
    for field, candidates in SYNONYMS.items():
        column = find_column(columns, candidates)
        if column is not None and column not in mapping.values():
            mapping[field] = column
    if RT not in mapping:  # e.g. 'RT (sec)', 'Retention time [s]'
        for column in columns:
            if re.match(r"^\s*(rt|retention[ _]?time)\b", str(column).lower()) \
                    and column not in mapping.values():
                mapping[RT] = column
                break
    return mapping


def accessions(text):
    """'sp|P12345|NAME_HUMAN desc;tr|Q1|X' -> 'P12345; Q1'"""
    if not isinstance(text, str) or not text.strip():
        return ""
    result = []
    for entry in re.split(r"[;,]", text):
        entry = entry.strip().split(" ")[0]
        if not entry:
            continue
        parts = entry.split("|")
        result.append(parts[1] if len(parts) >= 3 else entry)
    return "; ".join(dict.fromkeys(result))


def plain_sequence(text):
    """Amino acid sequence without modifications and flanking residues:
    '[K].PEPtIDEK.[R]' (Proteome Discoverer)   -> 'PEPTIDEK'
    'M.(A)[Acetyl]TVSK.L' (TopPIC)            -> 'ATVSK'
    'C[+57.0215]PEPTIDE' (Sage), '_M(ox)PEK_' -> 'CPEPTIDE', 'MPEK'
    Parentheses around upper case residues (TopPIC) are kept."""
    # 'n[42]' / 'c[17]' = terminal modifications (FragPipe)
    text = re.sub(r"[nc]?\[[^\]]*\]|\{[^}]*\}", "", str(text))
    text = re.sub(r"\((?![A-Z]+\))[^()]*\)", "", text)
    parts = text.split(".")
    if len(parts) == 3:
        text = parts[1]
    return re.sub(r"[^A-Za-z]", "", text).upper()


def to_number(series):
    """Numbers, also with decimal comma; everything else becomes NaN."""
    return pd.to_numeric(series.astype(str).str.replace(",", ".", regex=False),
                         errors="coerce")


def _map_unique(series, function):
    """series.map(function), but `function` runs once per distinct value
    (accessions, runs and sequences repeat a lot)."""
    values = series.unique()
    return series.map(dict(zip(values, map(function, values))))


def run_name(path_or_name):
    """'C:\\data\\run_07.raw' -> 'run_07', 'run_07_ms2.msalign' -> 'run_07'"""
    base = os.path.basename(str(path_or_name).replace("\\", "/"))
    for extension in RAW_EXTENSIONS:
        if base.lower().endswith(extension):
            base = base[:-len(extension)]
            break
    for suffix in RUN_SUFFIXES:
        if base.endswith(suffix):
            return base[:-len(suffix)]
    return base


def file_label(path):
    """Run-like name of a result file; for generic file names (psm.tsv,
    r_ms2_toppic_prsm_single.tsv ...) the name of the folder."""
    name = run_name(path)
    if name.lower() in GENERIC_FILE_NAMES:
        return run_name(os.path.dirname(os.path.abspath(path))) or name
    return name


def _uninformative(run):
    """Run names that cannot tell fractions apart ('r', 8.3 short names)."""
    run = str(run)
    return len(run) <= 2 or "~" in run or run.lower() in GENERIC_FILE_NAMES


# --------------------------------------------------------------------------
# Format specific conversions: filter the hits, fill the internal columns
# --------------------------------------------------------------------------
def _filter_hits(df, decoy_column=None, flag_columns=(), q_column=None,
                 rank_column=None, label_column=None):
    """Keep only target hits: no decoy accessions (DECOY_, rev_ ...), no rows
    flagged in `flag_columns` ('+', 'true'), label == 1 (Sage),
    q <= MAX_Q_VALUE and rank 1 - every criterion only if the column exists."""
    keep = pd.Series(True, index=df.index)
    if decoy_column in df.columns:
        accession = df[decoy_column].astype(str).str.strip().str.lower()
        keep &= ~accession.str.startswith(DECOY_PREFIXES)
    for column in flag_columns:
        if column in df.columns:
            flag = df[column].astype(str).str.strip().str.lower()
            keep &= ~flag.isin(["+", "true", "1"])
    if label_column in df.columns:
        keep &= to_number(df[label_column]) == 1
    if q_column in df.columns:
        keep &= to_number(df[q_column]) <= MAX_Q_VALUE
    if rank_column in df.columns:
        keep &= to_number(df[rank_column]) == 1
    return df[keep]


def _copy_columns(df, columns):
    """{internal column: [candidate source columns]} -> copied if found."""
    for field, candidates in columns.items():
        source = find_column(df.columns, candidates)
        if source is not None:
            df[field] = df[source]
    return df


def _add_precursor(df, neutral_mass, charge=None, theoretical_mass=None):
    """MH+, m/z and mass error (ppm) from neutral masses (column names)."""
    if neutral_mass not in df.columns:
        return df
    mass = to_number(df[neutral_mass])
    df[MASS] = mass + PROTON
    if charge in df.columns:
        z = to_number(df[charge])
        df[MZ] = (mass + z * PROTON) / z
    if theoretical_mass in df.columns:
        theoretical = to_number(df[theoretical_mass])
        df[DELTA_PPM] = (mass - theoretical) / theoretical * 1e6
    return df


def _proteome_discoverer(df, path):
    if PROTEIN not in df.columns:   # e.g. PrSM exports of top-down searches
        protein = find_column(df.columns, ["Protein Accessions", "Accession",
                                           "Protein Accession"])
        df[PROTEIN] = _map_unique(df[protein], accessions) if protein else ""
    return df


def _toppic(df, path):
    """TopPIC PrSM / proteoform table. The proteoform string (with
    modifications) identifies a proteoform. Decoys are removed and, if the
    table contains q-values (TARGET+DECOY search), PrSMs are filtered."""
    df = _filter_hits(df, decoy_column="Protein accession",
                      q_column=find_column(df.columns, [
                          "Spectrum-level Q-value", "Spectrum-level Q value"]))
    df[FILE] = _map_unique(df["Data file name"], run_name)
    df[SEQUENCE] = df["Proteoform"].astype(str)
    df[PROTEIN] = _map_unique(df["Protein accession"], accessions)
    _copy_columns(df, {RT: ["Retention time"]})
    mass = find_column(df.columns, ["Adjusted precursor mass", "Precursor mass"])
    return _add_precursor(df, mass, "Charge", "Proteoform mass")


def _fragpipe(df, path):
    df = _filter_hits(df, decoy_column="Protein",
                      flag_columns=("Is Decoy", "Is Contaminant"))
    # Spectrum = '<run>.<scan>.<scan>.<charge>'
    df[FILE] = df["Spectrum"].astype(str).str.rsplit(".", n=3).str[0]
    df[SEQUENCE] = df["Peptide"]
    protein = find_column(df.columns, ["Protein ID", "Protein"])
    df[PROTEIN] = _map_unique(df[protein], accessions) if protein else ""
    df[RT] = df["Retention"]
    mass = find_column(df.columns, ["Calibrated Observed Mass", "Observed Mass"])
    if mass:
        df[MASS] = to_number(df[mass]) + PROTON
    if "Delta Mass" in df.columns and "Calculated Peptide Mass" in df.columns:
        df[DELTA_PPM] = to_number(df["Delta Mass"]) / \
            to_number(df["Calculated Peptide Mass"]) * 1e6
    return _copy_columns(df, {
        MZ: ["Calibrated Observed M/Z", "Observed M/Z"],
        MISSED_CLEAVAGES: ["Number of Missed Cleavages"]})


def _msfragger(df, path):
    print("MSFragger .tsv: results are not FDR filtered (use FragPipe "
          "psm.tsv for filtered results).")
    df = _filter_hits(df, decoy_column="protein", rank_column="hit_rank")
    df[FILE] = run_name(path)
    df[SEQUENCE] = df["peptide"]
    df[PROTEIN] = _map_unique(df["protein"], accessions) \
        if "protein" in df.columns else ""
    _copy_columns(df, {RT: ["retention_time"]})
    _add_precursor(df, "precursor_neutral_mass", "charge")
    if "massdiff" in df.columns and "calc_neutral_pep_mass" in df.columns:
        df[DELTA_PPM] = to_number(df["massdiff"]) / \
            to_number(df["calc_neutral_pep_mass"]) * 1e6
    return _copy_columns(df, {MISSED_CLEAVAGES: ["num_missed_cleavages"]})


def _maxquant(df, path):
    df = _filter_hits(df, flag_columns=("Reverse", "Potential contaminant",
                                        "Contaminant"))
    df[FILE] = df["Raw file"]
    df[SEQUENCE] = df["Sequence"]
    protein = find_column(df.columns, ["Leading razor protein", "Proteins"])
    df[PROTEIN] = _map_unique(df[protein], accessions) if protein else ""
    df[RT] = df["Retention time"]
    if "Mass" in df.columns:
        df[MASS] = to_number(df["Mass"]) + PROTON
    return _copy_columns(df, {
        MZ: ["m/z"],
        DELTA_PPM: ["Mass error [ppm]", "Uncalibrated mass error [ppm]"],
        MISSED_CLEAVAGES: ["Missed cleavages"]})


def _sage(df, path):
    df = _filter_hits(df, label_column="label", q_column="spectrum_q",
                      rank_column="rank")
    df[FILE] = _map_unique(df["filename"], run_name)
    df[SEQUENCE] = _map_unique(df["peptide"], plain_sequence)
    df[PROTEIN] = _map_unique(df["proteins"], accessions)
    _copy_columns(df, {RT: ["rt"]})
    _add_precursor(df, "expmass", "charge")
    return _copy_columns(df, {DELTA_PPM: ["precursor_ppm"],
                              MISSED_CLEAVAGES: ["missed_cleavages"]})


def convert_with_mapping(df, path, mapping):
    """Generic table: copy the mapped columns to the internal names; without
    a run column the file is one run."""
    for field, column in mapping.items():
        if not column or column not in df.columns:
            continue
        if field == SEQUENCE:
            df[SEQUENCE] = df[column].astype(str)
        elif field == PROTEIN:
            df[PROTEIN] = _map_unique(df[column], accessions)
        elif field == FILE:
            df[FILE] = _map_unique(df[column], run_name)
        else:
            df[field] = df[column]
    if not mapping.get(FILE):
        df[FILE] = run_name(path)
    if PROTEIN not in df.columns:
        df[PROTEIN] = ""
    return df


def rt_unit_from_name(column_name):
    """'RT (sec)' -> 's', 'RT [min]' -> 'min', 'RT' -> 'auto'"""
    name = str(column_name).lower()
    if "sec" in name or name.endswith("(s)") or name.endswith("[s]"):
        return "s"
    return "min" if "min" in name else "auto"


@dataclass
class InputFormat:
    name: str
    description: str
    signature: List[str]           # columns that identify the format
    convert: Optional[Callable]    # None = generic (column mapping)
    rt_unit: str = "min"           # unit of RT written by convert: min/s/auto


GENERIC = "Generic table"
AUTO = "Auto-detect"

FORMATS = [
    InputFormat("Proteome Discoverer",
                "PSM or PrSM table exported from Proteome Discoverer (.txt), "
                "bottom-up or top-down.",
                [SEQUENCE, FILE], _proteome_discoverer),
    # TopPIC writes the unit of the deconvolution (TopFD: s, FLASHDeconv: min)
    InputFormat("TopPIC (top-down)",
                "PrSM or proteoform table of TopPIC (*_prsm_single.tsv, "
                "*_proteoform_single.tsv). Proteoforms with different "
                "modifications are counted separately.",
                ["Data file name", "Proteoform", "Protein accession"], _toppic,
                rt_unit="auto"),
    InputFormat("FragPipe (psm.tsv)",
                "psm.tsv of FragPipe (MSFragger + Philosopher), FDR filtered.",
                ["Spectrum", "Peptide", "Retention"], _fragpipe, rt_unit="s"),
    InputFormat("MSFragger (.tsv)",
                "Standalone MSFragger output, one .tsv per raw file (select "
                "all files of the fractions). Not FDR filtered.",
                ["scannum", "peptide", "hyperscore"], _msfragger,
                rt_unit="auto"),
    InputFormat("MaxQuant (msms/evidence)",
                "msms.txt or evidence.txt of MaxQuant (reverse hits and "
                "contaminants are removed).",
                ["Raw file", "Sequence", "Retention time"], _maxquant),
    InputFormat("Sage",
                "results.sage.tsv of Sage (filtered: targets, rank 1, "
                "spectrum q ≤ 0.01).",
                ["filename", "peptide", "proteins", "spectrum_q"], _sage),
    InputFormat(GENERIC,
                "Any tab, comma or semicolon separated table. Columns are "
                "recognized by their names or assigned manually.",
                [], None),
]


def find_format(name):
    for input_format in FORMATS:
        if input_format.name == name:
            return input_format
    raise KeyError(name)


def detect_format(columns) -> InputFormat:
    present = set(columns)
    for input_format in FORMATS:
        if input_format.signature and set(input_format.signature) <= present:
            return input_format
    return find_format(GENERIC)


def missing_required(columns, mapping=None):
    """Labels of required fields that cannot be found for a generic table."""
    mapping = mapping if mapping is not None else guess_mapping(columns)
    return [label for field, label, required in MAPPING_FIELDS
            if required and not mapping.get(field)]


def needs_mapping(file_names, input_format=AUTO):
    """True if the (first) file is read as generic table, i.e. the user
    should assign the columns."""
    if input_format not in (AUTO, None, ""):
        return input_format == GENERIC
    first = split_files(file_names)[0]
    return detect_format(read_header(first)).convert is None


# --------------------------------------------------------------------------
# Reading
# --------------------------------------------------------------------------
def _layout(path, lines_to_check=300):
    """(separator, number of lines before the header). Some programs
    (e.g. TopPIC) write a block of parameters before the table: the header
    is the first line with at least half as many separators as the table
    rows."""
    with open(path, encoding="utf-8-sig", errors="replace") as handle:
        lines = [line for _, line in zip(range(lines_to_check), handle)]
    if not lines:
        raise ValueError("{} is empty.".format(os.path.basename(path)))
    best_sep, best_median, best_counts = "\t", 0, [0]
    for sep in ("\t", ",", ";"):
        counts = [line.count(sep) for line in lines]
        # reference: the last third of the lines read (= table rows)
        median = float(np.median(counts[len(counts) * 2 // 3:]))
        if median > best_median:
            best_sep, best_median, best_counts = sep, median, counts
    if best_median == 0:
        return best_sep, 0
    skip = next(i for i, count in enumerate(best_counts)
                if count >= 0.5 * best_median)
    return best_sep, skip


def read_table(path, nrows=None):
    sep, skip = _layout(path)
    return pd.read_csv(path, sep=sep, skiprows=skip, nrows=nrows,
                       low_memory=False, encoding="utf-8-sig")


def read_header(path):
    return list(read_table(path, nrows=5).columns)


def split_files(file_names):
    """'a.tsv; b.tsv' or ['a.tsv', 'b.tsv'] -> ['a.tsv', 'b.tsv']"""
    if isinstance(file_names, (list, tuple)):
        return [str(f) for f in file_names if str(f).strip()]
    return [f.strip() for f in str(file_names).split(";") if f.strip()]


def suggest_dataset_name(file_names):
    """Common part of the file / folder names, without fraction numbers:
    '..._highPH_Fr_01' ... '..._highPH_Fr_35' -> '..._highPH'."""
    labels = [file_label(f) for f in split_files(file_names)]
    if len(labels) <= 1:
        return labels[0] if labels else ""

    def strip_fraction(text):
        return re.sub(r"[\s_.\-]*(fr|frac|fraction|f)?[\s_.\-]*\d*$", "", text,
                      flags=re.IGNORECASE)
    name = strip_fraction(os.path.commonprefix(labels))
    if len(name) < 3:   # nothing in common (e.g. several series)
        name = strip_fraction(re.split(r"_Fr(ac)?_?\d", labels[0])[0]) + " …"
    return name


def find_result_files(folder):
    """Result files below `folder` (recursive), by the typical file names of
    the supported programs; the first pattern that matches is used."""
    patterns = ["*_toppic_prsm_single.tsv", "*_toppic_prsm.tsv", "psm.tsv",
                "results.sage.tsv", "msms.txt", "evidence.txt",
                "*_toppic_proteoform_single.tsv"]
    for pattern in patterns:
        files = glob.glob(os.path.join(folder, "**", pattern), recursive=True)
        if files:
            return sorted(files, key=MyTools.natural_sort_key)
    return []


def _retention_minutes(tables):
    """RT of every table in minutes. Tables with unit 'auto' are decided
    together (all fractions of a dataset get the same unit)."""
    auto = [df for _, df, unit in tables if unit == "auto" and RT in df]
    auto_in_seconds = bool(auto) and \
        max(to_number(df[RT]).max() for df in auto) > SECONDS_ABOVE
    for _, df, unit in tables:
        if RT in df.columns:
            in_seconds = unit == "s" or (unit == "auto" and auto_in_seconds)
            df[RT] = to_number(df[RT]) / (60 if in_seconds else 1)


def _name_runs(tables):
    """One rule for run names: runs that do not tell the fraction ('r' from
    TopPIC's 'r_ms2.msalign') get the name of their file (or folder for
    psm.tsv & co.); if files share run names, each file becomes its own run,
    named after the file (or the folders, if file names are equal too)."""
    labels = [file_label(path) for path, _, _ in tables]
    if len(set(labels)) < len(labels):
        labels = [run_name(os.path.dirname(os.path.abspath(path)))
                  for path, _, _ in tables]
    for label, (_, df, _) in zip(labels, tables):
        if df[FILE].map(_uninformative).all():
            df[FILE] = label
    owner, collision = {}, False
    for path, df, _ in tables:
        for run in df[FILE].unique():
            collision |= owner.setdefault(run, path) != path
    if not collision:
        return
    print("Run names were not unique between the files - runs are named "
          "after the files.")
    for label, (_, df, _) in zip(labels, tables):
        if df[FILE].nunique() > 1:
            df[FILE] = label + "_" + df[FILE]
        else:
            df[FILE] = label


def _read_one(path, input_format, mapping):
    """(converted table, format, RT unit) of one file."""
    df = read_table(path)
    fmt = detect_format(df.columns) if input_format in (AUTO, None, "") \
        else find_format(input_format)
    if fmt.convert is None:
        mapping = mapping or guess_mapping(df.columns)
        missing = missing_required(df.columns, mapping)
        if missing:
            raise ValueError(
                "{}: column(s) for {} not found. Please assign the columns "
                "(format '{}').".format(os.path.basename(path),
                                         ", ".join(missing), GENERIC))
        return (convert_with_mapping(df, path, mapping), fmt,
                rt_unit_from_name(mapping.get(RT, "")))
    missing = [c for c in fmt.signature if c not in df.columns]
    if missing:
        raise ValueError("{} is no {} file (missing column(s): {})."
                         .format(os.path.basename(path), fmt.name,
                                 ", ".join(missing)))
    return fmt.convert(df, path), fmt, fmt.rt_unit


def load_psm_table(file_names, input_format=AUTO,
                   mapping: Optional[Dict[str, str]] = None):
    """Read one or several PSM tables; returns (DataFrame with the internal
    columns, name of the format)."""
    tables, used_formats = [], []
    for path in split_files(file_names):
        df, fmt, unit = _read_one(path, input_format, mapping)
        df[FILE] = df[FILE].astype(str)
        df[SEQUENCE] = df[SEQUENCE].astype(str)
        df = df[df[SEQUENCE].str.strip().ne("") & df[SEQUENCE].ne("nan")]
        tables.append((path, df, unit))
        used_formats.append(fmt.name)
    if not tables:
        raise ValueError("No PSM file selected.")
    _retention_minutes(tables)
    _name_runs(tables)
    combined = pd.concat([df for _, df, _ in tables], ignore_index=True,
                         sort=False)
    if PROTEIN not in combined.columns:
        combined[PROTEIN] = ""
    combined[PROTEIN] = combined[PROTEIN].fillna("").astype(str)
    return combined, " + ".join(dict.fromkeys(used_formats))
