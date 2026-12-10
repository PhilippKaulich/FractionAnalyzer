# -*- coding: utf-8 -*-
"""
Create *synthetic* demo files in the formats of other search engines, so that
reading of FragPipe, MSFragger and TopPIC results can be tried out.

It is NOT real measured data:
  - DEMO_FragPipe/psm.tsv          DEMO_Dataset_2.txt written in the column
                                   layout of the FragPipe psm.tsv
                                   (e.g. compare it with DEMO_Dataset.txt)
  - DEMO_MSFragger/<raw file>.tsv  half of the PSMs of DEMO_Dataset.txt, one
                                   file per fraction, in the layout of
                                   standalone MSFragger (with rank 2 hits)
  - DEMO_TopPIC/DEMO_TopDown_ms2_toppic_prsm_single.tsv
                                   simulated top-down data: proteoforms of
                                   small proteins of the demo fasta (Met
                                   removal, acetylation, oxidation,
                                   truncations), eluting by mass over 20 SEC
                                   fractions, with the TopPIC parameter block

Usage:  python Datasets/make_demo_other_formats.py
"""

import csv
import os
import sys

import numpy as np
import pandas as pd
from pyteomics import mass

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from InputFormats import plain_sequence, run_name  # noqa: E402
PROTON = 1.007276
SEED = 7


def read_fasta(path):
    proteins, accession, entry, sequence = {}, None, None, []
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                if accession:
                    proteins[accession] = (entry, "".join(sequence))
                parts = line[1:].split(" ")[0].split("|")
                accession = parts[1] if len(parts) >= 3 else parts[0]
                entry = parts[2] if len(parts) >= 3 else parts[0]
                sequence = []
            elif line:
                sequence.append(line)
    if accession:
        proteins[accession] = (entry, "".join(sequence))
    return proteins


def first_accession(text):
    return str(text).split(";")[0].strip()


def protein_text(accession, proteins):
    entry = proteins.get(accession, (accession, ""))[0]
    return "sp|{}|{}".format(accession, entry)


def write_tsv(df, path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    df.to_csv(path, sep="\t", index=False, quoting=csv.QUOTE_NONE,
              float_format="%.6g")
    print("written: {} ({:,} rows)".format(os.path.relpath(path, HERE), len(df)))


def read_pd(name):
    df = pd.read_csv(os.path.join(HERE, name), sep="\t", low_memory=False)
    df = df[df["Master Protein Accessions"].notna()].copy()
    df["Peptide"] = df["Annotated Sequence"].map(plain_sequence)
    df["Accession"] = df["Master Protein Accessions"].map(first_accession)
    df["Run"] = df["Spectrum File"].map(run_name)
    return df


# --------------------------------------------------------------------------
def fragpipe(proteins):
    df = read_pd("DEMO_Dataset_2.txt")
    observed = df["MH+ [Da]"] - PROTON
    calculated = df["Theo. MH+ [Da]"] - PROTON
    out = pd.DataFrame({
        "Spectrum": df["Run"] + "." + df["First Scan"].astype(str) + "." +
                    df["First Scan"].astype(str) + "." + df["Charge"].astype(str),
        "Spectrum File": "interact-" + df["Run"] + ".pep.xml",
        "Peptide": df["Peptide"],
        "Modified Peptide": "",
        "Prev AA": "K",
        "Next AA": "-",
        "Peptide Length": df["Peptide"].str.len(),
        "Charge": df["Charge"],
        "Retention": (df["RT [min]"] * 60).round(2),
        "Observed Mass": observed.round(4),
        "Calibrated Observed Mass": observed.round(4),
        "Observed M/Z": df["m/z [Da]"],
        "Calibrated Observed M/Z": df["m/z [Da]"],
        "Calculated Peptide Mass": calculated.round(4),
        "Calculated M/Z": ((calculated + df["Charge"] * PROTON) /
                           df["Charge"]).round(4),
        "Delta Mass": (observed - calculated).round(5),
        "Expectation": df["Percolator PEP"].clip(lower=1e-30),
        "Hyperscore": (df["XCorr"] * 9.5).round(2),
        "Nextscore": (df["XCorr"] * 6).round(2),
        "PeptideProphet Probability": (1 - df["Percolator PEP"]).round(4),
        "Number of Enzymatic Termini": 2,
        "Number of Missed Cleavages": df["# Missed Cleavages"],
        "Intensity": 0,
        "Assigned Modifications": df["Modifications"].fillna(""),
        "Is Unique": df["# Proteins"].eq(1),
        "Protein": df["Accession"].map(lambda a: protein_text(a, proteins)),
        "Protein ID": df["Accession"],
        "Entry Name": df["Accession"].map(lambda a: proteins.get(a, (a,))[0]),
        "Mapped Proteins": "",
    })
    write_tsv(out, os.path.join(HERE, "DEMO_FragPipe", "psm.tsv"))


def msfragger(proteins, rng):
    df = read_pd("DEMO_Dataset.txt").sample(frac=0.5, random_state=SEED)
    calculated = df["Theo. MH+ [Da]"] - PROTON
    out = pd.DataFrame({
        "run": df["Run"],
        "scannum": df["First Scan"],
        "precursor_neutral_mass": (df["MH+ [Da]"] - PROTON).round(5),
        "retention_time": df["RT [min]"].round(4),
        "charge": df["Charge"],
        "hit_rank": 1,
        "peptide": df["Peptide"],
        "peptide_prev_aa": "K",
        "peptide_next_aa": "-",
        "protein": df["Accession"].map(lambda a: protein_text(a, proteins)),
        "num_matched_ions": rng.integers(5, 40, len(df)),
        "tot_num_ions": rng.integers(40, 80, len(df)),
        "calc_neutral_pep_mass": calculated.round(5),
        "massdiff": (df["MH+ [Da]"] - df["Theo. MH+ [Da]"]).round(5),
        "num_tol_term": 2,
        "num_missed_cleavages": df["# Missed Cleavages"],
        "modification_info": "",
        "hyperscore": (df["XCorr"] * 9.5).round(2),
        "nextscore": (df["XCorr"] * 6).round(2),
        "expectscore": df["Percolator PEP"].clip(lower=1e-30),
    })
    # second ranked hits (must be ignored when reading)
    second = out.sample(frac=0.3, random_state=SEED).copy()
    second["hit_rank"] = 2
    second["peptide"] = second["peptide"].map(lambda s: s[::-1])
    second["protein"] = "rev_" + second["protein"]
    second["hyperscore"] = second["nextscore"]
    out = pd.concat([out, second]).sort_values(["run", "scannum", "hit_rank"])
    folder = os.path.join(HERE, "DEMO_MSFragger")
    for run, table in out.groupby("run"):
        write_tsv(table.drop(columns="run"), os.path.join(folder, run + ".tsv"))


# --------------------------------------------------------------------------
ACETYL, OXIDATION = 42.010565, 15.994915


def proteoforms_of(sequence, rng):
    """[(proteoform string, first residue, last residue, mass, #mods)]"""
    forms = []
    start = 1 if sequence.startswith("M") and sequence[1:2] in "AGSTCVP" else 0
    body = sequence[start:]
    end = len(sequence)

    def text(seq, first, last, mods):
        prefix = (sequence[first - 1] if first > 0 else "") + "."
        suffix = "." + (sequence[last] if last < len(sequence) else "")
        return prefix + seq + suffix

    base_mass = mass.calculate_mass(sequence=body)
    forms.append((text(body, start, end, ""), start + 1, end, base_mass, 0))
    if rng.random() < 0.45:   # N-terminal acetylation
        forms.append((text("(" + body[0] + ")[Acetyl]" + body[1:], start, end,
                           "Acetyl"), start + 1, end, base_mass + ACETYL, 1))
    if "M" in body[1:] and rng.random() < 0.3:   # oxidation
        i = body.index("M", 1)
        forms.append((text(body[:i] + "(M)[Oxidation]" + body[i + 1:], start,
                           end, "Ox"), start + 1, end, base_mass + OXIDATION, 1))
    if rng.random() < 0.35 and len(body) > 60:   # truncated proteoform
        cut = int(rng.integers(10, len(body) // 3))
        truncated = body[:-cut]
        forms.append((text(truncated, start, end - cut, ""), start + 1,
                      end - cut, mass.calculate_mass(sequence=truncated), 0))
    return forms


def toppic(proteins, rng):
    fractions = 20
    candidates = [(a, e, s) for a, (e, s) in proteins.items()
                  if 40 <= len(s) <= 260 and set(s) <= set("ACDEFGHIKLMNPQRSTVWY")]
    rng.shuffle(candidates)
    rows, prsm_id = [], 0
    for accession, entry, sequence in candidates[:700]:
        for proteoform, first, last, mono, mods in proteoforms_of(sequence, rng):
            # SEC: large proteoforms elute early (log mass -> fraction)
            position = np.interp(np.log10(mono), [np.log10(4000),
                                                  np.log10(30000)],
                                 [fractions - 1, 2]) + rng.normal(0, 1.0)
            center = int(np.clip(round(position), 1, fractions))
            for fraction in range(center - 1, center + 2):
                if not 1 <= fraction <= fractions:
                    continue
                share = 1.0 if fraction == center else 0.35
                for _ in range(rng.poisson(2.5 * share)):
                    prsm_id += 1
                    charge = int(np.clip(round(mono / 1100 + rng.normal(0, 2)),
                                         3, 30))
                    error = rng.normal(0, 3) * 1e-6 * mono
                    precursor = mono + error
                    rt = 25 + 70 * (len(sequence) % 37) / 37 + rng.normal(0, 3)
                    evalue = 10 ** rng.uniform(-40, -4)
                    rows.append({
                        "Data file name": "D:/TopDown/DEMO_TopDown_SEC_{:02d}"
                                          "_ms2.msalign".format(fraction),
                        "Prsm ID": prsm_id,
                        "Spectrum ID": prsm_id,
                        "Fragmentation": "HCD",
                        "Scan(s)": int(rng.integers(500, 9000)),
                        "Retention time": round(rt * 60, 2),
                        "#peaks": int(rng.integers(20, 250)),
                        "Charge": charge,
                        "Precursor mass": round(precursor, 4),
                        "Adjusted precursor mass": round(precursor, 4),
                        "Proteoform ID": prsm_id,
                        "Feature intensity": float("{:.4g}".format(
                            10 ** rng.uniform(5, 9))),
                        "Feature score": round(rng.uniform(0.5, 1), 3),
                        "Feature apex time": round(rt * 60, 2),
                        "#Protein hits": 1,
                        "Protein accession": "sp|{}|{}".format(accession, entry),
                        "Protein description": entry,
                        "First residue": first,
                        "Last residue": last,
                        "Special amino acids": "",
                        "Database protein sequence": sequence,
                        "Proteoform": proteoform,
                        "Proteoform mass": round(mono, 4),
                        "Protein N-terminal form": "NME" if first == 2 else "NONE",
                        "Fixed PTMs": "",
                        "#unexpected modifications": 0,
                        "unexpected modifications": "",
                        "#variable PTMs": mods,
                        "variable PTMs": "",
                        "MIScore": "-",
                        "#matched peaks": int(rng.integers(10, 80)),
                        "#matched fragment ions": int(rng.integers(10, 80)),
                        "E-value": float("{:.3g}".format(evalue)),
                        "Spectrum-level Q-value": 0,
                        "Proteoform-level Q-value": 0,
                    })
    df = pd.DataFrame(rows)
    parameters = "\n".join([
        "********************** Parameters **********************",
        "Protein database file:\tDEMO_FastaFile.fasta",
        "Spectrum file:\tDEMO_TopDown_SEC_01_ms2.msalign ... _20_ms2.msalign",
        "Number of combined spectra:\t1",
        "Fragmentation method:\tFILE",
        "Search type:\tTARGET+DECOY",
        "Maximum number of unexpected modifications:\t1",
        "Spectrum-level cutoff type:\tFDR",
        "Spectrum-level cutoff value:\t0.01",
        "Proteoform-level cutoff type:\tFDR",
        "Proteoform-level cutoff value:\t0.01",
        "Version:\tsynthetic demo (FractionAnalyzer)",
        "********************** Parameters **********************",
        ""])
    folder = os.path.join(HERE, "DEMO_TopPIC")
    os.makedirs(folder, exist_ok=True)
    path = os.path.join(folder, "DEMO_TopDown_ms2_toppic_prsm_single.tsv")
    with open(path, "w", encoding="utf-8", newline="") as handle:
        handle.write(parameters)
        df.to_csv(handle, sep="\t", index=False, quoting=csv.QUOTE_NONE,
                  lineterminator="\n")
    print("written: {} ({:,} PrSMs, {:,} proteoforms, {} proteins)".format(
        os.path.relpath(path, HERE), len(df), df["Proteoform"].nunique(),
        df["Protein accession"].nunique()))


def main():
    rng = np.random.default_rng(SEED)
    proteins = read_fasta(os.path.join(HERE, "DEMO_FastaFile.fasta"))
    fragpipe(proteins)
    msfragger(proteins, rng)
    toppic(proteins, rng)


if __name__ == "__main__":
    main()
