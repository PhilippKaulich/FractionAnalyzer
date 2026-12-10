# -*- coding: utf-8 -*-
"""
Create DEMO_Dataset_2.txt, a *synthetic* second dataset derived from
DEMO_Dataset.txt, so that the comparison functions can be tried out.

It is NOT real measured data. Compared to DEMO_Dataset.txt:
  - 65 % of the PSMs are kept (random subsample),
  - 10 % of the peptides are removed completely,
  - 35 % of the peptides elute one fraction later,
  - retention times are shifted by ~ +1.5 min (with noise),
  - XCorr values are scaled by 0.85 - 1.05,
  - 2500 tryptic peptides of the demo fasta that are not in DEMO_Dataset.txt
    are added (identifications unique to dataset 2).

Usage:  python Datasets/make_demo_dataset_2.py
"""

import csv
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from MyTools import MyTools  # noqa: E402
SOURCE = os.path.join(HERE, "DEMO_Dataset.txt")
TARGET = os.path.join(HERE, "DEMO_Dataset_2.txt")

SEQUENCE = "Annotated Sequence"
SPECTRUM_FILE = "Spectrum File"


def _additional_psms(df, rng, number_of_peptides=2500):
    """PSMs of tryptic peptides of the demo fasta that are not in
    DEMO_Dataset.txt (identifications unique to dataset 2). Each new PSM is a
    copy of a random existing PSM (fraction, RT, scores) with a new sequence,
    accession, masses and m/z."""
    from pyteomics import mass, parser
    from Bio import SeqIO

    known = set(pd.read_csv(SOURCE, sep="\t", usecols=[SEQUENCE])[SEQUENCE]
                .str.upper())
    candidates = []
    with open(os.path.join(HERE, "DEMO_FastaFile.fasta")) as handle:
        for record in SeqIO.parse(handle, "fasta"):
            accession = record.id.split("|")[1]
            for peptide in parser.cleave(str(record.seq), "trypsin"):
                if 7 <= len(peptide) <= 25 and peptide not in known and \
                        not set(peptide) & set("CMUXBZO"):
                    candidates.append((peptide, accession))
    candidates = sorted(set(candidates))
    chosen = rng.choice(len(candidates), number_of_peptides, replace=False)
    proton = 1.007276
    rows = []
    for index in chosen:
        peptide, accession = candidates[index]
        for _ in range(rng.integers(1, 4)):  # 1 - 3 PSMs per peptide
            row = df.iloc[rng.integers(len(df))].copy()
            charge = int(rng.integers(2, 5))
            neutral = mass.calculate_mass(sequence=peptide)
            row[SEQUENCE] = peptide
            row["Modifications"] = ""
            row["Master Protein Accessions"] = accession
            row["Protein Accessions"] = accession
            row["# Proteins"] = "1"
            row["# Missed Cleavages"] = "0"
            row["Charge"] = str(charge)
            row["MH+ [Da]"] = "{:.5f}".format(neutral + proton)
            row["Theo. MH+ [Da]"] = "{:.5f}".format(neutral + proton)
            row["m/z [Da]"] = "{:.5f}".format((neutral + charge * proton) / charge)
            row["DeltaM [ppm]"] = "{:.2f}".format(rng.normal(0, 1.5))
            rows.append(row)
    return pd.DataFrame(rows)


def main(seed=2026):
    rng = np.random.default_rng(seed)
    df = pd.read_csv(SOURCE, sep="\t", dtype=str, keep_default_na=False)

    peptides = df[SEQUENCE].unique()
    removed = set(rng.choice(peptides, int(0.10 * len(peptides)), replace=False))
    shifted = set(rng.choice(peptides, int(0.35 * len(peptides)), replace=False))

    df = df[~df[SEQUENCE].isin(removed)]
    df = df.sample(frac=0.65, random_state=seed).sort_index()

    files = sorted(df[SPECTRUM_FILE].unique(), key=MyTools.natural_sort_key)
    next_file = {f: files[min(i + 1, len(files) - 1)] for i, f in enumerate(files)}
    shift = df[SEQUENCE].isin(shifted)
    df.loc[shift, SPECTRUM_FILE] = df.loc[shift, SPECTRUM_FILE].map(next_file)

    rt = df["RT [min]"].str.replace(",", ".").astype(float)
    rt = (rt + rng.normal(1.5, 0.8, len(rt))).clip(lower=0)
    df["RT [min]"] = rt.map("{:.4f}".format)

    xcorr = df["XCorr"].str.replace(",", ".").astype(float)
    df["XCorr"] = (xcorr * rng.uniform(0.85, 1.05, len(xcorr))).map("{:.2f}".format)

    df = pd.concat([df, _additional_psms(df, rng)], ignore_index=True)
    df.to_csv(TARGET, sep="\t", index=False, quoting=csv.QUOTE_ALL)
    print("Written {} PSMs ({} peptides) to {}".format(
        len(df), df[SEQUENCE].nunique(), TARGET))


if __name__ == "__main__":
    main()
