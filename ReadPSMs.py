# -*- coding: utf-8 -*-
"""
Created on Wed Nov 10 19:49:41 2021

@author: Phili

Reads PSM / PrSM tables (Proteome Discoverer, FragPipe/MSFragger, MaxQuant,
Sage, TopPIC or any table, see InputFormats) into one DataFrame with the
internal column names, plus the columns 'name' (fraction), 'replicate' and
'condition' that are set by the fraction assignment.
"""


import pandas as pd

import InputFormats
from MyTools import MyTools

# columns added for the fraction assignment
NAME, REPLICATE, CONDITION = "name", "replicate", "condition"


class ReadPSMs:
    # internal column names (defined in InputFormats)
    spectrum_file = InputFormats.FILE
    sequence = InputFormats.SEQUENCE
    master_protein = InputFormats.PROTEIN
    retention_time = InputFormats.RT
    charge = InputFormats.CHARGE
    mass = InputFormats.MASS
    mz = InputFormats.MZ
    delta_m_ppm = InputFormats.DELTA_PPM
    missed_cleavages = InputFormats.MISSED_CLEAVAGES
    name = NAME

    def __init__(self, file_name, dataset_name="",
                 input_format=InputFormats.AUTO, column_mapping=None):
        """file_name: one path, several paths separated by ';' or a list."""
        self.dataset_name = dataset_name
        self.file_names = InputFormats.split_files(file_name)
        psms_df, self.input_format = InputFormats.load_psm_table(
            file_name, input_format, column_mapping)
        psms_df = psms_df.reset_index(drop=True)
        psms_df[NAME] = psms_df[self.spectrum_file].astype(str)
        psms_df[REPLICATE] = None
        psms_df[CONDITION] = None
        self.psms_df = psms_df
        self._digit_columns = None

    def give_all_digit_columns(self, psms_df=None):
        """All columns whose (non-empty) values are all numeric, also
        negative numbers, exponents and decimal commas. Without psms_df the
        (cached) result for the whole dataset."""
        if psms_df is None:
            if self._digit_columns is None:
                self._digit_columns = self.give_all_digit_columns(self.psms_df)
            return self._digit_columns
        digit_columns = []
        for column in psms_df.columns:
            if column in (NAME, REPLICATE, CONDITION):
                continue
            values = psms_df[column].dropna()
            if values.empty:
                continue
            if pd.api.types.is_numeric_dtype(values):
                if not pd.api.types.is_bool_dtype(values):
                    digit_columns.append(column)
                continue
            # check the distinct values only
            unique = pd.Series(values.astype(str).str.strip().unique())
            if InputFormats.to_number(unique).notna().all():
                digit_columns.append(column)
        return digit_columns

    def give_file_name_list(self, psms_df):
        """Fraction names in natural order ('f_2' before 'f_10')."""
        return sorted(psms_df[NAME].unique(), key=MyTools.natural_sort_key)

    def set_assignment(self, names, replicates, conditions):
        """Fraction name, replicate and condition per raw file
        ({raw file: value}); raw files missing in a dict keep their value."""
        raw_files = self.psms_df[self.spectrum_file]
        for column, values in ((NAME, names), (REPLICATE, replicates),
                               (CONDITION, conditions)):
            mapped = raw_files.map(values)
            self.psms_df[column] = mapped.where(raw_files.isin(values.keys()),
                                                self.psms_df[column])
