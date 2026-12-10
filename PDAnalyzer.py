# -*- coding: utf-8 -*-
"""
Created on Wed Oct  7 16:41:12 2020

@author: Philipp

Analyses of one dataset (the name is historical: every input format of
InputFormats is supported).
"""


from collections import Counter

import pandas as pd

import InputFormats
from MyTools import MyTools
from ReadPSMs import ReadPSMs
from createGraphs import createGraphs
from ReadFastaFile import ReadFastaFile
from ProteomicTools import ProteomicTools
from Settings import Settings


class PDAnalyzer:
    def __init__(self, file_name, fasta_file, save_path = "Results",
                 dataset_name = "", input_format = InputFormats.AUTO,
                 column_mapping = None, export = True):
        """export: save tables and figures of the analyses to save_path."""
        self.MyTools = MyTools()
        self.ReadPSMs = ReadPSMs(file_name, dataset_name, input_format,
                                 column_mapping)
        self.createGraphs = createGraphs(save_path)
        self.createGraphs.export_enabled = export
        self.ReadFastaFile = ReadFastaFile()
        self.fasta_file_name = fasta_file
        self.ProteomicTools = ProteomicTools()
        self._fasta_dict = None
        self._property_cache = {}  # sequence -> (pI, GRAVY)


    # ------------------------------------------------------------------
    # Helpers
    # ------------------------------------------------------------------
    @property
    def fasta_dict(self):
        """The fasta file is read only once (lazy)."""
        if self._fasta_dict is None:
            self._fasta_dict = self.ReadFastaFile.read_fasta_file(
                self.fasta_file_name)
        return self._fasta_dict

    def _file_names(self, psms_df):
        return self.ReadPSMs.give_file_name_list(psms_df)

    def _extract_feature_from_filenames(self, psms_df, feature):
        """Unique values of `feature` for every file name (natural order)."""
        file_name_list = self._file_names(psms_df)
        grouped = psms_df.groupby(self.ReadPSMs.name)[feature]
        feature_list_all = [list(set(grouped.get_group(file_name)))
                            for file_name in file_name_list]
        return file_name_list, feature_list_all

    def _fraction_positions(self, psms_df):
        """{fraction name: 1-based position in natural order}"""
        return {name: index + 1 for index, name in
                enumerate(self._file_names(psms_df))}

    def _has_properties(self, psms_df):
        return {Settings.gravy, Settings.pi}.issubset(psms_df.columns)


    # ------------------------------------------------------------------
    # Analyses
    # ------------------------------------------------------------------
    def analyze_orthogonality(self, psms_df, show_plot = True):
        """1st dimension = fraction number, 2nd dimension = retention time.
        The fraction names must be numeric (see data assignment)."""
        fraction_names = psms_df[self.ReadPSMs.name]
        if not all(self.MyTools.string_is_number(n) for n in set(fraction_names)):
            raise ValueError("For the orthogonality analysis the fraction "
                             "names must be numeric. Please assign fraction "
                             "numbers in the data assignment table.")
        fraction_list = self.MyTools.to_float_list(fraction_names)
        rt_list = self.MyTools.to_float_list(
            psms_df[self.ReadPSMs.retention_time])
        number_of_fractions = len(self._file_names(psms_df))
        return self.createGraphs.plot_orthogonality(
            fraction_list, rt_list, number_of_fractions, show_plot)


    def _analyze_protein_properties(self, accession_list):
        protein_prop = {}
        missing = []
        for accession in accession_list:
            key = self.ReadFastaFile.find_accession(self.fasta_dict, accession)
            if key is None:
                missing.append(accession)
                continue
            _, mass, pI, gravy = \
                self.ReadFastaFile.analyze_protein(self.fasta_dict, key)
            protein_prop[accession] = [mass, pI, gravy]
        if missing:
            print("{} protein accession(s) not found in fasta file, e.g. {}"
                  .format(len(missing), missing[:5]))
        return protein_prop


    def analyze_fractions_by_protein_feature(self, psms_df, show_plot = True):
        feature = self.ReadPSMs.master_protein
        file_name_list, protein_list_all = self._extract_feature_from_filenames(
                                                            psms_df, feature)
        accession_list = {j for i in protein_list_all for j in i}
        protein_prop = self._analyze_protein_properties(accession_list)
        properties = {"mass": [], "pi": [], "gravy": []}
        for protein_list in protein_list_all:
            found = [protein_prop[acc] for acc in protein_list
                     if acc in protein_prop]
            properties["mass"].append([p[0] for p in found])
            properties["pi"].append([p[1] for p in found])
            properties["gravy"].append([p[2] for p in found])
        if show_plot:
            for feature, feature_list in properties.items():
                self.createGraphs.plot_feature_distribution(
                    file_name_list, feature_list, feature)
        return properties


    def calculate_properties(self, psms_df):
        """Return psms_df with the columns 'pI' and 'GRAVY score' (computed
        once per distinct sequence, cached for later calls)."""
        sequences = psms_df[self.ReadPSMs.sequence]
        for sequence in sequences.unique():
            if sequence not in self._property_cache:
                plain = InputFormats.plain_sequence(sequence)
                self._property_cache[sequence] = (
                    self.ProteomicTools.calculate_pI(plain),
                    self.ProteomicTools.calculate_gravy(plain))
        return psms_df.assign(**{
            Settings.pi: sequences.map(lambda s: self._property_cache[s][0]),
            Settings.gravy: sequences.map(lambda s: self._property_cache[s][1])})


    def _with_feature(self, psms_df, feature):
        if feature in (Settings.gravy, Settings.pi) and \
                not self._has_properties(psms_df):
            return self.calculate_properties(psms_df)
        return psms_df


    def analyze_overlap_coefficient(self, psms_df, feature, show_plot = True):
        """ feature = peptide or protein column """
        file_name_list, feature_list_all = self._extract_feature_from_filenames(
                                                            psms_df, feature)
        n = len(file_name_list)
        values = [[0.0] * n for _ in range(n)]
        for i, feature_list_1 in enumerate(feature_list_all):
            for j in range(i, n):
                overlap = self.MyTools.calculate_overlap_coefficient(
                    feature_list_1, feature_list_all[j])
                values[i][j] = values[j][i] = overlap
        overlap_coefficient_df = pd.DataFrame(values, columns=file_name_list,
                                              index=file_name_list)
        if show_plot:
            self.createGraphs.plot_overlap_heatmap(overlap_coefficient_df)
        return overlap_coefficient_df


    def analyze_unique_peptide_fraction(self, psms_df, feature, show_plot = True):
        """Number of peptides identified in exactly n fractions."""
        _, feature_list_all = self._extract_feature_from_filenames(
                                                            psms_df, feature)
        frequency_features = Counter(j for i in feature_list_all for j in i)
        frequency_number_of_peptides_in_fractions = \
            Counter(frequency_features.values())
        if show_plot:
            self.createGraphs.plot_number_peptides_in_fractions(
                frequency_number_of_peptides_in_fractions)
        return frequency_number_of_peptides_in_fractions


    def analyze_distribution_all_identifications(self, psms_df, feature,
                                                 show_plot = True):
        psms_df = self._with_feature(psms_df, feature)
        feature_list = self.MyTools.to_float_list(psms_df[feature])
        if show_plot:
            self.createGraphs.plot_distributions_histogram(feature_list, feature)
        return feature_list


    def analyze_fractions_by_feature(self, psms_df, feature = InputFormats.MASS,
                                     show_plot = True, show_data_points= True):
        """ Distribution of a feature for every fraction """
        psms_df = self._with_feature(psms_df, feature)
        files_name_list = self._file_names(psms_df)
        grouped = psms_df.groupby(self.ReadPSMs.name)[feature]
        feature_list_all = [self.MyTools.to_float_list(grouped.get_group(f))
                            for f in files_name_list]
        if show_plot:
            self.createGraphs.plot_feature_distribution(
                files_name_list, feature_list_all, feature, show_data_points)
        return feature_list_all


    def analyze_fractions_by_identifications(self, psms_df, show_plot = True):
        """ analysis #peptides, #psms, #proteins """
        files_name_list = self._file_names(psms_df)
        numbers_file_name_dict = {}
        cumulative_unique_sequences = set()
        cumulative_unique_proteins = set()
        grouped = psms_df.groupby(self.ReadPSMs.name)
        for file_name in files_name_list:
            extracted_df = grouped.get_group(file_name)
            unique_sequences = set(extracted_df[self.ReadPSMs.sequence])
            unique_proteins = set(extracted_df[self.ReadPSMs.master_protein])
            cumulative_unique_sequences |= unique_sequences
            cumulative_unique_proteins |= unique_proteins
            numbers_file_name_dict[file_name] = [len(extracted_df),
                                                 len(unique_sequences),
                                                 len(unique_proteins),
                                                 len(cumulative_unique_sequences),
                                                 len(cumulative_unique_proteins)]
        df_result = pd.DataFrame.from_dict(numbers_file_name_dict,
                    orient='index', columns= ["#PSMs", "#Peptides","#Proteins",
                    "#CumulativePeptides","#CumulativeProteins"])
        if show_plot:
            self.createGraphs.plot_feature_identifications(df_result)
        return df_result


    def peptide_counts(self, psms_df, peptides):
        """{peptide: {fraction: number of PSMs}} for several peptides in one
        pass (all fractions in natural order, 0 if not identified)."""
        file_names = self._file_names(psms_df)
        df = psms_df[psms_df[self.ReadPSMs.sequence].isin(peptides)]
        found = df.groupby([self.ReadPSMs.sequence, self.ReadPSMs.name]).size()
        return {peptide: {name: int(found.get((peptide, name), 0))
                          for name in file_names}
                for peptide in peptides}


    def analyze_peptides(self, psms_df, peptide, show_plot = True):
        """Number of PSMs of `peptide` per fraction (all fractions, natural
        order, 0 if not identified)."""
        count = self.peptide_counts(psms_df, [peptide])[peptide]
        if show_plot:
            self.createGraphs.plot_elution_distribution(count, peptide)
        return count


    def most_abundant_peptides(self, psms_df, topn):
        peptides, _ = self.MyTools.extract_most_abundant_in_dataframe(
            psms_df, self.ReadPSMs.sequence, topn)
        return peptides


    def analyze_topn_peptide_distribution(self, psms_df, topn=5, show_plot = True):
        """ Elution profile of the peptides with most PSMs """
        peptides = self.most_abundant_peptides(psms_df, topn)
        counts = self.peptide_counts(psms_df, peptides)
        if show_plot:
            for peptide in peptides:
                self.createGraphs.plot_elution_distribution(counts[peptide],
                                                            peptide)
        return peptides, [counts[p] for p in peptides]


    def mean_elution_fractions(self, psms_df):
        """{peptide: PSM weighted mean fraction position (1-based)} for all
        peptides; positions follow the natural order of the file names."""
        positions = psms_df[self.ReadPSMs.name].map(
            self._fraction_positions(psms_df))
        return positions.groupby(psms_df[self.ReadPSMs.sequence]).mean().to_dict()


    def calculate_mean_elution_fraction(self, psms_df, peptide):
        df = psms_df[psms_df[self.ReadPSMs.sequence] == peptide]
        if df.empty:
            raise ValueError("Peptide {} not identified".format(peptide))
        return float(df[self.ReadPSMs.name].map(
            self._fraction_positions(psms_df)).mean())


    def give_all_proteins(self, psms_df):
        return list(set(psms_df[self.ReadPSMs.master_protein]))

    def give_all_peptides(self, psms_df):
        return list(set(psms_df[self.ReadPSMs.sequence]))
