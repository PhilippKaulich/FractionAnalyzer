# -*- coding: utf-8 -*-
"""
Created on Fri Dec  9 08:36:43 2022

@author: Phili
"""


class Settings:
    ## General
    app_name = "Fraction Analyzer"
    version = "1.1.0"
    date = "December, 2026"
    author = "Philipp T. Kaulich"
    contact = "p.kaulich@iem.uni-kiel.de"

    ## Default Paths
    save_path = "/Results"

    ### Text
    gravy = "GRAVY score"
    pi = "pI"
    fractions_feature_distribution = "Fractions Feature Distribution"
    all_feature_distribution = "All Feature Distribution"
    fractions_elution_peptide = "Fractions Elution Peptide"
    fractions_identifications = "Fractions Identifications"
    fractions_peptide_overlap = "Fractions Peptide Overlap"
    fractions_protein_overlap = "Fractions Protein Overlap"
    fractions_elution_peptides_top10 = "Fraction Elution Top 10 Peptides"
    peptides_in_number_fractions = "Peptide in #Fractions"
    peptide_elution_difference = "Peptide Elution Difference"
    all_feature_distribution_all_datasets = "All Feature Distribution all Datasets"
    all_identifications_overlap = "All Identifications Overlap"
    number_identifications = "Fractions number of Identifications"
    fractions_protein_feature_distribution = "Fractions Protein Feature Distribution"
    analyze_orthogonality = "Analyze Orthogonality"

    ###
    fasta_file_open_dialog = 'Select Fasta File'
    fasta_file_filter = 'Fasta file (*.fasta *.fa *.faa *.fas);; All Files (*)'
    psm_file_open_dialog = 'Select result file(s) of the search'
    psm_file_filter = 'Search results (*.txt *.tsv *.csv);; All Files (*)'

    export_file_open_dialog = 'Save results as'
    export_file_filter = 'csv file (*.csv);; All Files (*)'


    ###
    pvalue_thresholds = [[1e-4, "***"], [1e-3, "**"], [1e-2, "*"], [1, "ns"]]

    ### Default Settings
    heatmap_colormap = "Greys"
    color_dataset_1 = "#1f3b57"   # dark blue
    color_dataset_2 = "#e07a1f"   # orange
