# PD Fraction Analyzer 

**Summary**: The tool analyzes proteomic data from fractionated samples (bottom-up and top-down) with respect to the properties of the fractions . 

**Input**: PSM / PrSM tables of Proteome Discoverer, FragPipe / MSFragger, MaxQuant, Sage, TopPIC (top-down) or any other table (columns assigned in the GUI).

**Output**: Various visualizations for the analysis and characterization of the fractionation.  



## Contents

[TOC]

## Introduction

PD Fraction Analyzer is a tool for the easy analysis of fractionation datasets analyzed by Proteome Discoverer, FragPipe/MSFragger, MaxQuant, Sage or TopPIC for both bottom-up and top-down proteomics datasets. As input only the exported Peptide Spectrum Matches (PSMs) or Proteoform-Spectrum-Matches (PrSMs) and a fasta file containing the respecetive proteins is needed. The Graphical User Interface of PD Fraction Analyzer allows multiple ways to analyze and compare different fractionated datasets in respect to the identified P(r)SMs, peptides and proteins. 

The following analysis are possible:

- Distributions of different properties of the identified peptides/proteoforms (e.g., mass, GRAVY score, isoelectric point, Xcorr, retention time, *m/z*, isolation interference, etc.) and proteins (mass, GRAVY score, pI) in the individual fractions.  
- Number of Identifications (P(r)SMs, Peptides/Proteoforms, Protein Groups) for the individual fractions. 
- Overlap of identified Peptides/Proteoforms and Proteins for the individual fractions. 
- Number of unique peptides in number of fractions. 
- Number of P(r)SMs for each fraction of individual peptides/proteoforms. 
- Orthogonality Analysis of first and second dimension. 
- Comparison of two different data sets with respect to all of the above analyses. 



## Technical Description 



## Requirements

- Python 3.9.13 or higher

### Packages

See `requirements.txt`:

- biopython
- matplotlib
- matplotlib-venn
- numpy
- pandas
- PyQt5
- pyteomics
- scipy
- seaborn (>= 0.13)

````powershell
$ pip install -r requirements.txt
````



## How to run the Tool

Installation and use of Anaconda Distribution and its build-in command line prompt is highly recommended. In case you don't use Anaconda, make sure all required packages are installed upfront.

````powershell
$ cd <PATH/TO/SOURCES>
$ python GUI.py
````

 

## Running the Tests

````powershell
$ pip install -r requirements-dev.txt
$ python -m pytest
````



## Input Data

The required input is a table of the identified P(r)SMs (one row per spectrum match) and, optionally, the fasta file used for the search (needed for protein properties such as pI and GRAVY). The format is detected automatically from the column names:

| Format | File(s) | Notes |
| ------ | ------- | ----- |
| Proteome Discoverer | PSM / PrSM export (.txt) | bottom-up and top-down |
| FragPipe | `psm.tsv` (one per fraction folder or one combined) | FDR filtered by FragPipe; decoys and contaminants removed; RT converted from seconds to minutes; Hyperscore, Expectation, Intensity … usable as properties |
| MSFragger (standalone) | one `<raw file>.tsv` per fraction – select all files | only rank 1 hits; **not FDR filtered** |
| MaxQuant | `msms.txt` or `evidence.txt` | reverse hits and contaminants removed |
| Sage | `results.sage.tsv` | targets, rank 1, spectrum q ≤ 0.01 |
| TopPIC (top-down) | `*_prsm_single.tsv` (one per fraction, e.g. `<run>/r_ms2_toppic_prsm_single.tsv`) | parameter block skipped; decoys removed and PrSMs filtered to spectrum-level q ≤ 0.01 (TARGET+DECOY searches); run = folder name if the file only names `r_ms2.msalign`; RT in seconds (TopFD) or minutes (FLASHDeconv) recognized; proteoforms with different modifications are counted separately |
| Any other table | tab / comma / semicolon separated | columns recognized by name (e.g. *Run*, *Sequence*, *Protein*, *RT*); otherwise a dialog asks which column is the raw file, sequence, protein, RT and charge |

Several files can be combined into one dataset (e.g. one file per fraction). With **Folder…** a folder is searched (with subfolders) for result files; a filter (e.g. `PLRP_highPH`) selects one fractionation series. In the *Fractions* tab, **Load…** also reads run tables with the columns *run*, *fraction*, *replicate*, *condition* (tab or comma separated). Internally all formats are converted to the same columns; every other numeric column of the file is available as a property in the analyses. The FragPipe, MSFragger, MaxQuant, Sage and TopPIC readers are based on the documented column layouts – please report files that are not read correctly.



## Graphical User Interface
<img src="Various/GUI.png" style="zoom:60%" alt="GUI"/>

The window is divided into the workflow on the left and the results on the right. Every analysis opens a new result tab with the (zoomable) plots and a table with the underlying numbers. Long calculations run in the background; messages appear in the log below the results. PSM and fasta files can also be dropped onto the window.

### 1 Data

| Name          | Description                                                  |
| ------------- | ------------------------------------------------------------ |
| Result file(s) | One or several P(r)SM tables (see [Input Data](#input-data)). |
| Format        | *Auto-detect* (default) or a fixed format; *Generic table* opens the column assignment. |
| Fasta file    | Fasta file used for the search (.fasta, .fa, .faa, .fas). Optional, only needed for the protein properties (mass, pI, GRAVY). Proteins are found by accession (`P12345`), full id (`sp\|P12345\|NAME`) or protein group (`P1; P2`, first accession). |
| Name          | Name of the dataset used in figures and legends.             |
| Results       | Folder for exported tables and figures.                      |
| Add dataset   | Loads the dataset. Several datasets can be loaded and compared. |

### 2 Fractions

| Name             | Description                                                  |
| ---------------- | ------------------------------------------------------------ |
| Table            | One row per raw file. *Fraction*: name of the fraction (raw files with the same name are combined), *Replicate* and *Condition*: optional, used as filters. |
| Number fractions | Fraction names 1, 2, 3 … in the order of the raw files (needed for the orthogonality analysis). |
| Reset            | Raw file names as fraction names, no replicates/conditions.  |
| Load… / Save…    | Load or save the assignment as csv file.                     |
| Apply assignment | Applies the table to the datasets.                           |

### 3 Analysis

Select dataset, condition, replicate and the analysis type. A short description of every analysis is shown below the selection; if needed, a property (e.g. mass, XCorr, pI, GRAVY) or a peptide (searchable) is selected. *Save table and figures* writes the results (csv + png, 300 dpi) to the results folder.

### 4 Comparison

Select two datasets and the comparison type. *Statistics* adds a two sided t-test (stars: p ≤ 0.01 \*, ≤ 0.001 \*\*, ≤ 0.0001 \*\*\*) and Cohen's d for every fraction.

Datasets with different fractionations (e.g. 35 vs. 49 fractions) can be compared: all per-fraction comparisons use the fractions of both datasets (matched by fraction name, natural order); a fraction missing in one dataset counts as empty. Use *Number fractions* or a run table so that corresponding fractions get the same name.

### Result tabs

Every tab offers *Save figures…* (png, 300 dpi), *Export table…* (csv), and the matplotlib toolbar (zoom, pan, save as svg/pdf). Tables can be sorted by clicking on the column header.



## Datasets for Testing

Demo files are provided in `Datasets/`. The synthetic files are not part of the repository; create them once (the second command needs the first):

````powershell
$ python Datasets/make_demo_dataset_2.py
$ python Datasets/make_demo_other_formats.py
````

| File                     | Description                                                  |
| ------------------------ | ------------------------------------------------------------ |
| `DEMO_Dataset.txt`       | PSMs of a fractionated *M. mazei* sample (20 SEC fractions), exported from Proteome Discoverer. |
| `DEMO_FragPipe/`, `DEMO_MSFragger/`, `DEMO_TopPIC/` | **Synthetic** examples of the FragPipe, MSFragger and TopPIC layouts, created by `make_demo_other_formats.py` from the two Proteome Discoverer files (format test only, not real measured data). |
| `DEMO_Dataset_2.txt`     | **Synthetic** second dataset to try the comparison functions, created from `DEMO_Dataset.txt` by `make_demo_dataset_2.py` (subsample of the PSMs, some peptides removed or shifted by one fraction, RT and XCorr changed, additional tryptic peptides of the fasta file). Not real measured data. |
| `DEMO_FastaFile.fasta`   | Fasta file for both datasets.                                |

To try the comparison: add both PSM files as datasets, click *Number fractions* and *Apply assignment*, then use the *Comparison* tab.





## Output

### Dataset Analysis

Analysis of a data set involves analyzing the properties of the identified peptides/proteoforms or proteins for each fraction. This includes not only the number of identifications but also the overlap between fractions and all properties that Proteome Discoverer provides as output (such as molecular mass, delta M, Xcorr) and the GRAVY score and isoelectric point. Thereby, the distribution of a selected property for the different fractions is shown as a boxplot diagram. In addition, the number of unique identifications in a given number of fractions can be determined. In addition, the overall distribution of certain properties of all identifications can be displayed as a histogram. Furthermore, an orthogonality analysis modified for offline fractionation according to Gilar et al. (2005) is possible. 

<img src="Various\Results_Fraction_Identifications_AbsolutAndCummulative.png" style="zoom:100%" alt="GUI"/>

Figure: Number of identifications in the individual identifications. (A) Number of identfied P(r)SMs and Peptides/Proteoforms and (B) cumulative number of Peptides/Proteoforms and Protein groups identified.  



<img src="Various\Results_Fraction_Overlap_PeptideAndProtein.png" style="zoom:100%" alt="GUI"/>

Figure: Overlap of identified (A) peptides and (B) proteins in the individual fractions. 



<img src="Various\Results_Fraction_PeptideMass.png" style="zoom:100%" alt="GUI"/>

Figure: Mass distribution of all individual fractions. 

<img src="Various\Results_All_Mass.png" style="zoom:90%" alt="GUI"/>

Figure: Mass distribution of all identifications. 



<img src="Various\Results_Fraction_UniquePeptideInFractions.png" style="zoom:85%" alt="GUI"/>

Figure: Number of peptides identified in one to ten different fractions. 

<img src="Various\Results_Fraction_Elution_Peptides.png" style="zoom:85%" alt="GUI"/>

Figure: Number of PSMs identified for the peptide RLEGSTIMDKDQVAIPLDRK identified in the individual fractions. 



<img src="Various\Results_Fraction_Orthogonality.png" style="zoom:85%" alt="GUI"/>

Figure: Orthogonality analysis between first dimension (offline fractionation) and second dimension (online LC-MS/MS). Berechnung der Orthogonalität nach Gilar et al. (2005). 

Note: the orthogonality is O = (occupied bins − n) / (0.63 · n²) with n = number of fractions (Gilar et al. 2005); 0.63 is the coverage expected for randomly distributed peaks. With very many identifications almost every bin is occupied, so values above 100 % (up to about 159 %) are possible and do not indicate an error.





### Comparison of Two Datasets



<img src="Various\Results_Comparison_Fraction_Identifications_Proteins.png" style="zoom:85%" alt="GUI"/>

Figure: Comparison of identified proteins in individual fraction of two different datasets. 





<img src="Various\Results_Comparison_Fraction_PeptideMass.png" style="zoom:85%" alt="GUI"/>

Figure: Comparison of the mass distribution in individual fraction of two different datasets. 



<img src="Various\Results_Comparison_All_Mass_AbsolutAndDensity.png" style="zoom:85%" alt="GUI"/>



Figure: Comparison of the mass distribution of all identifications of two different datasets. (A) Density plot, (B) absolut numbers



<img src="Various\Results_Comparison_Fraction_ElutionDifference.png" style="zoom:85%" alt="GUI"/>

Figure: Elution difference of peptides identified in two datasets. 



<img src="Various\Results_Comparison_Overlap_PeptideAndProtein_Venny.png" style="zoom:30%" alt="GUI"/>

Figure: Overlap of identified (A) peptides and (B) proteins in two different datasets. 





<img src="Various\Results_Comparison_2ndDimension_Orthogonality_both_Correlation.png" style="zoom:25%" alt="GUI"/>



Figure: Orthogonality of the LC-MS/MS dimension between two datasets. 



<img src="Various\Results_Comparison_MultipleDatasets_PeptideMass.png" style="zoom:85%" alt="GUI"/>

Figure: Comparison of the mass distribution in individual fraction of all loaded datasets. 







## Referencs

Gilar, M.; Olivova, P.; Daly, A. E.; Gebler, J. C. Orthogonality of Separation in Two-Dimensional Liquid Chromatography. Anal. Chem. 2005, 77 (19), 6426–6434.



## Changelog

Jan, 2022: First Release.

Jun, 2022: Comparison of two datasets possible. 

Dez, 2022: Graphical User Interface. 

Mar, 2023: Minor bugfixes. 

Dec, 2026: New graphical user interface (embedded plots, result tables, background processing), all analyses available in the GUI, bug fixes, compatibility with current pandas/seaborn, tests. Input from FragPipe/MSFragger, MaxQuant, Sage, TopPIC and generic tables, several files per dataset, folder search and run tables. Comparison of datasets with different fractionations. Code simplified.



## How to cite 





## License 

 



