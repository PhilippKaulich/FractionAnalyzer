# -*- coding: utf-8 -*-
"""
Created on Thu Aug 12 21:32:12 2021

@author: Phili
"""

from ProteomicTools import ProteomicTools
from Bio import SeqIO


class ReadFastaFile:
    def __init__(self):
        self.ProteomicTools = ProteomicTools()

    @staticmethod
    def _accession_from_id(record_id: str) -> str:
        """UniProt ids look like 'sp|P12345|NAME_HUMAN'; other databases
        often use the plain accession as id."""
        parts = record_id.split("|")
        return parts[1] if len(parts) >= 2 else parts[0]

    def read_fasta_file(self, fasta_file: str) -> dict:
        """Return {accession: sequence}."""
        fasta_dict = {}
        with open(fasta_file) as handle:
            for fasta in SeqIO.parse(handle, "fasta"):
                fasta_dict[self._accession_from_id(fasta.id)] = str(fasta.seq)
        return fasta_dict

    def find_accession(self, fasta_dict: dict, protein: str):
        """Key of `protein` in fasta_dict or None. Accepts accessions,
        full ids ('sp|P12345|NAME' or 'xx|P12345') and protein groups
        ('P1; P2', the first accession represents the group)."""
        first = str(protein).split(";")[0].strip()
        for key in (protein, first, self._accession_from_id(first)):
            if key in fasta_dict:
                return key
        return None

    def analyze_protein(self, fasta_dict: dict, accession: str):
        sequence = fasta_dict[accession]
        mass = self.ProteomicTools.calculate_mass(sequence)
        pI = self.ProteomicTools.calculate_pI(sequence)
        gravy = self.ProteomicTools.calculate_gravy(sequence)
        return sequence, mass, pI, gravy
