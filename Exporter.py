# -*- coding: utf-8 -*-
"""
Created on Fri Dec 16 20:00:03 2022

@author: Phili
"""

import os

import pandas as pd


class Exporter:
    def __init__(self, save_path):
        self.save_path = save_path or "."

    def _path(self, file_name, extension=".csv"):
        os.makedirs(self.save_path, exist_ok=True)
        if not os.path.splitext(file_name)[1]:
            file_name += extension
        return os.path.join(self.save_path, file_name)

    def export_dataframe(self, df, file_name):
        path = self._path(file_name)
        df.to_csv(path)
        return path

    def export_list(self, l, file_name):
        path = self._path(file_name)
        pd.DataFrame(data={" ": l}).to_csv(path, sep=",", index=False)
        return path

    def export_list_of_lists(self, ll, file_name, column_names=None):
        """Export lists of different length as columns (padded with blanks).
        The input lists are not modified."""
        if not ll:
            return None
        if not column_names:
            column_names = list(range(len(ll)))
        maximal_number_elements = max(len(l) for l in ll)
        data = {name: list(l) + [""] * (maximal_number_elements - len(l))
                for name, l in zip(column_names, ll)}
        path = self._path(file_name)
        pd.DataFrame(data=data).to_csv(path, sep=",", index=False)
        return path

    def export_dict(self, d, file_name):
        path = self._path(file_name)
        pd.DataFrame(data=list(d.items())).to_csv(path, sep=",", index=False,
                                                  header=False)
        return path
