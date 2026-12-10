# -*- coding: utf-8 -*-
"""
Created on Wed Nov 10 21:46:25 2021

@author: Phili
"""

from collections import Counter
import statistics
import math
import os
import re


class MyTools:
    # ------------------------------------------------------------------
    # Conversion helpers
    # ------------------------------------------------------------------
    @staticmethod
    def to_float(value):
        """Convert a value (also strings with a decimal comma) to float."""
        if isinstance(value, (int, float)):
            return float(value)
        return float(str(value).strip().replace(",", "."))

    @staticmethod
    def to_float_list(values):
        return [MyTools.to_float(v) for v in values]

    @staticmethod
    def natural_sort_key(text):
        """Sort key so that 'f_2' comes before 'f_10'."""
        return [int(part) if part.isdigit() else part.lower()
                for part in re.split(r"(\d+)", str(text))]

    @staticmethod
    def fraction_union(*name_lists):
        """All fraction names of several datasets (as text, natural order).
        Comparisons of datasets with different fractionations use this
        union; a fraction missing in one dataset counts as empty."""
        names = {str(name) for names in name_lists for name in names}
        return sorted(names, key=MyTools.natural_sort_key)

    @staticmethod
    def short_labels(names):
        """Remove the common prefix/suffix of file names for axis labels,
        e.g. ['run_frac07.raw', 'run_frac10.raw'] -> ['07', '10'].
        Numbers are never cut in half; falls back to the full names."""
        names = [str(n) for n in names]
        if len(names) < 2:
            return names
        prefix = os.path.commonprefix(names)
        suffix = os.path.commonprefix([n[::-1] for n in names])[::-1]
        while prefix and prefix[-1].isdigit():
            prefix = prefix[:-1]
        while suffix and suffix[0].isdigit():
            suffix = suffix[1:]
        short = []
        for n in names:
            core = n[len(prefix):len(n) - len(suffix)]
            core = core.strip("_-. ")
            if not core or len(prefix) + len(suffix) > len(n):
                return names
            short.append(core)
        if len(set(short)) != len(set(names)):
            return names
        return short

    def string_is_number(self, string):
        """True for ints/floats incl. negative, exponent and decimal comma."""
        if string is None:
            return False
        try:
            value = self.to_float(string)
        except (TypeError, ValueError):
            return False
        return not math.isnan(value)

    # ------------------------------------------------------------------
    # Statistics
    # ------------------------------------------------------------------
    def calculate_cohens_d(self, l1, l2):
        """Cohen's d with pooled standard deviation.

        Returns 0 if it cannot be computed (fewer than two values in a group
        or zero pooled standard deviation)."""
        l1, l2 = self.to_float_list(l1), self.to_float_list(l2)
        n_l1, n_l2 = len(l1), len(l2)
        if n_l1 < 2 or n_l2 < 2:
            return 0
        std_l1 = statistics.stdev(l1)
        std_l2 = statistics.stdev(l2)
        std = math.sqrt(((n_l1 - 1) * std_l1**2 + (n_l2 - 1) * std_l2**2)
                        / (n_l1 + n_l2 - 2))
        if std == 0:
            return 0
        return (statistics.mean(l2) - statistics.mean(l1)) / std

    def calculate_overlap_coefficient(self, l1, l2):
        s1, s2 = set(l1), set(l2)
        minimal_length = min(len(s1), len(s2))
        if minimal_length == 0:
            return 0
        return len(s1 & s2) / minimal_length

    def calculate_overlap(self, l1, l2):
        s1, s2 = set(l1), set(l2)
        overlap = s1 & s2
        return list(s1 - overlap), list(s2 - overlap), list(overlap)

    # ------------------------------------------------------------------
    # Misc
    # ------------------------------------------------------------------
    def extract_most_abundant_in_dataframe(self, df, column, topn):
        most_abundant_elements = Counter(df[column]).most_common(topn)
        if not most_abundant_elements:
            return [], []
        keys, values = zip(*most_abundant_elements)
        return list(keys), list(values)
