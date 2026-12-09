#!/usr/bin/env python3
"""Nuclear 1-kb bins with a higher BRD than the mitogenome (mean of its bins), by functional class.

Stand-alone version of Figure 3a, b (drawn by fig3_top_bins.stacked).

usage: fig_above_mito_classes.py above_mito_function.tsv OUT.png [OUT_summary.tsv]
"""
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd

import species_data as sd
from fig3_top_bins import legend_handles, stacked


def main():
    f = pd.read_csv(sys.argv[1], sep='\t')
    sd.style(plt)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 3.2), gridspec_kw=dict(wspace=0.35))
    summ = stacked(a1, a2, f, sd.CODES)
    sd.panel_letter(a1, 'a', x=-0.2, y=1.03)
    sd.panel_letter(a2, 'b', x=-0.2, y=1.03)
    fig.legend(handles=legend_handles(set(f.func)), loc='lower center', ncol=4, frameon=False, fontsize=6.5)
    fig.subplots_adjust(left=0.09, right=0.98, top=0.88, bottom=0.3)
    fig.savefig(sys.argv[2], dpi=300, facecolor='white')
    if len(sys.argv) > 3:
        summ.to_csv(sys.argv[3], sep='\t')
    print(summ.to_string())


if __name__ == '__main__':
    main()
