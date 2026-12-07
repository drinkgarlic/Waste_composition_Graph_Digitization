#!/usr/bin/env python3
"""Figures for the README (drawn from the digitized data; the published figure itself is not reproduced).

    python figures/make_figures.py   ->  figures/monthly_overview.png, figures/validation_summary.png
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
P = lambda *p: os.path.join(ROOT, *p)
INK, INK2, GRID, BLUE, ORANGE = '#1f1f1f', '#5a5a57', '#e6e5e1', '#2a78d6', '#eb6834'
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': '#b9b8b2', 'axes.labelcolor': INK2, 'xtick.color': INK2,
                     'ytick.color': INK2, 'axes.titlecolor': INK, 'axes.titlesize': 9.5, 'axes.titleweight': 'bold'})


def overview():
    d = pd.read_csv(P('data', 'pohang_fw_monthly.csv'))
    dic = pd.read_csv(P('data', 'data_dictionary.csv')).set_index('column')
    cols = ['TS_g_per_L', 'VS_g_per_L', 'MC_pct_wet', 'COD_g_per_L', 'SCOD_g_per_L', 'TVFAs_g_per_L',
            'Carbohydrate_pct_VS', 'Protein_pct_VS', 'Lipid_pct_VS', 'CN_gCOD_per_gTKN', 'pH', 'TAN_g_per_L',
            'GHV_kcal_per_g_wet', 'BMP_COD_mLCH4_per_gCOD', 'BMP_VS_mLCH4_per_gVS', 'Rm_mLCH4_per_gCOD_per_d']
    fig, axs = plt.subplots(4, 4, figsize=(12, 9.6), dpi=160, sharex=True)
    x = np.arange(12)
    for ax, c in zip(axs.flat, cols):
        y = d[c].values
        src = 'Table 2' if c.startswith(('BMP', 'Rm')) else 'Fig. 1'
        col = ORANGE if src == 'Table 2' else BLUE
        ax.plot(x, y, color=col, lw=1.6, marker='o', ms=4.5, mfc='white', mew=1.4, zorder=3)
        name = c.split('_')[0]
        ax.set_title(f"{name}  [{dic.loc[c, 'unit']}]", loc='left')
        ax.grid(axis='y', color=GRID, lw=0.7)
        for s in ('top', 'right'):
            ax.spines[s].set_visible(False)
        ax.tick_params(length=0)
        lo, hi = np.nanmin(y), np.nanmax(y)
        ax.margins(y=0.18)
        flag = d['notes'].fillna('').str.contains(c)
        if flag.any():
            ax.plot(x[flag], y[flag], ls='none', marker='o', ms=8, mfc='none', mec=INK2, mew=0.8, zorder=2)
    for ax in axs[-1]:
        ax.set_xticks(x); ax.set_xticklabels([m[0] for m in d['month']])
    fig.suptitle('Pohang food waste, monthly means (Nov 2020 - Oct 2021): digitized from Park et al. (2022) Fig. 1 (blue) and Table 2 (orange)',
                 x=0.01, ha='left', fontsize=10.5, color=INK)
    fig.text(0.01, 0.005, 'Open ring = value read with reduced precision (see notes column). October has no BMP test.',
             fontsize=8.5, color=INK2)
    fig.tight_layout(rect=(0, 0.02, 1, 0.97))
    fig.savefig(P('figures', 'monthly_overview.png'), facecolor='white')
    plt.close(fig)


def validation():
    ck = pd.read_csv(P('validation', 'validation_checks.csv'))
    s = ck[ck.group.isin(['C', 'D', 'E'])].copy()
    num = pd.to_numeric(s['difference'], errors='coerce')
    tol = pd.to_numeric(s['tolerance'], errors='coerce')
    s['z'] = num / tol
    s = s[(tol > 0)].dropna(subset=['z'])
    s['label'] = s['id'] + '  ' + (s['item'].str.replace(' mean of the 20 samples', ', annual mean (n = 20)', regex=False)
                                    .str.replace(' mean of ', ' ', regex=False).str.slice(0, 46))
    order = {'C': 0, 'D': 1, 'E': 2}
    s = s.sort_values(by=['group', 'id'], key=lambda c: c.map(order) if c.name == 'group' else c).reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(8.2, 0.21 * len(s) + 1.3), dpi=160)
    y = np.arange(len(s))[::-1]
    ax.axvspan(-1, 1, color='#eef4fb', zorder=0)
    ax.axvline(0, color='#b9b8b2', lw=0.8, zorder=1)
    ok = s.status == 'PASS'
    ax.scatter(s.z[ok], y[ok], s=22, color=BLUE, zorder=3, label='PASS')
    ax.scatter(s.z[~ok], y[~ok], s=30, color=ORANGE, marker='D', zorder=3, label='not reproduced')
    ax.set_yticks(y); ax.set_yticklabels(s.label, fontsize=7.2)
    ax.set_xlabel('(digitized - paper) / tolerance      tolerance = 1 % of the axis span')
    ax.set_xlim(-6, 6)
    for xx, t in [(-1, '-1'), (1, '+1')]:
        ax.text(xx, y.max() + 1.1, t, ha='center', fontsize=7.5, color=INK2)
    for s_ in ('top', 'right', 'left'):
        ax.spines[s_].set_visible(False)
    ax.tick_params(length=0)
    ax.legend(loc='lower right', frameon=False, fontsize=8)
    ax.set_title('Digitized values against the numbers printed in the paper (groups C, D, E)', loc='left')
    fig.tight_layout()
    fig.savefig(P('figures', 'validation_summary.png'), facecolor='white')
    plt.close(fig)


if __name__ == '__main__':
    overview(); validation()
    print('figures/monthly_overview.png, figures/validation_summary.png')
