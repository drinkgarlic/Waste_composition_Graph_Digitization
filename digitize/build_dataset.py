#!/usr/bin/env python3
"""Assemble the monthly dataset from the digitized Fig. 1 points and the transcribed Table 2.

    python digitize/build_dataset.py      ->  data/pohang_fw_monthly.csv, data/data_dictionary.csv

No PDF needed: reads data/fig1_digitized_long.csv and data/table2_bmp.csv.
"""
import os
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = lambda *p: os.path.join(ROOT, 'data', *p)

MONTHS = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', 'Oct', 'Nov', 'Dec']
# sampling: Nov 2020 - Oct 2021, every 15.4 d on average; one sample only in Feb, Apr, Jul and Aug (p.269)
N_SAMPLES = {m: (1 if m in ('Feb', 'Apr', 'Jul', 'Aug') else 2) for m in MONTHS}
SAMPLED = {m: (f'2020-{i + 1:02d}' if i >= 10 else f'2021-{i + 1:02d}') for i, m in enumerate(MONTHS)}
SEASON = {'Jan': 'winter', 'Feb': 'winter', 'Mar': 'spring', 'Apr': 'spring', 'May': 'spring', 'Jun': 'summer',
          'Jul': 'summer', 'Aug': 'summer', 'Sep': 'fall', 'Oct': 'fall', 'Nov': 'winter', 'Dec': 'winter'}

# variable in the long file -> (column, unit, decimals, description)
COLS = {
    'TS':           ('TS_g_per_L',               'g/L',           1, 'total solids'),
    'VS':           ('VS_g_per_L',               'g/L',           1, 'volatile solids'),
    'MC':           ('MC_pct_wet',               '% (w/w, wet)',  2, 'moisture content'),
    'COD':          ('COD_g_per_L',              'g/L',           1, 'chemical oxygen demand'),
    'SCOD':         ('SCOD_g_per_L',             'g/L',           1, 'soluble COD'),
    'Carbohydrate': ('Carbohydrate_pct_VS',      '% (w/w, VS)',   2, 'carbohydrate content'),
    'Protein':      ('Protein_pct_VS',           '% (w/w, VS)',   2, 'protein content'),
    'Lipid':        ('Lipid_pct_VS',             '% (w/w, VS)',   2, 'lipid content'),
    'CN':           ('CN_gCOD_per_gTKN',         'g COD/g TKN',   2, 'carbon/nitrogen ratio (C as COD, N as TKN)'),
    'GHV':          ('GHV_kcal_per_g_wet',       'kcal/g (wet)',  3, 'gross heat value, wet weight basis'),
    'pH':           ('pH',                       '-',             2, 'pH'),
    'TVFAs':        ('TVFAs_g_per_L',            'g/L',           2, 'total volatile fatty acids'),
    'TAN':          ('TAN_g_per_L',              'g/L',           3, 'total ammonia nitrogen (as N; g N/L in the final report)'),
}
PANEL = {'a': 'Fig. 1(a)', 'b': 'Fig. 1(b)', 'c': 'Fig. 1(c)', 'd': 'Fig. 1(d)', 'e': 'Fig. 1(e)', 'f': 'Fig. 1(f)'}


def build():
    pts = pd.read_csv(D('fig1_digitized_long.csv'))
    t2 = pd.read_csv(D('table2_bmp.csv'))
    out = pd.DataFrame({'month': MONTHS, 'month_no': range(1, 13)})
    out['sampled'] = out['month'].map(SAMPLED)
    out['season'] = out['month'].map(SEASON)
    out['n_samples'] = out['month'].map(N_SAMPLES)
    notes = {m: [] for m in MONTHS}
    dic = [dict(column='month', unit='-', description='calendar month of sampling', source='', basis='', resolution_per_px=''),
           dict(column='month_no', unit='-', description='1-12', source='', basis='', resolution_per_px=''),
           dict(column='sampled', unit='YYYY-MM', description='year and month of sampling (Nov 2020 - Oct 2021)', source='p.269', basis='', resolution_per_px=''),
           dict(column='season', unit='-', description='season as drawn on top of Fig. 1', source='Fig. 1', basis='', resolution_per_px=''),
           dict(column='n_samples', unit='-', description='samples behind the monthly mean (20 in total)', source='p.269', basis='', resolution_per_px='')]
    for var, (col, unit, dec, desc) in COLS.items():
        s = pts[pts.variable == var].set_index('month')
        out[col] = out['month'].map(s['value']).round(dec)
        r = s.iloc[0]
        dic.append(dict(column=col, unit=unit, description=f'{desc}, monthly mean',
                        source=f"{PANEL[r.panel]} {'bar' if r.kind == 'bar' else 'marker'}, {r.axis} axis",
                        basis='raw food waste as collected (before pre-treatment)',
                        resolution_per_px=f'{r.value_per_px:.4g} {unit}'))
        for m, row in s.iterrows():
            q = str(row.quality_name)
            if 'cap-covered' in q:
                notes[m].append(f'{col}: bar top under an error-bar cap, whole-pixel precision')
            if 'hidden by marker' in q:
                notes[m].append(f'{col}: bar top hidden behind the C/N marker, +-{row.quality * row.value_per_px:.1f} {unit}')
    for c, unit, desc in [('BMP_COD_mLCH4_per_gCOD', 'mL CH4/g COD', 'ultimate methane yield, COD basis (modified Gompertz)'),
                          ('BMP_VS_mLCH4_per_gVS', 'mL CH4/g VS', 'ultimate methane yield, VS basis (calculated in the paper from the COD basis)'),
                          ('Rm_mLCH4_per_gCOD_per_d', 'mL CH4/g COD/d', 'maximum methane production rate'),
                          ('R2', '-', 'fit of the modified Gompertz model')]:
        out[c] = out['month'].map(t2.set_index('month')[c])
        dic.append(dict(column=c, unit=unit, description=desc + '; one BMP sample per month, none in October',
                        source='Table 2 (transcribed)', basis='', resolution_per_px='as printed'))
    out['notes'] = out['month'].map(lambda m: '; '.join(notes[m]))
    dic.append(dict(column='notes', unit='-', description='points measured with reduced precision', source='', basis='', resolution_per_px=''))
    out.to_csv(D('pohang_fw_monthly.csv'), index=False)
    pd.DataFrame(dic).to_csv(D('data_dictionary.csv'), index=False)
    print(f'data/pohang_fw_monthly.csv: {out.shape[0]} months x {out.shape[1]} columns')
    return out


if __name__ == '__main__':
    build()
