#!/usr/bin/env python3
"""Check the digitized dataset against everything the paper states in numbers.

    python validation/validate.py   ->  validation/validation_checks.csv, validation/validation_report.md

Tolerance: 1 % of the axis span of the panel the variable was read from (about 2-5 pixels), the usual
accuracy quoted for manual figure digitizing. Table 1 means are means over the 20 samples, so the months are
weighted by the samples taken (Feb, Apr, Jul, Aug: 1 sample; other months: 2). For the seasonal and cluster
means in the text the paper does not say how it averaged, so the sample-weighted and the plain mean of the
months are both reported and the closer one is used.

Groups
    A  calibration of every value axis (tick fit, month slots)
    B  marker template-match scores
    C  monthly values stated in the text
    D  annual means of Table 1 (n = 20)
    E  seasonal / cluster means stated in the text
    F  SCOD/COD ratio ranges stated in the text
    G  physical consistency (VS <= TS, SCOD <= COD, C + P + L <= 100 % VS)
    H  transcription of Table 2 (its Avg. and Stdev. rows)
    I  the earlier digitization, used as simulator input and printed in the final report (Appendix III)
    J  the seasonal table of the final report: rebuilt from its own monthly table, compared with the
       paper's text, and rebuilt from this dataset (-> validation/report_appendix3_seasonal_rebuilt.csv)
"""
import json, os
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
P = lambda *p: os.path.join(ROOT, *p)
MONTHS = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', 'Oct', 'Nov', 'Dec']
VAR2COL = {'TS': 'TS_g_per_L', 'VS': 'VS_g_per_L', 'MC': 'MC_pct_wet', 'COD': 'COD_g_per_L', 'SCOD': 'SCOD_g_per_L',
           'Carbohydrate': 'Carbohydrate_pct_VS', 'Protein': 'Protein_pct_VS', 'Lipid': 'Lipid_pct_VS',
           'CN': 'CN_gCOD_per_gTKN', 'GHV': 'GHV_kcal_per_g_wet', 'pH': 'pH', 'TVFAs': 'TVFAs_g_per_L', 'TAN': 'TAN_g_per_L'}


def load():
    d = pd.read_csv(P('data', 'pohang_fw_monthly.csv')).set_index('month')
    cfg = json.load(open(P('digitize', 'config_fig1.json'), encoding='utf-8'))
    tol, unit = {}, {}
    for pan in cfg['panels'].values():
        for s in pan['bars'] + pan['markers']:
            ax = pan['axes'][s['axis']]
            tol[s['var']] = 0.01 * (ax['max'] - ax['min'])
            unit[s['var']] = ax['unit']
    return d, cfg, tol, unit


def wmean(d, col, months):
    n = d.loc[months, 'n_samples'].astype(float)
    return float((d.loc[months, col] * n).sum() / n.sum()), float(d.loc[months, col].mean()), int(n.sum())


SEASONS = {'winter': ['Nov', 'Dec', 'Jan', 'Feb'], 'spring': ['Mar', 'Apr', 'May'], 'summer': ['Jun', 'Jul', 'Aug'],
           'fall': ['Sep', 'Oct']}


def seasonal(m):
    """the rule of the report's seasonal table: plain mean of the months, ratios as mean of the monthly ratios"""
    m = m.copy()
    m['VS_TS_pct'] = 100 * m['VS_g_per_L'] / m['TS_g_per_L']
    m['SCOD_COD_pct'] = 100 * m['SCOD_g_per_L'] / m['COD_g_per_L']
    m['COD_VS_g_per_g'] = m['COD_g_per_L'] / m['VS_g_per_L']
    cols = ['TS_g_per_L', 'VS_g_per_L', 'VS_TS_pct', 'COD_g_per_L', 'SCOD_g_per_L', 'SCOD_COD_pct', 'COD_VS_g_per_g', 'pH',
            'TAN_g_per_L', 'Carbohydrate_pct_VS', 'Protein_pct_VS', 'Lipid_pct_VS', 'BMP_VS_mLCH4_per_gVS']
    return pd.DataFrame({se: m.loc[ms, cols].mean() for se, ms in SEASONS.items()})


def run():
    d, cfg, tol, unit = load()
    checks = []

    def add(group, cid, item, expected, found, diff, tol_, status, note=''):
        checks.append(dict(group=group, id=cid, item=item, paper=expected, digitized=found, difference=diff,
                           tolerance=tol_, status=status, note=note))

    # A calibration
    cal = pd.read_csv(P('data', 'fig1_calibration.csv'))
    for _, r in cal.iterrows():
        res_px = r.max_tick_residual / r.value_per_px
        add('A', f'A-{r.panel}{r.axis[0]}', f'Fig. 1({r.panel}) {r.axis} axis: {r.n_ticks} ticks, {r.axis_min}-{r.axis_max} {r.unit}',
            'linear', f'max tick residual {res_px:.2f} px', round(res_px, 2), 1.0, 'PASS' if res_px <= 1.0 else 'FAIL',
            f'{r.value_per_px:.4g} {r.unit} per px')
    for p in cal.panel.unique():
        c = cal[cal.panel == p].dropna(subset=['month_slot_max_dev_px'])
        if len(c):
            dv, nf = c['month_slot_max_dev_px'].iloc[0], int(c['month_ticks_found'].iloc[0])
            add('A', f'A-{p}x', f'Fig. 1({p}) month slots vs. category ticks', '12 equal slots',
                f'{nf}/13 ticks found, max deviation {dv:.1f} px', round(dv, 1), 3.0, 'PASS' if dv <= 3 else 'FAIL',
                'months are read +-5 px around the slot centre' + ('' if nf == 13 else '; a dashed season line hides the missing tick'))

    # B marker scores
    pts = pd.read_csv(P('data', 'fig1_digitized_long.csv'))
    for v, g in pts[pts.kind == 'marker'].groupby('variable', sort=False):
        mn = g.quality.min()
        add('B', f'B-{v}', f'{v} markers: template match', '>= 0.60', f'min {mn:.2f} ({g.loc[g.quality.idxmin(), "month"]})',
            round(mn, 2), 0.6, 'PASS' if mn >= 0.6 else 'FAIL')

    sv = pd.read_csv(P('data', 'paper_stated_values.csv'))
    for _, s in sv[sv.used_in_check == 'yes'].iterrows():
        months = [m for m in str(s.months).split(';') if m in MONTHS]
        v = s.variable
        if s.kind == 'value':
            col = VAR2COL[v]; x = float(d.loc[months[0], col]); dd = x - s.value
            add('C', s.id, f'{v} {months[0]}', s.value, x, round(dd, 3), tol[v], 'PASS' if abs(dd) <= tol[v] else 'FAIL', s.quote_ko)
        elif s.kind == 'range':
            col = VAR2COL[v]; xs = d.loc[months, col]
            out = xs[(xs < s.low - tol[v]) | (xs > s.high + tol[v])]
            edge = max(float((s.low - xs).max()), float((xs - s.high).max()), 0.0)
            add('C', s.id, f'{v} {"/".join(months)} within {s.low}-{s.high}', f'{s.low}-{s.high}',
                f'{xs.min():.2f}-{xs.max():.2f}', round(edge, 3), tol[v], 'PASS' if out.empty else 'FAIL',
                s.quote_ko + ('' if out.empty else f' | outside: {", ".join(out.index)}'))
        elif s.kind == 'sample_mean':
            col = VAR2COL[v]
            if s.months == 'all':                       # Table 1: explicitly a mean over the 20 samples
                w, u, n = wmean(d, col, MONTHS)
                dd = w - s.value
                note = f'{n} samples (months weighted by samples taken)'
                if v == 'Carbohydrate':
                    note += ('; every other carbohydrate check (text values for Jan, Feb, Jun-Jul, Nov and the cluster '
                             'means) agrees within 0.2 % VS, so a uniform reading error of this size is unlikely')
                add('D', s.id, f'{v} mean of the 20 samples', s.value, round(w, 3), round(dd, 3), tol[v],
                    'PASS' if abs(dd) <= tol[v] else 'FAIL', note)
                continue
            # seasonal (p.271-273) and cluster (p.274) means: the paper does not say how they were averaged,
            # so both the sample-weighted and the plain mean of the monthly values are tried
            trials = [('sample-weighted', months, wmean(d, col, months)[0]),
                      ('plain mean of months', months, wmean(d, col, months)[1])]
            cluster = '274' in str(s.source)
            if cluster and 'May' in months:             # see README: the numbers fit Jun-Oct, i.e. May left out
                m2 = [m for m in months if m != 'May']
                trials.append(('plain mean of months without May', m2, float(d.loc[m2, col].mean())))
            best = min(trials, key=lambda t: abs(t[2] - s.value))
            dd = best[2] - s.value
            note = '; '.join(f'{name} {val:.4g}' for name, _, val in trials)
            note += f' | best: {best[0]} ({"/".join(best[1])})'
            if v == 'COD' and abs(s.value - 229.86) < 1e-6:
                note += ' | 229.86 is also the June BMP value of Table 2'
            add('E', s.id, f'{v} mean of {"/".join(months)}', s.value, round(best[2], 3), round(dd, 3), tol[v],
                'PASS' if abs(dd) <= tol[v] else 'FAIL', note)
        elif s.kind == 'ratio_range':
            r = 100 * d.loc[months, 'SCOD_g_per_L'] / d.loc[months, 'COD_g_per_L']
            t = 1.0
            out = r[(r < s.low - t) | (r > s.high + t)]
            add('F', s.id, f'SCOD/COD {"/".join(months)}', f'{s.low}-{s.high} %', f'{r.min():.1f}-{r.max():.1f} %',
                round(max(float((s.low - r).max()), float((r - s.high).max()), 0.0), 2), t,
                'PASS' if out.empty else 'FAIL', s.quote_ko)
        elif s.kind == 'greater':
            a, b = s.months.split('>')
            wa = wmean(d, VAR2COL[v], a.split(';'))[0]; wb = wmean(d, VAR2COL[v], b.split(';'))[0]
            add('C', s.id, f'{v} winter mean > summer mean', 'winter > summer', f'{wa:.2f} vs {wb:.2f}', round(wa - wb, 2), 0,
                'PASS' if wa > wb else 'FAIL', s.quote_ko)
        elif s.kind in ('table_mean', 'table_std'):
            t2 = pd.read_csv(P('data', 'table2_bmp.csv'))[v]
            x = t2.mean() if s.kind == 'table_mean' else t2.std(ddof=1)
            add('H', s.id, f'Table 2 {v} {"Avg." if s.kind == "table_mean" else "Stdev."}', s.value, round(x, 3),
                round(x - s.value, 3), 0.01, 'PASS' if abs(x - s.value) <= 0.01 else 'FAIL', f'n = {len(t2)} months')

    # G physical consistency
    vs_ts = d.VS_g_per_L / d.TS_g_per_L
    add('G', 'G-1', 'VS <= TS, every month', 'VS/TS <= 1', f'{vs_ts.min():.3f}-{vs_ts.max():.3f}', round(vs_ts.max() - 1, 3), 0,
        'PASS' if (vs_ts <= 1).all() else 'FAIL')
    sc = d.SCOD_g_per_L / d.COD_g_per_L
    add('G', 'G-2', 'SCOD <= COD, every month', 'SCOD/COD <= 1', f'{sc.min():.3f}-{sc.max():.3f}', round(sc.max() - 1, 3), 0,
        'PASS' if (sc <= 1).all() else 'FAIL')
    cpl = d.Carbohydrate_pct_VS + d.Protein_pct_VS + d.Lipid_pct_VS
    t3 = 3 * tol['Carbohydrate']
    add('G', 'G-3', 'carbohydrate + protein + lipid <= 100 % VS, every month', '<= 100', f'{cpl.min():.1f}-{cpl.max():.1f} ({cpl.idxmax()})',
        round(cpl.max() - 100, 2), t3, 'PASS' if (cpl <= 100 + t3).all() else 'FAIL',
        'the three are measured separately (phenol-sulfuric, TKN, Bligh-Dyer), so the sum is not forced to 100; '
        'with the paper\'s own May values (protein 51.49, lipid 18.96) the May sum is already '
        f'{d.loc["May", "Carbohydrate_pct_VS"] + 51.49 + 18.96:.1f}')

    # I earlier digitization: simulator workbook = monthly table of the final report (Appendix III)
    ref = pd.read_csv(P('validation', 'reference', 'simulator_input_table1.csv'), comment='#').set_index('month')
    rep = pd.read_csv(P('validation', 'reference', 'report_appendix3_monthly.csv'), comment='#').set_index('month')
    same = max(float((rep.loc[MONTHS, c] - ref.loc[MONTHS, c]).abs().max()) for c in ref.columns)
    add('I', 'I-0', 'final report Appendix III monthly table = simulator workbook (10 shared columns)', 'identical',
        f'max |diff| {same:g}', same, 0, 'PASS' if same == 0 else 'DIFFERS',
        'so every comparison below applies to both')
    t2 = pd.read_csv(P('data', 'table2_bmp.csv')).set_index('month')
    bmp_cols = ['BMP_COD_mLCH4_per_gCOD', 'BMP_VS_mLCH4_per_gVS', 'Rm_mLCH4_per_gCOD_per_d']
    tm = [m for m in MONTHS if m in t2.index]
    dmax = max(float((rep.loc[tm, c] - t2.loc[tm, c]).abs().max()) for c in bmp_cols)
    add('I', 'I-BMP', 'final report BMP and Rm columns vs. Table 2', 'identical', f'max |diff| {dmax:g} (11 months)', dmax, 0,
        'PASS' if dmax == 0 else 'DIFFERS', 'October in the report is the mean of September and November (marked *); the paper has no October test')
    inv = {c: v for v, c in VAR2COL.items()}
    for col in ref.columns:
        v = inv[col]
        dd = (d.loc[MONTHS, col] - ref.loc[MONTHS, col])
        worst = dd.abs().idxmax()
        big = dd[dd.abs() > tol[v]]
        add('I', f'I-{v}', f'{v}: this digitization vs. earlier values', 'earlier values',
            f'mean diff {dd.mean():+.3g}, max |diff| {dd.abs().max():.3g} ({worst})', round(float(dd.abs().max()), 3), tol[v],
            'PASS' if big.empty else 'DIFFERS',
            '' if big.empty else 'beyond tolerance: ' + ', '.join(f'{m} {ref.loc[m, col]} -> {d.loc[m, col]}' for m in big.index))

    # J seasonal table of the final report (Appendix III)
    seas = pd.read_csv(P('validation', 'reference', 'report_appendix3_seasonal.csv'), comment='#').set_index('variable')
    rebuilt_old = seasonal(rep.assign(BMP_VS_mLCH4_per_gVS=rep['BMP_VS_mLCH4_per_gVS'].where(rep.index != 'Oct')))
    rebuilt_new = seasonal(d)
    rtol = {'VS_TS_pct': 1.0, 'SCOD_COD_pct': 1.0, 'COD_VS_g_per_g': 0.02, 'BMP_VS_mLCH4_per_gVS': 0.5}
    vt = lambda c: rtol[c] if c in rtol else tol[inv[c]]
    raw = pd.read_csv(P('validation', 'reference', 'report_appendix3_seasonal.csv'), comment='#', dtype=str).set_index('variable')
    worst_round = 0.0
    for c in seas.index:
        for se in raw.columns:                   # half a unit of the last printed digit
            txt = raw.loc[c, se]
            dec = len(txt.split('.')[1]) if '.' in txt else 0
            worst_round = max(worst_round, abs(float(rebuilt_old.loc[c, se]) - float(txt.replace(',', ''))) / (0.5 * 10 ** -dec) - 1e-6)
    add('J', 'J-0', 'report seasonal table rebuilt from the report monthly table', 'same rule',
        'plain mean of the months; ratios as mean of monthly ratios; BMP without the October estimate',
        round(worst_round, 2), 1.0, 'PASS' if worst_round <= 1.0 else 'FAIL',
        'difference in units of the printed rounding; <= 1 means every cell is reproduced')
    pairs = {('TS_g_per_L', 'winter'): 'M-01', ('VS_g_per_L', 'winter'): 'M-02', ('TS_g_per_L', 'fall'): 'M-03',
             ('VS_g_per_L', 'fall'): 'M-04', ('SCOD_g_per_L', 'summer'): 'M-06', ('pH', 'winter'): 'M-07',
             ('TAN_g_per_L', 'winter'): 'M-08', ('TAN_g_per_L', 'summer'): 'M-09'}
    for (c, se), sid in pairs.items():
        pv = float(sv.loc[sv.id == sid, 'value'].iloc[0])
        r_ = float(seas.loc[c, se]); n_ = float(rebuilt_new.loc[c, se])
        why = {'M-07': 'the paper\'s value is the sample-weighted mean (5.07 from this dataset); the report takes the plain mean of the months',
               'M-08': 'the paper\'s value is the sample-weighted mean (0.464 from this dataset); the report takes the plain mean of the months',
               'M-09': 'not reproduced from Fig. 1 by either averaging (see E, M-09)'}.get(sid, '')
        add('J', f'J-{sid}', f'{inv[c]} {se}: report table vs. paper text', pv, r_, round(r_ - pv, 3), vt(c),
            'PASS' if abs(r_ - pv) <= vt(c) else 'DIFFERS',
            f'rebuilt from this dataset: {n_:.4g} (diff {n_ - pv:+.3g})' + (f' | {why}' if why else ''))
    rows = []
    for c in seas.index:
        for se in ['winter', 'spring', 'summer', 'fall']:
            r_ = float(seas.loc[c, se]); n_ = float(rebuilt_new.loc[c, se])
            rows.append(dict(variable=c, season=se, report=r_, rebuilt_from_this_dataset=round(n_, 3),
                             difference=round(n_ - r_, 3), tolerance=vt(c), beyond_tolerance=abs(n_ - r_) > vt(c) + 1e-9))
        sub = [r for r in rows if r['variable'] == c]
        big = [r for r in sub if r['beyond_tolerance']]
        add('J', f'J-{c}', f'{c}: report seasonal values vs. rebuilt from this dataset', 'report',
            f'max |diff| {max(abs(r["difference"]) for r in sub):.3g}', round(max(abs(r['difference']) for r in sub), 3), vt(c),
            'PASS' if not big else 'DIFFERS', ', '.join(f'{r["season"]} {r["report"]} -> {r["rebuilt_from_this_dataset"]}' for r in big))
    pd.DataFrame(rows).to_csv(P('validation', 'report_appendix3_seasonal_rebuilt.csv'), index=False)

    ck = pd.DataFrame(checks)
    ck.to_csv(P('validation', 'validation_checks.csv'), index=False)
    write_report(ck, tol, unit)
    return ck


GROUPS = {'A': 'Axis calibration', 'B': 'Marker matching', 'C': 'Monthly values stated in the text',
          'D': 'Annual means, Table 1 (n = 20)', 'E': 'Seasonal and cluster means stated in the text',
          'F': 'SCOD/COD ranges stated in the text', 'G': 'Physical consistency', 'H': 'Table 2 transcription',
          'I': 'Earlier digitization (simulator workbook = final report, Appendix III monthly table)',
          'J': 'Seasonal table of the final report (Appendix III)'}


def write_report(ck, tol, unit):
    L = ['# Validation report', '',
         'Generated by `validation/validate.py` from `data/pohang_fw_monthly.csv`. '
         'Tolerance = 1 % of the axis span of the panel each variable was read from:', '',
         '| variable | tolerance |', '|---|---|']
    L += [f'| {v} | {t:.3g} {unit[v]} |' for v, t in tol.items()]
    L += ['', '## Summary', '', '| group | checks | PASS | other |', '|---|---|---|---|']
    for g, name in GROUPS.items():
        s = ck[ck.group == g]
        if len(s):
            other = ', '.join(f'{k} {n}' for k, n in s.status.value_counts().items() if k != 'PASS') or '-'
            L.append(f'| {g}. {name} | {len(s)} | {(s.status == "PASS").sum()} | {other} |')
    for g, name in GROUPS.items():
        s = ck[ck.group == g]
        if not len(s):
            continue
        L += ['', f'## {g}. {name}', '', '| id | item | paper | digitized | difference | status | note |', '|---|---|---|---|---|---|---|']
        for _, r in s.iterrows():
            note = str(r.note).replace('|', '/') if pd.notna(r.note) else ''
            L.append(f'| {r.id} | {r["item"]} | {r.paper} | {r.digitized} | {r.difference} | {r.status} | {note} |')
    sv = pd.read_csv(P('data', 'paper_stated_values.csv'))
    nu = sv[sv.used_in_check == 'no']
    if len(nu):
        L += ['', '## Numbers in the paper that were not used', '',
              'They describe the single sample sent to the BMP test in that month, or disagree with the paper\'s own table.', '',
              '| id | variable | month | paper | source | note |', '|---|---|---|---|---|---|']
        L += [f'| {r.id} | {r.variable} | {r.months} | {r.value} | {r.source} | {r.note} |' for _, r in nu.iterrows()]
    open(P('validation', 'validation_report.md'), 'w', encoding='utf-8').write('\n'.join(L) + '\n')


if __name__ == '__main__':
    ck = run()
    print(ck.groupby(['group', 'status']).size().unstack(fill_value=0).to_string())
    bad = ck[ck.status != 'PASS']
    if len(bad):
        print('\nnot PASS:')
        print(bad[['id', 'item', 'paper', 'digitized', 'difference', 'status']].to_string(index=False))
