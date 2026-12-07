#!/usr/bin/env python3
"""Digitize Fig. 1 of Park, Jannat & Hwang (2022) from the published PDF.

    python digitize/digitize_fig1.py --pdf source/park2022.pdf            # writes data/fig1_*.csv
    python digitize/digitize_fig1.py --pdf source/park2022.pdf --overlay  # also qa/fig1_overlay.png

What is automatic and what is given by hand
    automatic : axis lines, every tick mark on each value axis, the twelve month positions,
                bar top edges (sub-pixel), marker centres (template matching)
    by hand   : config_fig1.json  (axis ranges and tick steps read from the printed labels,
                bar colours, legend boxes to ignore, one clean month per marker series
                that serves as the template)

Calibration
    value = a + b * row is fitted by least squares through all detected ticks of an axis.
    The number of detected ticks must equal (max - min) / tick_step + 1, so a wrong step
    or a missed tick stops the run instead of silently shifting values.

Bars
    The top edge is located with sub-pixel accuracy from the colour coverage of each pixel
    column (area method: edge = last row + 1 - sum of coverage over a window that straddles
    the edge). Columns crossed by error bars, caps or markers are skipped; the median of the
    remaining columns is used.

Markers
    The marker of the template month is cut out as a binary ink mask and matched against every
    month by normalised cross-correlation (search +-5 px around the month centre, all rows of
    the plot area). The best match is refined with a parabola through the scores.
    The match score is written out for each point (1.0 = template month).
"""
import argparse, io, json, hashlib, os, sys
import numpy as np
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)


# ----------------------------------------------------------------------------- image
def load_figure(pdf, cfg):
    sha = hashlib.sha256(open(pdf, 'rb').read()).hexdigest()
    if sha != cfg['source']['pdf_sha256']:
        print(f'warning: PDF sha256 {sha[:12]}... differs from the file used for config_fig1.json; '
              'pixel boxes may not fit', file=sys.stderr)
    from pypdf import PdfReader
    page = PdfReader(pdf).pages[cfg['source']['page_index']]
    raw = page.images[cfg['source']['image_index']].data
    img = Image.open(io.BytesIO(raw)).convert('RGB')
    if list(img.size) != cfg['source']['image_size']:
        raise SystemExit(f'unexpected Fig. 1 raster size {img.size}')
    return img, sha


def runs(idx):
    out = []
    for v in idx:
        if out and v == out[-1][1] + 1: out[-1][1] = int(v)
        else: out.append([int(v), int(v)])
    return out


def longest_run(m):
    best = cur = 0
    for v in m:
        cur = cur + 1 if v else 0
        best = max(best, cur)
    return best


class Figure:
    def __init__(self, img, ink_max):
        self.rgb = np.asarray(img).astype(float)
        self.mx = self.rgb.max(2)
        self.ink = self.mx < ink_max            # black / dark grey lines, text and markers

    # ------------------------------------------------------------------ axes and ticks
    def axes(self, box):
        x0, y0, x1, y1 = box
        d = self.ink[y0:y1, x0:x1]
        h, w = d.shape
        vr = np.array([longest_run(d[:, x]) for x in range(w)])
        hr = np.array([longest_run(d[y, :]) for y in range(h)])
        left = x0 + int(np.argmax(vr[: w // 3]))
        right = x0 + 2 * w // 3 + int(np.argmax(vr[2 * w // 3:]))
        bottom = y0 + h // 2 + int(np.argmax(hr[h // 2:]))
        return left, right, bottom

    def ticks(self, axis_x, side, y0, y1):
        xs = slice(axis_x - 12, axis_x - 1) if side == 'left' else slice(axis_x + 2, axis_x + 13)
        cnt = self.ink[y0:y1, xs].sum(1)
        out = []
        for a, b in runs(np.where(cnt >= 3)[0]):
            ys = np.arange(a, b + 1)
            wts = cnt[a:b + 1].astype(float)
            out.append(y0 + float((ys * wts).sum() / wts.sum()))
        return np.array(out)

    def x_ticks(self, bottom, left, right):
        """category tick marks below the x axis (used only as a check of the 12 equal slots)"""
        cols = [c for c in range(left - 3, right + 4)
                if self.ink[bottom + 3:bottom + 11, c].sum() >= 5 and self.ink[bottom + 16:bottom + 40, c].sum() == 0]
        return np.array([(a + b) / 2 for a, b in runs(cols)])

    # ------------------------------------------------------------------ bars
    def bar_top(self, rgb, xlo, xhi, ytop, ybot, tol=60, minw=8, achromatic=False, ink_check=None,
                see_through=()):
        """see_through: (y0, y1, x0, x1) boxes of markers already found; the body walk crosses them."""
        c = np.array(rgb, float)
        sub = self.rgb[ytop:ybot, xlo:xhi]
        mask = np.sqrt(((sub - c) ** 2).sum(2)) < tol
        cols = np.where(mask.sum(0) > 5)[0]
        rr = [r for r in runs(cols) if r[1] - r[0] + 1 >= minw]
        if not rr:
            return None
        a, b = max(rr, key=lambda r: r[1] - r[0])
        # coverage of a pixel by the bar colour: chroma for coloured bars (grey caps and
        # anti-aliasing count as background), darkness for the grey bar
        if achromatic:
            cov_all = np.clip((255.0 - sub.mean(2)) / (255.0 - c.mean()), 0, 1)
        else:
            cov_all = np.clip((sub.max(2) - sub.min(2)) / (c.max() - c.min()), 0, 1)
        ink = self.mx < ink_check if ink_check else self.ink
        through = np.zeros_like(mask)
        for y0, y1, x0, x1 in see_through:
            through[max(0, y0 - ytop):max(0, y1 - ytop), max(0, x0 - xlo):max(0, x1 - xlo)] = True
        edges, bodies = [], []
        for x in range(a, b + 1):
            col = mask[:, x] | through[:, x]
            y = len(col) - 1                      # walk up the body that stands on the baseline
            while y > 0 and (col[y] or col[max(0, y - 3):y].any()):
                y -= 1
            body = y + 1
            while body < len(col) - 1 and not mask[body, x]:
                body += 1                         # do not end on a see-through row
            bodies.append(body)
            w0, w1 = body - 5, body + 5
            if w0 < 0 or ink[ytop + w0 - 2:ytop + w1, xlo + x].any() or through[w0:w1, x].any():
                continue                          # error bar, cap or marker in the way
            cov = cov_all[w0:w1, x]
            inner = cov[-3:].mean()               # < 1 on the anti-aliased side columns
            if inner < 0.5:
                continue
            edges.append(w1 - np.clip(cov / inner, 0, 1).sum())   # area method, continuous row coordinate
        top_row = ytop + float(np.median(bodies))
        for y0, y1, x0, x1 in see_through:        # bar top hidden behind a (white-filled) marker
            if y0 <= top_row <= y1 and x0 < xlo + b and x1 > xlo + a:
                return dict(x=xlo + (a + b) / 2, edge=(y0 + y1) / 2 + 0.5, width=b - a + 1,
                            n_cols=0, spread=(y1 - y0) / 2, method='hidden by marker (value = marker centre, +- half marker height)')
        if len(edges) >= 3:
            e = np.array(edges)
            e = e[np.abs(e - np.median(e)) <= 1.5]   # columns crossed lengthwise by an error-bar line
            return dict(x=xlo + (a + b) / 2, edge=ytop + float(np.median(e)), width=b - a + 1,
                        n_cols=len(e), spread=float(np.ptp(e)), method='area')
        # top covered by an error-bar cap: highest bar pixel, whole-pixel precision
        return dict(x=xlo + (a + b) / 2, edge=ytop + float(min(bodies)), width=b - a + 1,
                    n_cols=0, spread=float('nan'), method='cap-covered')

    # ------------------------------------------------------------------ markers
    @staticmethod
    def template(ink, cx, ytop, ybot, half=16):
        from scipy import ndimage
        win = ink[ytop:ybot, int(cx) - half:int(cx) + half + 1]
        lab, n = ndimage.label(win, structure=np.ones((3, 3)))
        best = None
        for i in range(1, n + 1):
            ys, xs = np.where(lab == i)
            h, w = np.ptp(ys) + 1, np.ptp(xs) + 1
            if 8 <= h <= 30 and 8 <= w <= 30:
                d = abs((xs.min() + xs.max()) / 2 - half)
                if best is None or d < best[0]:
                    best = (d, ys.min(), ys.max(), xs.min(), xs.max())
        if best is None:
            raise SystemExit('no marker found in the template month')
        _, y0, y1, x0, x1 = best
        p = 2
        t = win[y0 - p:y1 + p + 1, x0 - p:x1 + p + 1].astype(float)
        return t, (y1 - y0) / 2 + p, (x1 - x0) / 2 + p, (int(y1 - y0 + 1), int(x1 - x0 + 1))

    @staticmethod
    def match(ink, t, cy0, cx0, cx, ytop, ybot, dx=5):
        th, tw = t.shape
        tn = np.sqrt((t ** 2).sum())
        best, grid = (-1.0, None, None), {}
        x_ref = int(round(cx - cx0))
        for x in range(x_ref - dx, x_ref + dx + 1):
            sc = np.zeros(max(0, ybot - th - ytop))
            for k, y in enumerate(range(ytop, ybot - th)):
                w = ink[y:y + th, x:x + tw]
                wn = np.sqrt(w.sum())
                sc[k] = (w * t).sum() / (tn * wn) if wn > 0 else 0.0
            grid[x] = sc
            i = int(np.argmax(sc))
            if sc[i] > best[0]:
                best = (float(sc[i]), x, i)
        s, x, i = best
        sc = grid[x]
        off = 0.0
        if 0 < i < len(sc) - 1:
            den = sc[i - 1] - 2 * sc[i] + sc[i + 1]
            if den != 0:
                off = 0.5 * (sc[i - 1] - sc[i + 1]) / den
        return ytop + i + off + cy0, x + cx0, s


def calibrate(rows, ax):
    """rows: tick centres (pixel index). Returns value = a + b * row (row in pixel-index units)."""
    r = np.sort(rows)[::-1]                                   # bottom tick first
    n_exp = int(round((ax['max'] - ax['min']) / ax['tick_step'])) + 1
    if len(r) != n_exp:
        raise SystemExit(f"found {len(r)} ticks, expected {n_exp} for {ax['min']}..{ax['max']} step {ax['tick_step']}")
    vals = ax['min'] + ax['tick_step'] * np.arange(len(r))
    b, a = np.polyfit(r, vals, 1)
    res = vals - (a + b * r)
    return dict(a=float(a), b=float(b), n_ticks=len(r), max_residual=float(np.abs(res).max()),
                value_per_px=float(abs(b)), row_min=float(r[0]), row_max=float(r[-1]))


# ----------------------------------------------------------------------------- main
def run(pdf, overlay=False):
    cfg = json.load(open(os.path.join(HERE, 'config_fig1.json'), encoding='utf-8'))
    img, sha = load_figure(pdf, cfg)
    F = Figure(img, cfg['ink_max_rgb'])
    months = cfg['months']
    points, calib_rows, marks = [], [], []
    for pid, P in cfg['panels'].items():
        L, R, B = F.axes(P['search_box'])
        T = P['search_box'][1]
        cal = {}
        for side, ax in P['axes'].items():
            axis_x = L if side == 'left' else R
            cal[side] = calibrate(F.ticks(axis_x, side, T, B + 4), ax)
            calib_rows.append(dict(panel=pid, axis=side, unit=ax['unit'], axis_min=ax['min'], axis_max=ax['max'],
                                   tick_step=ax['tick_step'], n_ticks=cal[side]['n_ticks'],
                                   intercept=cal[side]['a'], slope_per_px=cal[side]['b'],
                                   value_per_px=cal[side]['value_per_px'],
                                   max_tick_residual=cal[side]['max_residual'],
                                   axis_x_px=axis_x, baseline_y_px=B))
        top = int(min(c['row_max'] for c in cal.values())) - 2
        slot = (R - L) / 12
        centres = L + (np.arange(12) + 0.5) * slot
        xt = F.x_ticks(B, L, R)
        exp = L + np.arange(13) * slot
        dev = [float(np.min(np.abs(exp - t))) for t in xt] if len(xt) else [np.nan]
        calib_rows[-1]['month_slot_max_dev_px'] = float(np.max(dev))   # detected category ticks vs. 12 equal slots
        calib_rows[-1]['month_ticks_found'] = int(len(xt))                # 13 unless a dashed season line hides one
        lg = P.get('legend_box')

        boxes = []                                        # marker boxes, for bars drawn behind markers
        for mk in P['markers']:
            c = cal[mk['axis']]
            ink = F.ink.copy()
            if lg:
                ink[lg[1]:lg[3], lg[0]:lg[2]] = False
            oc = mk.get('occluder')
            if oc:
                om = np.sqrt(((F.rgb - np.array(oc['rgb'], float)) ** 2).sum(2)) < 30
                for i in range(12):
                    xlo, xhi = int(L + i * slot) + 2, int(L + (i + 1) * slot) - 1
                    for a_, b_ in runs(np.where(om[top:B, xlo:xhi].sum(0) > 5)[0]):
                        if b_ - a_ + 1 < 8:
                            continue
                        tops = []
                        for x in range(a_ + 2, b_ - 1):
                            col = om[top:B - 1, xlo + x]
                            y = len(col) - 1
                            while y > 0 and (col[y] or col[max(0, y - 3):y].any()):
                                y -= 1
                            tops.append(y)
                        reg = (slice(top + min(tops) - 1, B), slice(xlo + a_ - 1, xlo + b_ + 2))
                        ink[reg] = F.mx[reg] < oc['core_max_rgb']
            i0 = months.index(mk['template_month'])
            t, cy0, cx0, size = F.template(ink, centres[i0], top, B)
            for i, m in enumerate(months):
                y, x, s = F.match(ink, t, cy0, cx0, centres[i], top, B + 10)
                v = c['a'] + c['b'] * y
                points.append(dict(month=m, variable=mk['var'], value=v, unit=P['axes'][mk['axis']]['unit'],
                                   panel=pid, axis=mk['axis'], kind='marker', x_px=x, y_px=y,
                                   quality=s, quality_name=f'template match score ({mk["shape"]} {size[0]}x{size[1]} px)',
                                   value_per_px=c['value_per_px']))
                marks.append(('marker', x, y + 0.5))
                hy, hx = size[0] / 2 + 2, size[1] / 2 + 2
                boxes.append((int(y - hy), int(y + hy) + 2, int(x - hx), int(x + hx) + 2))
        for bar in P['bars']:
            c = cal[bar['axis']]
            for i, m in enumerate(months):
                xlo, xhi = int(L + i * slot) + 2, int(L + (i + 1) * slot) - 1
                yt = top
                if lg and xhi > lg[0] and xlo < lg[2]:
                    yt = max(yt, lg[3])
                r = F.bar_top(bar['rgb'], xlo, xhi, yt, B, tol=bar.get('tol', 60),
                              achromatic=bar.get('achromatic', False), ink_check=bar.get('ink_check_max_rgb'),
                              see_through=boxes if bar.get('see_through_markers') else ())
                if r is None:
                    raise SystemExit(f"panel {pid}: no {bar['var']} bar found in {m}")
                v = c['a'] + c['b'] * (r['edge'] - 0.5)          # edge is continuous; ticks are pixel centres
                points.append(dict(month=m, variable=bar['var'], value=v, unit=P['axes'][bar['axis']]['unit'],
                                   panel=pid, axis=bar['axis'], kind='bar', x_px=r['x'], y_px=r['edge'] - 0.5,
                                   quality=r['spread'], quality_name=f"bar edge, {r['method']}: spread over {r['n_cols']} columns (px)",
                                   value_per_px=c['value_per_px']))
                marks.append(('bar', r['x'], r['edge']))

        print(f"panel {pid}: axes L={L} R={R} baseline={B}; "
              + '; '.join(f"{s} {c['n_ticks']} ticks, max residual {c['max_residual']:.3g} {P['axes'][s]['unit']}"
                          for s, c in cal.items()))

    import pandas as pd
    os.makedirs(os.path.join(ROOT, 'data'), exist_ok=True)
    pts = pd.DataFrame(points)
    pts.insert(0, 'month_no', pts['month'].map({m: i + 1 for i, m in enumerate(months)}))
    pts.to_csv(os.path.join(ROOT, 'data', 'fig1_digitized_long.csv'), index=False, float_format='%.6g')
    pd.DataFrame(calib_rows).to_csv(os.path.join(ROOT, 'data', 'fig1_calibration.csv'), index=False, float_format='%.6g')
    print(f'{len(pts)} points -> data/fig1_digitized_long.csv  (source sha256 {sha[:12]}...)')

    if overlay:                               # stays local: contains the published figure (see .gitignore)
        from PIL import ImageDraw
        ov = img.copy()
        d = ImageDraw.Draw(ov)
        for kind, x, y in marks:
            col = (0, 170, 0) if kind == 'bar' else (220, 0, 220)
            d.line([(x - 9, y), (x + 9, y)], fill=col, width=2)
            if kind == 'marker':
                d.line([(x, y - 9), (x, y + 9)], fill=col, width=2)
        os.makedirs(os.path.join(ROOT, 'qa'), exist_ok=True)
        ov.save(os.path.join(ROOT, 'qa', 'fig1_overlay.png'))
        print('overlay -> qa/fig1_overlay.png')
    return pts


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--pdf', default=os.path.join(ROOT, 'source', 'park2022.pdf'))
    ap.add_argument('--overlay', action='store_true', help='draw the detected points on the figure (qa/, not committed)')
    a = ap.parse_args()
    if not os.path.exists(a.pdf):
        raise SystemExit(f'PDF not found: {a.pdf}  (see source/README.md)')
    run(a.pdf, a.overlay)
