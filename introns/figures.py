"""Manuscript Figures 1-6 and S1 from the significance results."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator
from matplotlib.ticker import MultipleLocator
from matplotlib.ticker import NullFormatter
from matplotlib.ticker import PercentFormatter
from matplotlib.ticker import ScalarFormatter

from . import significance as sig
from . import timecourse as tc
from .antisense import dropped_genes
from .config import FIGURES, HARMONIZED_RUN, HARMONIZED_TIMECOURSE, POLY_REPLICATES, REPLICATE_LENGTHS, RESULTS, SIGNIFICANCE
from .core import original_annotation
from .io import read_json
from .subsets import aggregate_subsets, saved_selection
from .summarize import abundance, candidates, match


SIG = SIGNIFICANCE


S1SHARE = RESULTS / 'significance_s1share'


CACHE = FIGURES / 'inputs.json'


OUT = FIGURES


HOURS = ('00', '16')


METHODS = ('snap', 'poly', 'bulk')


NAMES = {'snap': 'snapTotal-seq', 'poly': 'scRNA-seq', 'bulk': 'Bulk RNA-seq'}


MARKER = {'snap': 's', 'poly': 'o', 'bulk': '^'}


BLUE, ORANGE = '#2b78d6', '#eb6833'


COLOUR = {'00': BLUE, '16': ORANGE}


LIGHT = {'00': '#95bbeb', '16': '#f5b399'}


INK, AXIS, GRID, FRAME, CURVE = '#231f1f', '#8a8984', '#e6e5e0', '#c9c8c3', '#656561'


TAGS = ('act15GFP', 'mCerulean', 'mCherry')


TAG_COLOUR = ('#25855a', '#2a78d6', '#b84567')


def prepare():
    drop = dropped_genes()
    out = dict(dropped=len(drop), depth={}, tag_share={}, bulk_libraries={})
    depth = read_json(HARMONIZED_RUN / 'depth/summary.json')
    for h in HOURS:
        dirs = [HARMONIZED_RUN / f'poly_{h}_chr{c}' for c in range(1, 7)]
        cells = pd.read_csv(dirs[0] / 'cells.tsv', sep='\t')
        draws = depth['hours'][h]
        masks = [saved_selection(cells, pd.read_csv(HARMONIZED_RUN / f'depth/poly_{h}_draw{d["draw"]}_cells.tsv', sep='\t'))
                 for d in draws]
        genes = pd.read_csv(HARMONIZED_RUN / f'summary/poly_{h}_genes.tsv', sep='\t').set_index('gene_id')
        introns = pd.read_csv(HARMONIZED_RUN / f'summary/poly_{h}_introns.tsv', sep='\t').set_index('intron_id')
        gdraws, _ = aggregate_subsets(dirs, masks, genes, introns)
        out['depth'][h] = []
        for d, g in zip(draws, gdraws):
            assert np.isclose(abundance(g)['intronic_fraction'], d['abundance']['intronic_fraction']), (h, d['draw'])
            a = abundance(g.loc[g.index.difference(drop)])
            out['depth'][h].append(dict(draw=d['draw'], intronic_fraction=a['intronic_fraction'],
                                        detection=a['gene_detection_fraction']))
    for h in tc.POLY_HOURS:
        out['tag_share'][h] = {}
        for tag in TAGS:
            g = pd.read_csv(POLY_REPLICATES / f'poly_{h}_{tag}_genes.tsv', sep='\t', index_col='gene_id')
            g = g.loc[g.index.difference(drop)]
            out['tag_share'][h][tag] = g.intron.sum() / (g.intron.sum() + g.exon.sum())
    annotation = original_annotation()
    for h, runs in tc.bulk_libraries().items():
        out['bulk_libraries'][h] = {}
        for r in runs:
            g, i = sig.saved_tables(HARMONIZED_TIMECOURSE / 'counts' / f'bulk_{h}_{r}')
            g, i = g.loc[g.index.difference(drop)], i[~i.gene_id.isin(drop)]
            keys, groups = candidates(g, i, annotation, False)
            row = dict(intronic_fraction=abundance(g)['intronic_fraction'])
            for comp in ('boundary10', 'gene_span'):
                point, _ = match(groups[comp][0], groups[comp][1], keys)
                row[comp] = point['ratio'] if point['matching_gate'] == 'PASS' else None
            out['bulk_libraries'][h][r] = row
            print(h, r, row, flush=True)
    CACHE.parent.mkdir(parents=True, exist_ok=True)
    CACHE.write_text(json.dumps(out, indent=1, default=float))
    return out


def style():
    plt.rcParams.update({
        'font.family': 'sans-serif', 'font.sans-serif': ['Helvetica', 'Arial', 'DejaVu Sans'],
        'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none',
        'font.size': 10, 'text.color': INK, 'axes.labelsize': 10, 'axes.labelcolor': INK,
        'xtick.labelsize': 10, 'ytick.labelsize': 10, 'xtick.color': INK, 'ytick.color': INK,
        'axes.edgecolor': AXIS, 'axes.linewidth': .8, 'axes.spines.top': False, 'axes.spines.right': False,
        'axes.axisbelow': True, 'axes.grid': True, 'axes.grid.axis': 'y', 'grid.color': GRID, 'grid.linewidth': .7,
        'xtick.major.size': 0, 'ytick.major.size': 3.5, 'ytick.major.width': .8, 'xtick.major.width': .8,
        'xtick.minor.size': 0, 'ytick.minor.size': 0,
        'legend.frameon': True, 'legend.edgecolor': FRAME, 'legend.fancybox': False, 'legend.framealpha': 1,
        'legend.fontsize': 10, 'legend.borderpad': .6, 'savefig.dpi': 300,
    })


def page(width, height):
    return plt.figure(figsize=(width / 72, height / 72))


def box(fig, x0, y0, x1, y1):
    """Axes from page points measured from the top left, as read from the .ai files."""
    w, h = fig.get_size_inches() * 72
    return fig.add_axes([x0 / w, 1 - y1 / h, (x1 - x0) / w, (y1 - y0) / h])


def stars(p):
    if p is None:
        return 'n.t.'
    return '***' if p < .001 else '**' if p < .01 else '*' if p < .05 else 'ns'


def bracket(ax, x0, x1, y, p, tick):
    ax.plot([x0, x0, x1, x1], [y - tick, y, y, y - tick], color=INK, lw=.8, clip_on=False, zorder=6)
    ax.text((x0 + x1) / 2, y, stars(p), ha='center', va='bottom', fontsize=10 if p is not None and p < .05 else 9,
            zorder=6)


def interval(ax, x, y, lo, hi, colour=INK, lw=.8, cap=2.5, horizontal=False, ls='-'):
    err = [[y - lo], [hi - y]]
    kw = dict(fmt='none', ecolor=colour, elinewidth=lw, capsize=cap, capthick=lw, zorder=4)
    e = ax.errorbar(y, x, xerr=err, **kw) if horizontal else ax.errorbar(x, y, yerr=err, **kw)
    e[2][0].set_linestyle(ls)
    return e


def save(fig, out, name):
    fig.savefig(out / f'{name}.pdf')
    fig.savefig(out / f'{name}.png', dpi=300)
    plt.close(fig)


def rows(table, **keys):
    t = table
    for k, v in keys.items():
        t = t[t[k] == v]
    return t


def bars(out, name, size, axbox, data, field, fmt, ylabel, ylim, step, test=True):
    """Figs 1 and 2: bars with intervals, poly(A) depth-matched dots, and 0 vs 16 h brackets."""
    fig = page(*size)
    ax = box(fig, *axbox)
    sig1 = data['sig'][field]
    tops = {}
    for j, h in enumerate(HOURS):
        for k, m in enumerate(METHODS):
            r = sig1[m]
            v, (lo, hi) = r[f'fraction_{h}'], r[f'ci_{h}']
            x = k + (j - .5) * .35
            ax.bar(x, v, .33, color=COLOUR[h], edgecolor='white', linewidth=1, zorder=2,
                   label=f'{int(h)} h' if k == 0 else None)
            interval(ax, x, v, lo, hi, cap=3)
            top = hi
            if m == 'poly':
                dots = [d[field if field == 'intronic_fraction' else 'detection'] for d in data['cache']['depth'][h]]
                ax.scatter(x + np.linspace(-.05, .05, len(dots)), dots, s=23, facecolors='white', edgecolors='#52514e',
                           linewidths=.8, zorder=5, label='matched exon depth' if j == 0 else None)
            ax.annotate(fmt.format(v), (x, top), xytext=(0, 2), textcoords='offset points', ha='center', va='bottom')
            tops[(m, h)] = top
    ax.set_ylim(*ylim)
    span = ylim[1] - ylim[0]
    if test:
        for k, m in enumerate(METHODS):
            y = max(tops[(m, h)] for h in HOURS) + .085 * span
            bracket(ax, k - .175, k + .175, y, sig1[m]['p_mark'], .015 * span)
    ax.yaxis.set_major_locator(MultipleLocator(step))
    ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=2 if step < .01 else 0))
    ax.set_xlim(-.474, 2.474)
    ax.set_xticks(range(3), [NAMES[m] for m in METHODS])
    ax.set_xlabel('RNA-seq method', labelpad=8)
    ax.set_ylabel(ylabel)
    handles, labels = ax.get_legend_handles_labels()
    order = [labels.index(x) for x in ('0 h', '16 h', 'matched exon depth')]
    ax.legend([handles[i] for i in order], [labels[i] for i in order], loc='upper left',
              bbox_to_anchor=(.015, .985), handlelength=1.8, handletextpad=.6, borderaxespad=0, fontsize=8)
    save(fig, out, name)


def ratio_panel(ax, data, figure, comparison):
    """Figs 3c and 4: paired ratios with intervals, replicate dots, tests against 1 and 0 vs 16 h."""
    s = data['sig'][figure]
    rep = data['replicates']
    rep = rep[rep.comparison == comparison]
    span = np.diff(ax.get_ylim())[0]
    for k, m in enumerate(METHODS):
        r = s[m]
        top = []
        for j, h in enumerate(HOURS):
            x = k + (j - .5) * .25
            v, (lo, hi) = r[f'ratio_{h}'], r[f'ci_{h}']
            units = (np.array(list(r[f'tags_{h}'].values())) if m == 'poly'
                     else rep[(rep.dataset == m) & (rep.hour == h)].ratio.to_numpy())
            if len(units):
                ax.scatter(x + (np.linspace(-.035, .035, len(units)) if len(units) > 1 else np.zeros(1)), units,
                           s=22, marker=MARKER[m], color=LIGHT[h], linewidths=0, zorder=3)
            interval(ax, x, v, lo, hi, colour=COLOUR[h], lw=1.2, cap=2.5)
            ax.scatter(x, v, s=50 if m != 'bulk' else 58, marker=MARKER[m], color=COLOUR[h], zorder=5)
            left = j == 0
            ax.annotate(f'{v:.2f}{stars(r[f"p_vs_1_{h}"])}', (x, v), xytext=(-12 if left else 12, 0),
                        textcoords='offset points', ha='right' if left else 'left', va='center')
            top += [hi, *units]
        bracket(ax, k - .125, k + .125, max(top) + .05 * span, r['p_16_vs_00'], .02 * span)
    ax.axhline(1, color=AXIS, lw=.9, ls=(0, (4, 3)), zorder=1)
    ax.set_xlim(-.5, 2.5)
    ax.set_xticks(range(3), [NAMES[m] for m in METHODS])
    ax.set_xlabel('RNA-seq method', labelpad=8)


def legend_handles():
    shapes = [Line2D([], [], ls='', marker=MARKER[m], ms=7, color=INK) for m in METHODS]
    hours = [Line2D([], [], ls='', marker='o', ms=9, color=COLOUR[h]) for h in HOURS]
    hours.append(Line2D([], [], ls='', marker='o', ms=5, color='#b5b4b0'))
    return shapes, [NAMES[m] for m in METHODS], hours, ['0 h', '16 h', 'replicate']


def fig3(out, data):
    fig = page(670.8, 582.4)
    cols = ((48.88, 223.33), (264.29, 438.74), (479.70, 654.15))
    for row, (h, (y0, y1)) in enumerate(zip(HOURS, ((46.56, 181.01), (221.19, 355.64)))):
        for col, (m, (x0, x1)) in enumerate(zip(METHODS, cols)):
            ax = box(fig, x0, y0, x1, y1)
            pairs = data['pairs'][(m, h)]
            for side, colour, ls, label in (('case', COLOUR[h], '-', f'Detected {int(h)} hours'),
                                            ('control', CURVE, (0, (3.7, 1.6)), 'Matched undetected')):
                v = np.sort(pairs[f'{side}_length'].to_numpy())
                ax.step(v, np.arange(1, len(v) + 1) / len(v), where='post', color=colour, ls=ls, lw=1.5, label=label)
            ax.text(.99, .06, f'{len(pairs):,} matched pairs', transform=ax.transAxes, ha='right')
            ax.set_xscale('log')
            ax.set_xlim(20, 5000)
            ax.xaxis.set_major_locator(FixedLocator([20, 50, 100, 200, 500, 2000, 5000]))
            ax.xaxis.set_major_formatter(ScalarFormatter())
            ax.xaxis.set_minor_formatter(NullFormatter())
            ax.tick_params(axis='x', which='major', size=3.5, labelsize=8.5)
            ax.tick_params(axis='x', which='minor', size=2, width=.6)
            ax.tick_params(axis='y', labelsize=9)
            ax.set_ylim(0, 1.0)
            ax.yaxis.set_major_locator(MultipleLocator(.2))
            ax.margins(y=0)
            ax.set_ylim(0, 1.0)
            if row == 0:
                ax.set_title(NAMES[m], fontsize=10, pad=12)
            if row == 1:
                ax.set_xlabel('intron length (bp, log scale)')
            if col == 0:
                ax.set_ylabel('fraction of introns\n≤ this length', color='#52514e')
                ax.legend(loc='lower left', bbox_to_anchor=(.34, .28), handlelength=2.0, handletextpad=.5, borderpad=.5, borderaxespad=0)
    ax = box(fig, 48.88, 420, 654.15, 523.28)
    ax.set_ylim(.95, 1.30)
    ratio_panel(ax, data, '3c', 'boundary10')
    ax.yaxis.set_major_locator(MultipleLocator(.1))
    ax.set_ylabel('median paired length ratio\n(detected / undetected)', color='#52514e')
    shapes, snames, hours, hnames = legend_handles()
    ax.legend(shapes + hours, snames + hnames, loc='lower center', bbox_to_anchor=(.5, 1.02), ncol=6,
              borderaxespad=0, columnspacing=1.6, handletextpad=.4)
    for letter, y in (('a', 20), ('b', 196), ('c', 403)):
        fig.text(3 / 670.8, 1 - y / 582.4, letter, fontsize=12, va='top')
    save(fig, out, 'Figure 3')


def fig4(out, data):
    fig = page(512.4, 245)
    ax = box(fig, 48.88, 25.31, 505.2, 185.88)
    ax.set_ylim(.655, 1.065)
    ratio_panel(ax, data, '4', 'gene_span')
    ax.yaxis.set_major_locator(MultipleLocator(.1))
    ax.set_ylabel('median paired gene-span ratio\n(detected / undetected)')
    shapes, snames, hours, hnames = legend_handles()
    ax.legend(shapes + hours, snames + hnames, ncol=2, loc='upper left', bbox_to_anchor=(.02, 1.03),
              borderaxespad=0, handletextpad=.8, columnspacing=1.8)
    save(fig, out, 'Figure 4')


def fig5(out, data):
    fig = page(359, 288.2)
    ax = box(fig, 47.09, 25.12, 350.84, 234.93)
    s = data['sig']['5']
    styles = dict(snap=(-.35, (0, (4, 2)), 1.1, 6), poly=(0, '-', 2.2, 7), bulk=(.35, (0, (1, 2.5)), 1.2, 6.5))
    p = {m: s[m]['p_mark'] for m in METHODS}
    for m in ('snap', 'poly', 'bulk'):
        shift, ls, lw, ms = styles[m]
        x = np.array(s[m]['hours']) + shift
        y = np.array(s[m]['us'])
        ci = np.array(s[m]['ci'])
        for xi, yi, (lo, hi) in zip(x, y, ci):
            interval(ax, xi, yi, lo, hi, cap=2)
        ax.plot(x, y, ls=ls, lw=lw, color=INK, marker=MARKER[m], ms=ms, mfc=INK, mec=INK, zorder=5,
                label=f'{NAMES[m]}  {stars(p[m])}')
    ax.set_xlim(-1.2, 25.15)
    ax.set_xticks(range(0, 25, 4))
    ax.tick_params(axis='x', size=3.5)
    ax.set_ylim(0, .066)
    ax.yaxis.set_major_locator(MultipleLocator(.01))
    ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=1))
    ax.set_xlabel('time of development (hours)')
    ax.set_ylabel('unspliced ÷ spliced at the same junction')
    ax.legend(loc='upper left', bbox_to_anchor=(.035, .985), borderaxespad=0, handlelength=3.2)
    save(fig, out, 'Figure 5')


def fig6(out, data):
    fig = page(379.4, 294.5)
    ax = box(fig, 96.06, 31.41, 372.2, 241.23)
    lines = dict(snap=(0, (2.1, .9)), poly='-', bulk=(0, (.1, 1.9)))
    labels = []
    for i, (m, h) in enumerate((m, h) for m in METHODS for h in HOURS):
        labels.append(f'{NAMES[m]} {int(h)} h')
        for dy, contrast, fill in ((-.15, 'second_vs_first', COLOUR[h]), (.15, 'last_vs_second', 'white')):
            r = data['sig']['6'][(m, h, contrast)]
            lo, hi = r['ci']
            e = ax.errorbar(r['ratio'], i + dy, xerr=[[r['ratio'] - lo], [hi - r['ratio']]], fmt='none',
                            ecolor=COLOUR[h], elinewidth=1.6, capsize=2, capthick=1.6, zorder=3)
            e[2][0].set_linestyle(lines[m])
            if m == 'bulk':
                e[2][0].set_capstyle('round')
            ax.plot(r['ratio'], i + dy, marker=MARKER[m], ms=7 if m != 'bulk' else 7.5, mfc=fill, mec=COLOUR[h],
                    mew=1.6, ls='', zorder=5)
            ax.annotate(stars(r['p_holm']), (hi, i + dy), xytext=(4, 0), textcoords='offset points',
                        va='center', fontsize=10 if r['p_holm'] < .05 else 8.5)
    ax.set_xscale('log')
    ax.set_xlim(.3, 1.65)
    ax.xaxis.set_major_locator(FixedLocator([.3, .5, 1, 1.5]))
    ax.xaxis.set_major_formatter(ScalarFormatter())
    ax.xaxis.set_minor_locator(FixedLocator([.4, .6, .7, .8, .9]))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.tick_params(axis='x', which='major', size=3.5)
    ax.tick_params(axis='x', which='minor', size=2, width=.6)
    ax.grid(axis='x', color=GRID, lw=.7)
    ax.grid(axis='y', visible=False)
    ax.axvline(1, color=AXIS, lw=.9, ls=(0, (4, 3)), zorder=1)
    ax.set_ylim(5.415, -.415)
    ax.set_yticks(range(6), labels)
    ax.set_xlabel('within-gene unspliced odds ratio (≥3 eligible introns)')
    handles = [Line2D([], [], color=INK, marker='o', ms=7, mfc=INK, lw=1.6),
               Line2D([], [], color=INK, marker='o', ms=7, mfc='white', mew=1.6, lw=1.6)]
    ax.legend(handles, ['second ÷ first intron', 'last ÷ second intron'], loc='lower left',
              bbox_to_anchor=(.035, .975), borderaxespad=0, handlelength=1.4, fontsize=9)
    save(fig, out, 'Figure 6')


def figS1(out, data):
    fig = page(867.27, 669.8)
    t, share, cache = data['intervals'], data['s1share'], data['cache']
    rows_y = ((25.22, 213.85), (224.95, 413.58), (427.91, 616.54))
    panels = (('intronic fraction', 'intronic share of assigned counts', (0, .016), .002),
              ('boundary10', 'median paired intron-length ratio', (.95, 1.30), .05),
              ('gene_span', 'median paired gene-span ratio', (.62, 1.05), .05))
    for row, ((y0, y1), (field, ylabel, ylim, step)) in enumerate(zip(rows_y, panels)):
        table = share if row == 0 else t
        fig_id = {0: 'S1', 1: 'S1b', 2: 'S1c'}[row]
        for col, (m, (x0, x1), xlim, xticks) in enumerate((('poly', (121.69, 430.03), (-1, 21), range(0, 21, 4)),
                                                           ('bulk', (501.29, 809.63), (-1.22, 25.65), range(0, 25, 4)))):
            ax = box(fig, x0, y0, x1, y1)
            r = rows(table, figure=fig_id, method=m).sort_values('hour')
            x = r.hour.astype(int).to_numpy()
            for xi, (v, lo, hi) in zip(x, r[['estimate', 'ci_low', 'ci_high']].to_numpy()):
                interval(ax, xi, v, lo, hi, lw=.9, cap=2.5)
            if m == 'poly':
                if row == 0:
                    for tag, colour in zip(TAGS, TAG_COLOUR):
                        hrs = sorted(cache['tag_share'])
                        ax.plot([int(h) for h in hrs], [cache['tag_share'][h][tag] for h in hrs], color=colour,
                                lw=3, alpha=.45, solid_capstyle='round', zorder=2, label=f'{tag}, full depth')
                ax.plot(x, r.estimate, '-o', color=INK, lw=2, ms=10, zorder=5, label='scRNA-seq depth-matched (median)')
            else:
                ax.plot(x, r.estimate, ls=(0, (1, 3)), lw=1.5, color=INK, marker='^', ms=10, zorder=5,
                        label='Bulk RNA-seq pooled libraries')
                key = {0: 'intronic_fraction', 1: 'boundary10', 2: 'gene_span'}[row]
                first = True
                for h, libs in cache['bulk_libraries'].items():
                    vals = [v[key] for v in libs.values() if v[key] is not None]
                    if len(vals) > 1:
                        ax.scatter([int(h) + .4] * len(vals), vals, marker='^', s=30, color='#8a8984', linewidths=0,
                                   zorder=3, label='Bulk RNA-seq individual libraries' if first else None)
                        first = False
            if row:
                ax.axhline(1, color=AXIS, lw=.9, ls=(0, (4, 3)), zorder=1)
            ax.set_ylim(*ylim)
            ax.set_xlim(*xlim)
            ax.yaxis.set_major_locator(MultipleLocator(step))
            if row == 0:
                ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=2))
            else:
                ax.yaxis.set_major_formatter(lambda v, _: f'{v:.2f}')
            ax.set_xticks(xticks)
            if row == 2:
                ax.tick_params(axis='x', size=3.5)
                ax.set_xlabel('time of development (hours)', color='#52514e')
            else:
                ax.set_xticklabels([])
            ax.set_ylabel(ylabel, color='#52514e')
            if row == 0:
                handles, labels = ax.get_legend_handles_labels()
                order = sorted(range(len(labels)), key=lambda i: (labels[i].endswith('full depth'), labels[i].endswith('libraries')))
                ax.legend([handles[i] for i in order], [labels[i] for i in order], loc='lower right',
                          bbox_to_anchor=(.99, .1), borderaxespad=0, handlelength=2.6)
    save(fig, out, 'Figure S1')


def load(refresh):
    cache = prepare() if refresh or not CACHE.exists() else json.loads(CACHE.read_text())
    sj = json.loads((SIG / 'significance.json').read_text())
    assert sj['meta']['resamples'] >= 2000 and sj['meta']['antisense_overlaps_dropped'] == cache['dropped']
    s = {}
    for r in sj['rows']:
        if r['figure'] == '6':
            s.setdefault('6', {})[(r['method'], r['hour'], r['contrast'])] = r
        elif r['figure'] in ('1', '2', '3c', '4', '5'):
            s.setdefault(r['figure'], {})[r['method']] = r
    s['intronic_fraction'], s['detection'] = s['1'], s['2']
    drop = dropped_genes()
    pairs = {}
    for h in HOURS:
        for m in ('snap', 'bulk'):
            pairs[(m, h)] = sig.pair_table(m, h, 'boundary10', drop)
        draws = sorted(read_json(HARMONIZED_RUN / 'depth_pairs/summary.json')['hours'][h], key=lambda d: d['boundary10'])
        p = pd.read_csv(HARMONIZED_RUN / f'depth_pairs/poly_{h}_draw{draws[len(draws) // 2]["draw"]}_boundary10_pairs.tsv', sep='\t')
        pairs[('poly', h)] = p[~p.case_parent_gene_id.isin(drop) & ~p.control_parent_gene_id.isin(drop)]
    rep = pd.read_csv(REPLICATE_LENGTHS / 'replicates.tsv', sep='\t')
    rep = rep[rep.analysis == 'main'].assign(hour=lambda d: d.hour.astype(str).str.zfill(2))
    read = lambda p: pd.read_csv(p / 'intervals.tsv', sep='\t', dtype={'hour': str, 'figure': str})
    return dict(cache=cache, sig=s, pairs=pairs, replicates=rep, intervals=read(SIG), s1share=read(S1SHARE))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--refresh', action='store_true', help='recompute the inputs not saved by significance.py')
    ap.add_argument('--output', type=Path, default=OUT)
    args = ap.parse_args()
    data = load(args.refresh)
    style()
    args.output.mkdir(parents=True, exist_ok=True)
    bars(args.output, 'Figure 1', (347.44, 288.2), (52.12, 25.20, 333.30, 228.98), data, 'intronic_fraction',
         '{:.2%}', 'I / (I + E)', (0, .019), .002)
    bars(args.output, 'Figure 2', (342.8, 288.2), (54.41, 25.20, 335.60, 228.98), data, 'detection',
         '{:.0%}', 'genes with I > 0 / genes with I + E > 0', (0, 1.05), .2, test=False)
    fig3(args.output, data)
    fig4(args.output, data)
    fig5(args.output, data)
    fig6(args.output, data)
    figS1(args.output, data)
    print('written to', args.output)


if __name__ == '__main__':
    main()
