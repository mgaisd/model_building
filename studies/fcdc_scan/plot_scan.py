#!/usr/bin/env python
# Compare samples that differ in one model parameter: distributions with ratios to a reference sample,
# mean shifts along the dark jet chain (dark partons -> dark hadrons -> stable / visible descendants -> reco jets),
# primary Lund multiplicity vs kT threshold, and means vs the parameter.
# Reads <samples>/*/{Hists,Meta}.pkl as written by run_model.
import os, sys, csv, itertools
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import mplhep as hep
from magiconfig import ArgumentParser, ArgumentDefaultsRawHelpFormatter

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
from common import set_plot_style, resolve_models, accumulate_data
from DS_observables import KT_CUTS

# repo plot style (font sizes and the accessible color/linestyle/marker cycle)
STYLES = list(set_plot_style())
MUTED = '#9c9ca1'
PT, KT = r'p_{\text{T}}', r'k_{\text{T}}'

# symbols of model parameters and labels of parameter values; other parameters are shown as key=value
SYMBOLS = {'mpi_over_scale': r'm_{\pi}/\Lambda', 'pvector': r'p_{V}', 'rinv': r'r_{\text{inv}}', 'Nc': r'N_{c}', 'Nf': r'N_{f}', 'mmed': r'm_{\text{med}}'}
VALUE_LABELS = {'spectrum': {'fcdc': 'FCDC (complete)', 'fcdcSimp': 'simplified'}}
# parameters derived from the stored ones
DERIVED = {'mpi_over_scale': lambda m: m['mpi']/m['scale']}

# per-jet invisible energy fraction, and the metadata keys of its prediction (first available: effective 3-body value, else the input)
RINV = 'DHIVJet12_rinv_proj'
RINV_PREDICTION = ['rinvpred_3body', 'rinv_3body', 'rinvpred', 'rinv']
# observables of the distribution grid, one row each
SUBSTRUCTURE = ['Jet12_girth', 'Jet12_majoraxis', 'Jet12_minoraxis', 'Jet12_e2', 'Jet12_lundMult1']
EVENT = ['MET', 'MT', 'Dijet_mass', 'Jet12_pt', 'DeltaPhi_MET_Jet12']
INVISIBLE = [RINV]
ROW_TITLES = ['Jet substructure', 'Event level', 'Invisible fraction']
# dark jet chain: histogram prefix and label per level, and the observables followed along it
LEVELS = {'DP': 'DP', 'DH': 'DH', 'DHIV': 'DH stable', 'DHV': 'DH visible', '': 'Reco'}
CHAIN_QTY = {'pt': f'jet ${PT}$', 'nconst': r'$n_\mathrm{const}$', 'girth': 'girth', 'lundMult1': f'Lund mult. (${KT}>1$ GeV)'}
# distributions per jet collection
COLLECTIONS = {'DP': 'Dark partons', 'DH': 'Dark hadrons', 'DHV': 'DH visible', '': 'Reco'}
COLLECTION_QTY = ['nconst', 'girth', 'lundMult1']
# means vs the varied parameter, and per-sample summary
TRENDS = ['Jet12_lundMult1', 'Jet12_girth', 'MT', RINV]
COUNTERS = ['n_pion', 'n_pion_stable', 'n_rho', 'n_rho_pipi', 'n_rho_3body', 'n_rho_SM']
PLOTS = ['distributions', 'chain', 'collections', 'lund', 'trends']

# ---------------------------------------------------------------- parameters

def parse_value(text):
    try:
        return float(text)
    except ValueError:
        return text

def same(a, b):
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        return abs(a - b) <= 1e-3*max(1, abs(b))
    return str(a) == str(b)

def fmt(value):
    return f'{value:g}' if isinstance(value, (int, float)) else str(value)

def key_label(key):
    return f'${SYMBOLS[key]}$' if key in SYMBOLS else key

def label(key, value):
    if value in VALUE_LABELS.get(key, {}):
        return VALUE_LABELS[key][value]
    return f'${SYMBOLS[key]}={fmt(value)}$' if key in SYMBOLS else f'{key}={fmt(value)}'

def tag(key, value):
    # file-name suffix for one parameter value
    return f'_{key}{fmt(value)}'.replace('.', 'p')

# ---------------------------------------------------------------- samples

def load(base):
    models = sorted(d for d in resolve_models(f'{base}/*') if os.path.exists(f'{d}/Hists.pkl'))
    samples = []
    for d in accumulate_data([{'name': 'all', 'models': models}])['all']:
        m = d['meta']
        params = {k: v for k, v in m.items() if isinstance(v, (int, float, str))}
        for k, f in DERIVED.items():
            try:
                params[k] = f(m)
            except KeyError:
                pass
        samples.append({'params': params, 'hist': d['hist'], 'meta': m})
    return samples

def select(samples, fix):
    # fix: key -> list of allowed values
    return [s for s in samples if all(k in s['params'] and any(same(s['params'][k], v) for v in vs) for k, vs in fix.items())]

def values_of(samples, key):
    values = []
    for s in samples:
        v = s['params'].get(key)
        if v is not None and not any(same(v, x) for x in values):
            values.append(v)
    return sorted(values, key=lambda v: (isinstance(v, str), v))

def find(samples, key, value):
    matches = [s for s in samples if same(s['params'].get(key), value)]
    if len(matches) > 1:
        differ = sorted(k for k in matches[0]['params'] if len({fmt(s['params'].get(k)) for s in matches}) > 1)
        raise RuntimeError(f'{len(matches)} samples with {key}={fmt(value)}; fix one of {differ} with --fix')
    return matches[0] if matches else None

def comparisons(samples, vary, ref, per):
    # list of (per value or None, reference sample, [(varied value, sample), ...] including the reference)
    out = []
    for p in values_of(samples, per) if per else [None]:
        sub = [s for s in samples if p is None or same(s['params'][per], p)]
        points = [(v, find(sub, vary, v)) for v in values_of(sub, vary)]
        ref_sample = find(sub, vary, ref)
        if ref_sample is None:
            print(f'no reference sample {vary}={fmt(ref)}' + (f' for {per}={fmt(p)}' if per else '') + ', skipped')
            continue
        out.append((p, ref_sample, points))
    if not out:
        raise RuntimeError('nothing to compare: check --vary, --ref, --fix and --per')
    return out

# ---------------------------------------------------------------- statistics

def mean_err(h):
    # mean of a histogram and its standard error (the histograms store counts, so the event-level np.mean / scipy.stats.sem do not apply directly)
    x, w = h.axes[0].centers, h.values()
    m = np.average(x, weights=w)
    return m, np.sqrt(np.average((x - m)**2, weights=w)/w.sum())

def shift(s, ref, q):
    # relative shift of the mean of histogram q, in percent, with its statistical error
    m, e = mean_err(s['hist'][q]); m0, e0 = mean_err(ref['hist'][q])
    return 100*(m/m0 - 1), 100*np.hypot(e/m0, m*e0/m0**2)

def rinv_mean(s):
    return s['meta'][RINV]['mean'], s['meta'][RINV]['stderr']

def rinv_prediction(s):
    return next((s['meta'][k] for k in RINV_PREDICTION if k in s['meta']), np.nan)

def norm(h):
    v = h.values(); var = h.variances() if h.variances() is not None else v
    t = v.sum()
    return v/t, np.sqrt(var)/t

# ---------------------------------------------------------------- output helpers

def save(fig, outdir, name, dpi=150):
    os.makedirs(outdir, exist_ok=True)
    for ext in ['png', 'pdf']:
        fig.savefig(f'{outdir}/{name}.{ext}', dpi=dpi, bbox_inches='tight')
    plt.close(fig)

def write_csv(outdir, name, columns, rows):
    os.makedirs(outdir, exist_ok=True)
    with open(f'{outdir}/{name}.csv', 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(columns)
        w.writerows(rows)

def styles(n):
    # the repo style cycle, or a sequential colormap when there are more lines than styles
    if n <= len(STYLES):
        return STYLES[:n]
    colors = mpl.colormaps['viridis'](np.linspace(0, 0.9, n))
    return [{'color': c, 'marker': STYLES[k % len(STYLES)]['marker'], 'linestyle': '-'} for k, c in enumerate(colors)]

# ---------------------------------------------------------------- distributions

def xrange(hs, lo=0.002, hi=0.997):
    e = hs[0].axes[0].edges
    tot = sum(norm(h)[0] for h in hs); c = np.cumsum(tot)/tot.sum()
    i0 = max(np.searchsorted(c, lo) - 1, 0); i1 = min(np.searchsorted(c, hi) + 2, len(e)-1)
    return e[i0], e[i1]

def overlay(fig, spec_ax, entries, ref, q, ylabel=True):
    # entries: list of (label, hist, style, is_ref); unit-normalized, log y, plus ratio to the reference
    gs = spec_ax.subgridspec(2, 1, height_ratios=[2.6, 1], hspace=0.07)
    ax = fig.add_subplot(gs[0]); rax = fig.add_subplot(gs[1], sharex=ax)
    href = entries[ref][1]; pr, er = norm(href); e = href.axes[0].edges
    for lab, h, st, isref in entries:
        col = st['color']
        hep.histplot(h, density=True, ax=ax, label=lab, flow='none', yerr=False, color=col, linestyle=st['linestyle'], linewidth=2)
        p, err = norm(h)
        with np.errstate(divide='ignore', invalid='ignore'):
            ratio = np.where(pr > 0, p/pr, np.nan); rerr = np.where(pr > 0, err/pr, np.nan)
        if isref:
            rax.fill_between(e[:-1], 1-rerr, 1+rerr, step='post', color=col, alpha=0.25, linewidth=0)
            rax.axhline(1, color=col, linewidth=1.5, linestyle=st['linestyle'])
        else:
            rax.stairs(ratio, e, color=col, linestyle=st['linestyle'], linewidth=2.0)
    x0, x1 = xrange([x[1] for x in entries]); ax.set_xlim(x0, x1)
    mask = (e[:-1] >= x0) & (e[1:] <= x1) & (pr > 0.01*pr.max())
    rvals = [norm(h)[0][mask]/pr[mask] for _, h, _, isref in entries if not isref]
    lo = min([np.nanmin(r) for r in rvals] + [0.8]); hi = max([np.nanmax(r) for r in rvals] + [1.2])
    rax.set_ylim(max(0, lo - 0.1), min(hi + 0.1, 3))
    ax.set_yscale('log'); ax.set_xlabel('')
    if ylabel:
        ax.set_ylabel('Arbitrary units'); rax.set_ylabel('ratio to ref.', fontsize=14)
    rax.set_xlabel(href.axes[0].label or q)
    rax.locator_params(axis='y', nbins=3); rax.locator_params(axis='x', nbins=4)
    plt.setp(ax.get_xticklabels(), visible=False)
    return ax

def grid_figure(rows, entries, ref, outdir, name, row_titles, w=22, h=10.2):
    # rows: list of observable lists; entries: (label, sample, style, is_ref)
    fig = plt.figure(figsize=(w, h))
    gs = fig.add_gridspec(len(rows), max(len(r) for r in rows), wspace=0.32, hspace=0.42)
    first = None
    for i, qs in enumerate(rows):
        for j, q in enumerate(qs):
            ax = overlay(fig, gs[i, j], [(lab, s['hist'][q], st, isref) for lab, s, st, isref in entries], ref, q, ylabel=(j == 0))
            if j == 0:
                ax.set_title(row_titles[i], loc='left', fontsize=18, fontweight='bold', pad=10)
            first = first or ax
    hs, ls = first.get_legend_handles_labels()
    # anchor the legend just above the first row title (a fixed figure fraction leaves a gap in tall grids)
    fig.legend(hs, ls, loc='lower center', bbox_to_anchor=(0.5, fig.subplotpars.top + 0.55/h), ncol=len(hs), framealpha=0.5, handlelength=2.6)
    save(fig, outdir, name, dpi=100)

def overlay_entries(vary, ref, points):
    sts = styles(len(points))
    return [(label(vary, v) + (' (ref)' if same(v, ref) else ''), s, st, same(v, ref)) for (v, s), st in zip(points, sts)]

def plot_distributions(comps, args):
    for p, _, points in comps:
        suffix, title = (tag(args.per, p), f', {label(args.per, p)}') if args.per else ('', '')
        entries = overlay_entries(args.vary, args.ref, points)
        ref = next(i for i, e in enumerate(entries) if e[3])
        grid_figure([SUBSTRUCTURE, EVENT, INVISIBLE], entries, ref, args.outdir, f'distributions{suffix}', [t + title for t in ROW_TITLES], h=15.3)

def plot_collections(comps, args):
    rows = [[f'{pre}Jet12_{q}' for q in COLLECTION_QTY] for pre in COLLECTIONS]
    for p, _, points in comps:
        suffix, title = (tag(args.per, p), f', {label(args.per, p)}') if args.per else ('', '')
        entries = overlay_entries(args.vary, args.ref, points)
        ref = next(i for i, e in enumerate(entries) if e[3])
        grid_figure(rows, entries, ref, args.outdir, f'collections{suffix}', [t + title for t in COLLECTIONS.values()], w=15, h=19)

# ---------------------------------------------------------------- mean shifts vs the reference

def shift_entries(comps, args):
    # one entry per non-reference sample: (label, sample, reference sample, per value, varied value, style)
    raw = [(p, v, s, ref) for p, ref, points in comps for v, s in points if not same(v, args.ref)]
    single = len({fmt(v) for _, v, _, _ in raw}) == 1
    out = []
    for (p, v, s, ref), st in zip(raw, styles(len(raw))):
        if args.per:
            lab = fmt(p) if single else f'{label(args.per, p)}, {label(args.vary, v)}'
        else:
            lab = label(args.vary, v)
        out.append((lab, s, ref, p, v, st))
    # with one varied value per comparison, the legend lists the per values and the axis names the comparison
    ylabel = f'{label(args.vary, raw[0][1])} vs {label(args.vary, args.ref)} [%]' if single else 'mean shift vs ref. [%]'
    legend_title = key_label(args.per) if args.per and single else None
    return out, ylabel, legend_title

def shift_columns(args):
    return ([args.per] if args.per else []) + [args.vary, f'ref_{args.vary}', 'variable', 'level', 'shift_percent', 'stat_error_percent']

def shift_row(args, p, v, variable, level, sh):
    return ([fmt(p)] if args.per else []) + [fmt(v), fmt(args.ref), variable, level, round(float(sh[0]), 2), round(float(sh[1]), 2)]

def plot_chain(comps, args):
    entries, ylabel, legend_title = shift_entries(comps, args)
    fig, axes = plt.subplots(1, len(CHAIN_QTY), figsize=(17, 4.6))
    x = np.arange(len(LEVELS))
    rows = []
    for lab, s, ref, p, v, st in entries:
        for ax, q in zip(axes, CHAIN_QTY):
            sh = [shift(s, ref, f'{pre}Jet12_{q}') for pre in LEVELS]
            ax.errorbar(x, [a for a, _ in sh], yerr=[b for _, b in sh], color=st['color'], marker=st['marker'], linestyle=st['linestyle'],
                        fillstyle='none', ms=8, capsize=3, linewidth=2, label=lab)
            rows += [shift_row(args, p, v, f'Jet12_{q}', level, val) for level, val in zip(LEVELS.values(), sh)]
    for ax, qlab in zip(axes, CHAIN_QTY.values()):
        ax.axhline(0, color=MUTED, linewidth=1)
        ax.set_title(qlab, fontsize=20)
        ax.set_xticks(x, list(LEVELS.values()), rotation=35, ha='right', fontsize=15)
        ax.tick_params(axis='y', labelsize=15)
    axes[0].set_ylabel(ylabel, fontsize=17)
    hs, ls = axes[0].get_legend_handles_labels()
    fig.tight_layout(w_pad=1.2, rect=(0, 0, 1, 0.86))
    fig.legend(hs, ls, loc='upper center', bbox_to_anchor=(0.5, 1.0), ncol=len(hs), framealpha=0.5, fontsize=16, title=legend_title)
    save(fig, args.outdir, 'chain')
    write_csv(args.outdir, 'chain_shifts', shift_columns(args), rows)

def plot_lund(comps, args):
    # shift of the mean primary Lund multiplicity vs the kT threshold, for dark partons and reco jets
    entries, ylabel, legend_title = shift_entries(comps, args)
    fig, axes = plt.subplots(1, 2, figsize=(14, 6), sharex=True)
    rows = []
    for ax, pre in zip(axes, ['DP', '']):
        for lab, s, ref, p, v, st in entries:
            sh = [shift(s, ref, f'{pre}Jet12_lundMult{kt}') for kt in KT_CUTS]
            ax.errorbar(KT_CUTS, [a for a, _ in sh], yerr=[b for _, b in sh], color=st['color'], marker=st['marker'], linestyle=st['linestyle'],
                        fillstyle='none', ms=8, capsize=3, linewidth=2, label=lab)
            rows += [shift_row(args, p, v, f'Jet12_lundMult{kt}', LEVELS[pre], val) for kt, val in zip(KT_CUTS, sh)]
        ax.axhline(0, color=MUTED, linewidth=1)
        ax.set_xscale('log'); ax.set_xticks(KT_CUTS, [str(kt) for kt in KT_CUTS])
        ax.set_title(LEVELS[pre], fontsize=18)
        ax.set_xlabel(f'Lund ${KT}$ threshold [GeV]')
    axes[0].set_ylabel(f'Lund multiplicity: {ylabel}')
    axes[0].legend(fontsize=13, framealpha=0.5, title=legend_title)
    fig.tight_layout()
    save(fig, args.outdir, 'lund_kt_threshold')
    write_csv(args.outdir, 'lund_shifts', shift_columns(args), rows)

# ---------------------------------------------------------------- means vs the varied parameter

def plot_trends(samples, args):
    # one line per combination of the --group values; the per-jet rinv panel also shows its prediction
    combos = list(itertools.product(*[values_of(samples, g) for g in args.group]))
    lines = []
    for combo in combos:
        sub = [s for s in samples if all(same(s['params'][g], c) for g, c in zip(args.group, combo))]
        if sub:
            lines.append((', '.join(label(g, c) for g, c in zip(args.group, combo)) or None, combo, sorted(sub, key=lambda s: s['params'][args.vary])))
    fig, axes = plt.subplots(1, len(TRENDS), figsize=(22, 5.4))
    rows = []
    for ax, q in zip(axes, TRENDS):
        for (lab, combo, pts), st in zip(lines, styles(len(lines))):
            xs = [s['params'][args.vary] for s in pts]
            ms = [rinv_mean(s) if q == RINV else mean_err(s['hist'][q]) for s in pts]
            ax.plot(xs, [m for m, _ in ms], label=lab, fillstyle='none', ms=8, color=st['color'], marker=st['marker'], linestyle=st['linestyle'])
            ax.errorbar(xs, [m for m, _ in ms], yerr=[e for _, e in ms], fmt='none', ecolor=st['color'], capsize=3)
            pred = [rinv_prediction(s) if q == RINV else np.nan for s in pts]
            if q == RINV:
                ax.plot(xs, pred, color=st['color'], linestyle=':', linewidth=1.5)
            rows += [[fmt(c) for c in combo] + [fmt(x), q, round(float(m), 5), round(float(e), 5), '' if np.isnan(pr) else round(float(pr), 5)]
                     for x, (m, e), pr in zip(xs, ms, pred)]
        for x in args.vline:
            ax.axvline(x, color=MUTED, linestyle='--', linewidth=1.5)
        ax.set_xlabel(key_label(args.vary))
        ax.set_ylabel('mean ' + (CHAIN_QTY['lundMult1'] if q == 'Jet12_lundMult1' else (samples[0]['hist'][q].axes[0].label or q)))
    axes[-1].plot([], [], color=MUTED, linestyle=':', linewidth=1.5, label='prediction')
    hs, ls = [], []
    for ax in [axes[0], axes[-1]]:
        for h, l in zip(*ax.get_legend_handles_labels()):
            if l not in ls and not l.startswith('_'):
                hs.append(h); ls.append(l)
    fig.tight_layout(w_pad=2.5)
    fig.legend(hs, ls, loc='lower center', bbox_to_anchor=(0.5, 0.98), ncol=min(len(hs), 5), framealpha=0.5)
    save(fig, args.outdir, 'trends', dpi=100)
    write_csv(args.outdir, 'trends', list(args.group) + [args.vary, 'variable', 'mean', 'stat_error', 'prediction'], rows)

# ---------------------------------------------------------------- per-sample summary

def write_summary(samples, args):
    keys = list(dict.fromkeys([args.vary] + ([args.per] if args.per else []) + list(args.group) + list(args.fix)))
    lund = [f'{pre}Jet12_lundMult{kt}' for pre in ['DP', ''] for kt in KT_CUTS if f'{pre}Jet12_lundMult{kt}' not in SUBSTRUCTURE]
    pts = [f'{pre}Jet12_pt' for pre in LEVELS if f'{pre}Jet12_pt' not in EVENT]
    qs = SUBSTRUCTURE + EVENT + pts + lund + COUNTERS
    rows = []
    for s in sorted(samples, key=lambda s: [str(s['params'].get(k)) for k in keys]):
        h = s['hist'][RINV]
        first_bin = h.values()[0]/h.values().sum()
        rows.append([fmt(s['params'].get(k, '')) for k in keys] + [round(float(mean_err(s['hist'][q])[0]), 4) for q in qs] +
                    [round(float(rinv_mean(s)[0]), 4), round(float(rinv_mean(s)[1]), 4), round(float(rinv_prediction(s)), 4), round(float(first_bin), 4)])
    # rinv_first_bin: fraction of jets in the first bin of the per-jet rinv histogram (jets without invisible energy)
    write_csv(args.outdir, 'summary', keys + qs + ['rinv_per_jet', 'rinv_per_jet_stat_error', 'rinv_prediction', 'rinv_first_bin'], rows)

if __name__ == '__main__':
    parser = ArgumentParser(formatter_class=ArgumentDefaultsRawHelpFormatter)
    parser.add_argument('--samples', type=str, default=os.environ.get('FCDC_SAMPLES', 'models'), help='directory with the sample folders (env FCDC_SAMPLES)')
    parser.add_argument('--outdir', type=str, required=True, help='output directory')
    parser.add_argument('--vary', type=str, required=True, help=f'varied parameter: any metadata key, or one of {list(DERIVED)}')
    parser.add_argument('--ref', type=parse_value, default=None, help='reference value of the varied parameter (needed for all plots except trends)')
    parser.add_argument('--fix', type=str, nargs='*', default=[], help='select samples: key=value or key=value1,value2,...')
    parser.add_argument('--per', type=str, default=None, help='repeat the comparison for each value of this parameter')
    parser.add_argument('--group', type=str, nargs='*', default=[], help='trends: one line per combination of these parameters')
    parser.add_argument('--plots', type=str, nargs='*', default=None, choices=PLOTS, help='plots to make (default: all comparison plots with --ref, trends without)')
    parser.add_argument('--vline', type=float, nargs='*', default=[], help='trends: vertical lines at these values of the varied parameter')
    args = parser.parse_args()
    args.fix = {k: [parse_value(v) for v in vs.split(',')] for k, vs in (f.split('=', 1) for f in args.fix)}
    if args.plots is None:
        args.plots = [p for p in PLOTS if p != 'trends'] if args.ref is not None else ['trends']

    samples = select(load(args.samples), args.fix)
    print(f'{len(samples)} samples selected from {args.samples}')
    if not samples:
        raise RuntimeError('no samples selected: check --samples and --fix')
    write_summary(samples, args)
    if 'trends' in args.plots:
        plot_trends(samples, args)
    others = [p for p in args.plots if p != 'trends']
    if others:
        if args.ref is None:
            raise RuntimeError(f'--ref is needed for {others}')
        comps = comparisons(samples, args.vary, args.ref, args.per)
        for p in others:
            globals()[f'plot_{p}'](comps, args)
    print(f'output in {args.outdir}')
