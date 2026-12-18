#!/usr/bin/env python3
# Figures for the README section "How -J works". Reads example_se.tsv (real bwa output from
# run_readme.sh), so every score, tier number and tag in the figures comes from the run.
# The tier model below is only used to number the hidden tiers; it is asserted against the
# XT/XJ of every written record. usage: make_figs.py   (run in this directory)
import csv, collections
import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['svg.fonttype'] = 'path'   # text as paths: same look on any viewer
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

BG, FG, GRID = '#ffffff', '#222222', '#888888'
C0, C1, CX = '#0072B2', '#D55E00', '#7a7a7a'   # tier 0, lower tier, outside floor (colorblind-safe)

rows = list(csv.DictReader(open('example_se.tsv'), delimiter='\t'))
by = collections.defaultdict(list)
for r in rows: by[r['cmd']].append(r)
all_as = sorted((int(r['AS']) for r in by['-a -D 0.1']), reverse=True)    # every hit that reaches the tier logic
dflt_as = collections.Counter(int(r['AS']) for r in by['-a'])               # hits that survive the default -D
primary = max(all_as)

def tiers(scores, margin, floor):
    """tier index per hit (scores descending); None below primary - floor. A tier is anchored at its own best score."""
    out, anchor, k = [], primary, 0
    for s in scores:
        if s < primary - floor: out.append(None); continue
        if k == 0 and primary - s <= margin: out.append(0); continue
        if k == 0 or anchor - s > margin: k += 1; anchor = s
        out.append(k)
    return out

def model(cmd, margin, floor):
    """list of dicts: AS, tier (None = outside floor), written (bool); asserted against the TSV"""
    t = tiers(all_as, margin, floor)
    size = collections.Counter(x for x in t if x is not None)
    recs = [(int(r['AS']), int(r['XT']), int(r['XJ'])) for r in by[cmd]]
    hits = [dict(AS=s, tier=k, written=False) for s, k in zip(all_as, t)]
    for s, xt, xj in recs:
        m = [h for h in hits if h['AS'] == s and h['tier'] == xt and not h['written']]
        assert m, (cmd, s, xt)
        assert size[xt] == xj, (cmd, s, xt, xj, size[xt])
        m[0]['written'] = True
    assert len(recs) == sum(h['written'] for h in hits)
    assert all(h['written'] == (h['tier'] is not None and size[h['tier']] >= 2 or h['tier'] == 0) for h in hits), cmd
    return hits

def stack(hits):
    """y offset per hit: equal scores stack"""
    n = collections.Counter(); ys = []
    for h in hits: ys.append(n[h['AS']]); n[h['AS']] += 1
    return ys

def style(ax, xlo, xhi):
    ax.set_facecolor(BG)
    for s in ('top', 'right', 'left'): ax.spines[s].set_visible(False)
    ax.spines['bottom'].set_color(FG)
    ax.set_yticks([]); ax.set_xlim(xlo, xhi)
    ax.tick_params(axis='x', colors=FG, labelsize=9)

def bracket(ax, x0, x1, y, text, color, h=0.18):
    ax.plot([x0, x0, x1, x1], [y + h, y, y, y + h], color=color, lw=1.4, solid_capstyle='butt')
    ax.text((x0 + x1) / 2, y - 0.12, text, ha='center', va='top', fontsize=8.5, color=color)

# ---------- Figure 1: the parameters on the running example ----------
FLOOR, MARGIN = 30, 5
cmd1 = '-D 0.1 -J 5,0,30'
hits = model(cmd1, MARGIN, FLOOR)
ys = stack(hits)
fig, ax = plt.subplots(figsize=(9, 3.7), facecolor=BG)
style(ax, 68, 156)
ax.set_ylim(-1.7, 3.3)
ax.set_xlabel('alignment score (AS)', color=FG, fontsize=9.5)
ax.axvline(0.5 * primary, color=GRID, lw=1.2, ls=':', ymin=0.12)
ax.text(0.5 * primary + 0.6, 3.0, '-D hit cutoff\n(0.5 × best = %g)' % (0.5 * primary), fontsize=8.5, color=GRID, va='top')
ax.axvline(primary - FLOOR, color=C1, lw=1.3, ls='--', ymin=0.12)
ax.text(primary - FLOOR - 0.8, 3.0, 'primary − floor\n(floor = %d)' % FLOOR, fontsize=8.5, color=C1, va='top', ha='right')
for h, y in zip(hits, ys):
    if h['tier'] is None: mk, c = 'D', CX
    elif h['tier'] == 0: mk, c = 'o', C0
    else: mk, c = 's', C1
    ax.scatter(h['AS'], 0.55 + 0.62 * y, s=95, marker=mk, facecolor=c, edgecolor=c, linewidths=1.8, zorder=3)
ax.text(primary, 1.95, 'primary', ha='center', fontsize=8.5, color=C0)
# margin brackets under each tier anchor (anchors from the model: first hit of each tier)
seen = {}
for h in hits:
    if h['tier'] is not None and h['written'] and h['tier'] not in seen: seen[h['tier']] = h['AS']
for k, a in seen.items():
    members = [h['AS'] for h in hits if h['tier'] == k]
    bracket(ax, min(members), a, -0.35, 'tier %d' % k, C0 if k == 0 else C1)
ax.legend(handles=[
    Line2D([], [], marker='o', ls='', color=C0, markersize=8, label='tier 0 (written)'),
    Line2D([], [], marker='s', ls='', color=C1, markersize=8, label='lower tier (written)'),
    Line2D([], [], marker='D', ls='', color=CX, markersize=7, label='below floor (not written)'),
    Line2D([], [], marker='$⊔$', ls='', color=FG, markersize=10, label='bracket = margin (%d)' % MARGIN),
], loc='lower center', bbox_to_anchor=(0.5, -0.34), ncol=4, frameon=False, fontsize=8.5, labelcolor=FG)
fig.savefig('fig1_params.svg', bbox_inches='tight', facecolor=BG)
plt.close(fig)

# ---------- Figure 2: tier assignment, -J 0,0,30 and -J 5,0,30 ----------
fig, axes = plt.subplots(2, 1, figsize=(9, 5.6), facecolor=BG, sharex=True)
for ax, (margin, cmd) in zip(axes, [(0, '-D 0.1 -J 0,0,30'), (5, '-D 0.1 -J 5,0,30')]):
    hits = model(cmd, margin, FLOOR)
    ys = stack(hits)
    style(ax, 95, 156)
    ax.set_ylim(-2.0, 2.3)
    ax.axvline(primary - FLOOR, color=C1, lw=1.2, ls='--', ymin=0.08)
    ax.text(0.01, 0.95, 'bwa mem %s' % cmd.replace('-D 0.1 ', '-D 0.1 '), transform=ax.transAxes, fontsize=9.5, color=FG, va='top', family='monospace')
    for h, y in zip(hits, ys):
        if h['tier'] is None: mk, c, fc = 'D', CX, CX
        elif h['written']: mk, c, fc = ('o', C0, C0) if h['tier'] == 0 else ('s', C1, C1)
        else: mk, c, fc = 's', C1, BG
        ax.scatter(h['AS'], 0.5 + 0.62 * y, s=95, marker=mk, facecolor=fc, edgecolor=c, linewidths=1.8, zorder=3)
    n = collections.Counter(h['tier'] for h in hits)
    lvl = 0
    for k in sorted(set(h['tier'] for h in hits if h['tier'] is not None)):
        members = [h['AS'] for h in hits if h['tier'] == k]
        written = any(h['written'] for h in hits if h['tier'] == k)
        txt = 'XT:%d' % k + ('\nXJ:%d' % n[k] if written else '\nhidden')
        # alternate the label height so neighbouring singleton tiers do not collide
        yb = -0.3 - (0.0 if (k % 2 == 0 or written) else 0.0)
        bracket(ax, min(members) - 0.5, max(members) + 0.5, yb, txt, C0 if k == 0 else C1)
    ax.text(primary - FLOOR - 0.8, 2.15, 'primary − floor', ha='right', va='top', fontsize=8.5, color=C1)
axes[1].set_xlabel('alignment score (AS)', color=FG, fontsize=9.5)
axes[1].legend(handles=[
    Line2D([], [], marker='o', ls='', color=C0, markersize=8, label='tier 0 (written)'),
    Line2D([], [], marker='s', ls='', color=C1, markersize=8, label='lower tier (written)'),
    Line2D([], [], marker='s', ls='', mfc=BG, mec=C1, mew=1.6, markersize=8, label='singleton tier (hidden, keeps its number)'),
    Line2D([], [], marker='D', ls='', color=CX, markersize=7, label='below floor'),
], loc='lower center', bbox_to_anchor=(0.5, -0.65), ncol=2, frameon=False, fontsize=8.5, labelcolor=FG)
fig.tight_layout()
fig.savefig('fig2_tiers.svg', bbox_inches='tight', facecolor=BG)
plt.close(fig)
print('ok')
