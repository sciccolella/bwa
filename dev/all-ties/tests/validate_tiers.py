#!/usr/bin/env python3
# usage: validate_tiers.py out.sam {se|pe} margin cap floor all(0/1) [truth.tsv]
# Compares the tie records of the T1/T2/T3 reads with an independent model of the tiering (see gen_tiers.py for the diffs).
import sys, collections
sam, mode, margin, cap, floor, allf = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
DIFFS = {'T1': [0, 5, 15, 15, 30, 30, 30], 'T2': [0, 10, 10], 'T3': [0] + [20] * 12 + [40] * 4}
truth = {}
if mode == 'pe':
    for l in open(sys.argv[7]):
        n, e, d = l.split(); truth[n] = (int(e), int(d))
err = collections.Counter(); ex = {}
def bad(k, m): err[k] += 1; ex.setdefault(k, m)

def model(fam, root_idx_diff):
    """Expected secondaries as {(XD, XJ, XT): count} and the primary's (XJ). root_idx_diff = score diff of the reported hit."""
    d = list(DIFFS[fam]); d.remove(root_idx_diff)
    others = sorted(x - root_idx_diff for x in d)  # relative to the root; negative = above it
    lim = max(margin, floor)
    t0 = [x for x in others if x <= margin]
    n0 = 1 + len(t0)
    exp = collections.Counter()
    lo = [x for x in others if x > margin and x <= lim]
    tiers = []
    for x in lo:
        if not tiers or x - tiers[-1][0] > margin: tiers.append([x, []])
        tiers[-1][1].append(x)
    def keep(n, in_tier0): # records written in a tier
        if cap == 0: return n
        return max(min(n, cap - (1 if in_tier0 else 0)), 0)
    # tier 0 secondaries: the cap keeps the first ones (descending score); only compare counts if truncated
    k0 = keep(len(t0), True)
    for x in sorted(t0)[:k0]: exp[(x, n0, 0)] += 1
    for i, (a, members) in enumerate(tiers):
        if len(members) < 2: continue
        for x in sorted(members)[:keep(len(members), False)]: exp[(x, len(members), i + 1)] += 1
    return exp, n0

recs = collections.defaultdict(list)
for l in open(sam):
    if l[0] == '@': continue
    f = l.rstrip('\n').split('\t')
    fl = int(f[1]); end = 0 if mode == 'se' else (2 if fl & 0x80 else 1)
    tags = {t[:2]: t[5:] for t in f[11:]}
    recs[(f[0].rsplit('/', 1)[0], end)].append((fl, int(f[4]), f[9], tags))
checked = collections.Counter()
for (name, end), rs in recs.items():
    prim = [r for r in rs if not (r[0] & (0x100 | 0x800))]
    if len(prim) != 1: bad('primary_count', '%s: %d' % (name, len(prim))); continue
    for r in rs:
        if (('XT' in r[3]) != (floor > 0 and 'XJ' in r[3])): bad('xt_presence', '%s floor=%d tags=%s' % (name, floor, sorted(r[3])))
        if 'XA' in r[3]: bad('xa', name)
    fam = name.split('_')[0]
    tagged_sec = [r for r in rs if r[0] & 0x100 and 'XJ' in r[3]]
    untagged_sec = [r for r in rs if r[0] & 0x100 and 'XJ' not in r[3]]
    if untagged_sec and not allf: bad('untagged_secondary', name)
    for r in tagged_sec:
        if r[1] != 0 or r[2] != '*': bad('sec_fields', name)
    if mode == 'pe':
        t = truth.get(name)
        if t is None or fam.startswith('PU'):
            continue
        if end != t[0]:  # the mate end: unique, one record
            # with -a the other (36 bp mate-rescue) hits are also written, untagged; without -a the mate end is a single record
            if prim[0][3].get('XJ') != '1' or tagged_sec or (len(rs) != 1 and not allf): bad('mate_end', '%s end%d recs=%d XJ=%s tagged_sec=%d' % (name, end, len(rs), prim[0][3].get('XJ'), len(tagged_sec)))
            continue
        fam, root = fam[:2], t[1]
    else:
        if fam not in DIFFS:
            if len(rs) != 1 or prim[0][3].get('XJ') != '1': bad('unique_read', '%s recs=%d' % (name, len(rs)))
            continue
        root = 0
    exp, n0 = model(fam, root)
    got = collections.Counter((int(r[3]['XD']), int(r[3]['XJ']), int(r[3].get('XT', 0))) for r in tagged_sec)
    if floor == 0: exp = collections.Counter({(a, b, 0): c for (a, b, _), c in exp.items()})
    if prim[0][3].get('XJ') != str(n0) or prim[0][3]['XD'] != '0' or (floor > 0 and prim[0][3].get('XT') != '0'):
        bad('primary_tags', '%s got %s model n0=%d' % (name, prim[0][3], n0))
    if got != exp: bad('model_mismatch', '%s end%d got %s expected %s' % (name, end, sorted(got.items()), sorted(exp.items())))
    checked[fam] += 1
print('checked reads/ends by family:', dict(checked))
if not checked: bad('nothing_checked', 'no T reads found')
if err:
    for k, v in err.items(): print('FAIL %s: %d  e.g. %s' % (k, v, ex[k]))
    sys.exit(1)
print('OK')
