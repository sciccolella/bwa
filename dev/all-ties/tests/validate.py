#!/usr/bin/env python3
# usage: validate.py out.sam {se|pe} margin cap all(0/1)
import sys, collections
sam, mode, margin, cap, allf = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
err = collections.Counter(); ex = {}
def bad(k, msg):
    err[k] += 1; ex.setdefault(k, msg)
recs = collections.defaultdict(list)
for l in open(sam):
    if l[0] == '@': continue
    f = l.rstrip('\n').split('\t')
    fl = int(f[1]); end = 0 if mode == 'se' else (1 if fl & 0x80 else 0)
    tags = {t[:2]: t[5:] for t in f[11:]}
    recs[(f[0].rsplit('/', 1)[0], end)].append((fl, f[2], int(f[3]), int(f[4]), f[6], int(f[7]), tags, f[9]))
xj_stats = collections.defaultdict(collections.Counter)
nread = 0
for (name, end), rs in recs.items():
    nread += 1
    prim = [r for r in rs if not (r[0] & (0x100 | 0x800 | 0x10000))]
    if len(prim) != 1: bad('primary_count', '%s end%d: %d primaries' % (name, end, len(prim)))
    sec = [r for r in rs if r[0] & 0x100]
    tagged = [r for r in rs if 'XJ' in r[6]]
    for r in rs:
        if ('XJ' in r[6]) != ('XD' in r[6]): bad('xj_xd_pair', name)
        if 'XA' in r[6]: bad('xa_present', name)
    for r in sec:
        if r[3] != 0: bad('sec_mapq', name)
        if r[7] != '*': bad('sec_seq', name)
        if 'XJ' not in r[6] and not allf: bad('sec_untagged', name)
        if 'XS' in r[6]: bad('sec_XS', name)
    for r in prim:
        if r[0] & 4: continue
        if 'XJ' not in r[6]: bad('prim_untagged', name)
        elif r[6]['XD'] != '0': bad('prim_XD', name)
    if mode == 'se' and not any(r[0] & 0x800 for r in rs):
        # one group: all tagged records share XJ, count = min(XJ, cap)
        xjs = {r[6]['XJ'] for r in tagged}
        if len(xjs) > 1: bad('xj_mixed', name)
        elif tagged:
            xj = int(next(iter(xjs)))
            exp = min(xj, cap) if cap else xj
            if len(tagged) != exp: bad('group_count', '%s: %d tagged records, XJ=%d cap=%d' % (name, len(tagged), xj, cap))
        for r in tagged:
            d = int(r[6]['XD'])
            if not (0 <= d <= margin): bad('xd_range', '%s XD=%d' % (name, d))
    if mode == 'pe':
        # mate fields of all records of this end point to the other end's primary
        oth = recs.get((name, 1 - end), [])
        op = [r for r in oth if not (r[0] & (0x100 | 0x800 | 0x10000))]
        if len(op) == 1 and not op[0][0] & 4:
            for r in rs:
                if r[0] & 4: continue
                nxt_ok = (r[5] == op[0][2]) and (r[4] in ('=', op[0][1]) )
                if not nxt_ok: bad('mate_fields', '%s end%d rnext=%s pnext=%d vs %s:%d' % (name, end, r[4], r[5], op[0][1], op[0][2]))
        for r in rs:
            if bool(r[0] & 0x40) == bool(r[0] & 0x80) and r[0] & 1: bad('endflag', name)
    fam = name.split('_')[0]
    if prim and 'XJ' in prim[0][6]:
        xj_stats[fam][int(prim[0][6]['XJ'])] += 1
print('groups(reads/ends):', nread)
for fam in sorted(xj_stats): print('  XJ on primary, family %s: %s' % (fam, dict(sorted(xj_stats[fam].items()))))
if err:
    for k, v in err.items(): print('FAIL %s: %d  e.g. %s' % (k, v, ex[k]))
    sys.exit(1)
print('OK')
