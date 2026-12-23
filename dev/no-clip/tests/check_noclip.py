#!/usr/bin/env python3
# Checks SAM from `bwa mem -Z`: no S/H in CIGAR, SA, XA, XB or MC; every CIGAR spans the whole read.
# Also reports how often AS differs from the score recomputed from CIGAR+MD (default scoring), and how often
# a record has a clip or not (--report-only: no assertions; used on output without -Z to compare).
# usage: check_noclip.py out.sam reads1.fq [reads2.fq] [--report-only]
import re, sys, collections
report = '--report-only' in sys.argv
args = [a for a in sys.argv[1:] if a != '--report-only']
def name(s): return s.split()[0][1:].rsplit('/', 1)[0] if s.rstrip().endswith(('/1', '/2')) else s.split()[0][1:]
rlen = {}
for end, path in enumerate(args[1:]):
    L = open(path).read().split('\n')
    for i in range(0, len(L) - 1, 4): rlen[(name(L[i]), end if len(args) > 2 else 0)] = len(L[i+1])
paired = len(args) > 2
ops = lambda c: [(int(n), o) for n, o in re.findall(r'(\d+)([MIDSH])', c)]
errs, n_rec, n_unm, asdiff, n_scored, clipped = [], 0, 0, 0, 0, 0
for line in open(args[0]):
    if line.startswith('@'): continue
    f = line.rstrip('\n').split('\t')
    flag, cig, seq = int(f[1]), f[5], f[9]
    end = 1 if paired and flag & 0x80 else 0
    tags = dict((t[:2], t[5:]) for t in f[11:])
    n_rec += 1
    cigs = [('CIGAR', cig)]
    cigs += [('SA', x.split(',')[3]) for x in tags.get('SA', '').split(';') if x]
    for t in ('XA', 'XB'):
        cigs += [(t, x.split(',')[2]) for x in tags.get(t, '').split(';') if x]
    if 'MC' in tags: cigs.append(('MC', tags['MC']))
    bad = [(t, c) for t, c in cigs if re.search(r'[SH]', c)]
    clipped += bool(bad)
    if bad: errs.append('%s clip %s' % (f[0], bad[0]))
    if flag & 4: n_unm += 1; continue
    for t, c in cigs:
        if c == '*': continue
        e = 1 - end if t == 'MC' else end
        q = sum(n for n, o in ops(c) if o in 'MISH')
        if q != rlen[(f[0], e)]: errs.append('%s %s %s spans %d of %d' % (f[0], t, c, q, rlen[(f[0], e)]))
    if seq != '*' and len(seq) != rlen[(f[0], end)] and not report: errs.append('%s SEQ truncated' % f[0])
    if 'MD' in tags and 'AS' in tags and not re.search(r'[SH]', cig):
        m = sum(n for n, o in ops(cig) if o == 'M')
        mm = len(re.findall(r'[ACGTN]', re.sub(r'\^[ACGTN]+', '', tags['MD'])))
        gaps = sum(6 + n for n, o in ops(cig) if o in 'ID')
        n_scored += 1
        asdiff += (m - mm) - 4 * mm - gaps != int(tags['AS'])
print('records=%d unmapped=%d with_clip=%d AS!=recomputed=%d/%d errors=%d' % (n_rec, n_unm, clipped, asdiff, n_scored, 0 if report else len(errs)))
if not report:
    for e in errs[:10]: print('  ' + e)
    sys.exit(1 if errs else 0)
