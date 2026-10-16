#!/usr/bin/env python3
# Synthetic reference + error-free reads for the bwa -J tests. Fixed seed.
import random, sys
out = sys.argv[1]
rnd = random.Random(12345)
def rseq(n): return ''.join(rnd.choice('ACGT') for _ in range(n))
comp = str.maketrans('ACGT', 'TGCA')
def rc(s): return s.translate(comp)[::-1]
L = {'c1': 700000, 'c2': 700000, 'c3': 600000}
ref = {c: list(rseq(n)) for c, n in L.items()}
SEG = 400
FL = 1000  # unique flank kept on both sides of every planted copy (it is just the random background)
fams = {}  # name -> list of (contig, pos)
def plant(name, seq, places):
    fams[name] = []
    for c, p in places:
        ref[c][p:p+len(seq)] = list(seq)
        fams[name].append((c, p))
seqs = {n: rseq(SEG) for n in ['R2', 'R3', 'R10', 'RM', 'RB']}
plant('R2', seqs['R2'], [('c1', 50000), ('c3', 300000)])
plant('R3', seqs['R3'], [('c1', 120000), ('c2', 400000), ('c3', 100000)])
cs = ['c1', 'c2', 'c3']
plant('R10', seqs['R10'], [(cs[i % 3], 150000 + 40000 * i) for i in range(10)])
mm = list(seqs['RM']); mm[200] = {'A': 'C', 'C': 'G', 'G': 'T', 'T': 'A'}[mm[200]]
plant('RM', seqs['RM'], [('c1', 520000)])
ref['c3'][450000:450000+SEG] = mm
fams['RM'].append(('c3', 450000))
# RB: first half at the end of c1, second half at the start of c2, plus one intact copy on c3
rb = seqs['RB']
ref['c1'][L['c1']-200:] = list(rb[:200])
ref['c2'][:200] = list(rb[200:])
ref['c3'][550000:550000+SEG] = list(rb)
fams['RB'] = [('c3', 550000)]
ref = {c: ''.join(v) for c, v in ref.items()}
with open(out + '/ref.fa', 'w') as f:
    for c in ref:
        f.write('>%s\n' % c)
        s = ref[c]
        for i in range(0, len(s), 80): f.write(s[i:i+80] + '\n')
planted = [(c, p - 50, p + SEG + 50) for v in fams.values() for c, p in v] + [('c1', L['c1'] - 250, L['c1']), ('c2', 0, 250)]
def clean(c, a, b): return not any(c == pc and a < pe and b > ps for pc, ps, pe in planted)
def pick(c, span):
    while True:
        st = rnd.randint(2000, L[c] - 2000 - span)
        if clean(c, st, st + span): return st
def q(n): return 'I' * n
RL = 150
def se_read(c, pos, name, f):
    s = ref[c][pos:pos+RL]
    if rnd.random() < 0.5: s = rc(s)
    f.write('@%s\n%s\n+\n%s\n' % (name, s, q(len(s))))
with open(out + '/se.fq', 'w') as f:
    n = 0
    for fam in ['R2', 'R3', 'R10', 'RM', 'RB']:
        for c, p in fams[fam]:
            for _ in range(15):
                if fam == 'RM': off = rnd.randint(60, 190)       # always covers the mismatch at 200
                elif fam == 'RB': off = rnd.randint(0, SEG - RL) # intact copy; partial hits at the boundary
                else: off = rnd.randint(0, SEG - RL)
                se_read(c, p + off, '%s_%s_%d' % (fam, c, n), f); n += 1
    for i in range(600):
        c = rnd.choice(cs)
        se_read(c, pick(c, RL), 'U_%d' % i, f)
# PE: one end inside a repeat copy, the other in the unique flank right after it (fragment ~400)
with open(out + '/pe_1.fq', 'w') as f1, open(out + '/pe_2.fq', 'w') as f2:
    n = 0
    for fam in ['R2', 'R3', 'R10', 'RM']:
        for c, p in fams[fam]:
            for _ in range(15):
                st = p + rnd.randint(200, 250)
                fl = rnd.randint(380, 420)
                a = ref[c][st:st+RL]
                b = rc(ref[c][st+fl-RL:st+fl])
                if rnd.random() < 0.5: a, b = b, a
                nm = '%s_%s_%d' % (fam, c, n); n += 1
                f1.write('@%s/1\n%s\n+\n%s\n' % (nm, a, q(RL)))
                f2.write('@%s/2\n%s\n+\n%s\n' % (nm, b, q(RL)))
    # unique pairs, enough to estimate the insert size distribution
    for i in range(2000):
        c = rnd.choice(cs)
        fl = int(rnd.gauss(400, 30)); fl = max(fl, 200)
        st = pick(c, fl)
        a = ref[c][st:st+RL]; b = rc(ref[c][st+fl-RL:st+fl])
        if rnd.random() < 0.5: a, b = b, a
        f1.write('@PU_%d/1\n%s\n+\n%s\n' % (i, a, q(RL)))
        f2.write('@PU_%d/2\n%s\n+\n%s\n' % (i, b, q(RL)))
# Appended families (do not shift the earlier random stream):
#  PM: end1 covers the RM mismatch (position 200), mate in the flank after the same copy
#  PN: end1 is taken from the clean RM copy (c1) but its mate comes from the flank of the mismatch copy (c3),
#      so pairing must choose the lower-scoring copy for end1 (XD < 0 on the old SE parent)
with open(out + '/pe_1.fq', 'a') as f1, open(out + '/pe_2.fq', 'a') as f2:
    (c1, p1), (c3, p3) = fams['RM'][0], fams['RM'][1]
    n = 0
    for fam in ['PM', 'PN']:
        for k in range(20):
            st = rnd.randint(100, 200)
            fl = 550 + rnd.randint(0, 20) - st
            if fam == 'PM':
                cc, pp = (c1, p1) if k % 2 == 0 else (c3, p3)
                a = ref[cc][pp+st:pp+st+RL]; b = rc(ref[cc][pp+st+fl-RL:pp+st+fl])
            else:
                a = ref[c1][p1+st:p1+st+RL]; b = rc(ref[c3][p3+st+fl-RL:p3+st+fl])
            if k % 4 >= 2: a, b = b, a
            f1.write('@%s_%d/1\n%s\n+\n%s\n' % (fam, n, a, q(RL)))
            f2.write('@%s_%d/2\n%s\n+\n%s\n' % (fam, n, b, q(RL)))
            n += 1
