#!/usr/bin/env python3
# Dataset for the -J floor/tier tests. Fixed seed. Separate reference from gen.py.
# Families: one exact copy A of a 400 bp segment plus copies with k mismatches inside the read window
# (read = segment[100:250]; a mismatch costs 5 with the default scoring, so score diff = 5*k).
#   T1 diffs: A 0 | 1mm 5 | 3mm x2 15 | 6mm x3 30        (singleton level between tiers)
#   T2 diffs: A 0 | 2mm x2 10
#   T3 diffs: A 0 | 4mm x12 20 | 8mm x4 40               (big tier, for the per-tier cap)
# SE reads come from A. PE: end with the repeat is read from A, mate from the flank after copy X:
#   <fam>A: X = A (reported hit is the best)   T1B: X = the 1mm copy (reported hit is below A: negative XD)
# usage: gen_tiers.py outdir   (writes ref.fa se.fq pe_1.fq pe_2.fq truth.tsv)
import random, sys
out = sys.argv[1]
rnd = random.Random(777)
def rseq(n): return ''.join(rnd.choice('ACGT') for _ in range(n))
comp = str.maketrans('ACGT', 'TGCA')
def rc(s): return s.translate(comp)[::-1]
L = {'c1': 700000, 'c2': 700000, 'c3': 700000}
cs = list(L)
ref = {c: list(rseq(n)) for c, n in L.items()}
SEG, RL = 400, 150
FAM = {'T1': [(0, 1), (1, 1), (3, 2), (6, 3)], 'T2': [(0, 1), (2, 2)], 'T3': [(0, 1), (4, 12), (8, 4)]}  # (mismatches, copies)
copies = {}  # fam -> list of (mm, contig, pos)
slot = 0
for fam, spec in FAM.items():
    base = rseq(SEG)
    copies[fam] = []
    for mm, n in spec:
        for _ in range(n):
            s = list(base)
            if mm:
                while True:  # mismatch positions: central window, spaced >= 7, so each costs exactly 5
                    pos = sorted(rnd.sample(range(122, 229), mm))
                    if all(b - a >= 7 for a, b in zip(pos, pos[1:])): break
                for p in pos: s[p] = rnd.choice([x for x in 'ACGT' if x != base[p]])
            c = cs[slot % 3]; p = 2000 + 1500 * (slot // 3)
            ref[c][p:p+SEG] = s
            copies[fam].append((mm, c, p)); slot += 1
ref = {c: ''.join(v) for c, v in ref.items()}
with open(out + '/ref.fa', 'w') as f:
    for c in ref:
        f.write('>%s\n' % c)
        for i in range(0, len(ref[c]), 80): f.write(ref[c][i:i+80] + '\n')
planted_end = 2000 + 1500 * (slot // 3 + 1)
def q(n): return 'I' * n
def window(c, p): return ref[c][p+100:p+100+RL]
with open(out + '/se.fq', 'w') as f:
    for fam in FAM:
        mm, c, p = copies[fam][0]
        for i in range(8):
            s = window(c, p)
            if i % 2: s = rc(s)
            f.write('@%s_%d\n%s\n+\n%s\n' % (fam, i, s, q(RL)))
    for i in range(300):  # unique reads
        c = rnd.choice(cs); st = rnd.randint(planted_end, L[c] - 1000)
        f.write('@U_%d\n%s\n+\n%s\n' % (i, ref[c][st:st+RL], q(RL)))
truth = open(out + '/truth.tsv', 'w')
with open(out + '/pe_1.fq', 'w') as f1, open(out + '/pe_2.fq', 'w') as f2:
    def pair(name, c_rep, p_rep, c_mate, p_mate, k, root_diff):
        a = window(c_rep, p_rep)  # repeat end, from A
        fl = 400 + rnd.randint(-20, 20)
        st = p_mate + 100
        b = rc(ref[c_mate][st+fl-RL:st+fl])  # mate in the flank right after the chosen copy
        swap = k % 2
        r1, r2 = (b, a) if swap else (a, b)
        if swap: a, b = b, a
        f1.write('@%s/1\n%s\n+\n%s\n' % (name, r1, q(RL)))
        f2.write('@%s/2\n%s\n+\n%s\n' % (name, r2, q(RL)))
        truth.write('%s\t%d\t%d\n' % (name, 2 if swap else 1, root_diff * 5))
    for fam, tag, which, rd in [('T1', 'T1A', 0, 0), ('T1', 'T1B', 1, 1), ('T2', 'T2A', 0, 0), ('T3', 'T3A', 0, 0)]:
        mm, c, p = copies[fam][0]
        mm2, c2, p2 = copies[fam][which]
        for k in range(8):
            pair('%s_%d' % (tag, k), c, p, c2, p2, k, mm2)
    for i in range(2000):  # unique pairs for the insert size estimate
        c = rnd.choice(cs); fl = max(200, int(rnd.gauss(400, 30)))
        st = rnd.randint(planted_end, L[c] - 1000)
        a = ref[c][st:st+RL]; b = rc(ref[c][st+fl-RL:st+fl])
        f1.write('@PU_%d/1\n%s\n+\n%s\n' % (i, a, q(RL))); f2.write('@PU_%d/2\n%s\n+\n%s\n' % (i, b, q(RL)))
