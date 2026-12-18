#!/usr/bin/env python3
# Toy data for the README section "How -J works". Fixed seed.
# One 400 bp segment is planted in 10 copies, with k mismatches inside the read window each
# (a mismatch costs 5 with the default scoring: AS = 150 - 5k for a 150 bp read).
#   copies (mismatches): 0, 0, 1, 3, 3, 4, 5, 6, 6, 10   ->   AS 150 150 145 135 135 130 125 120 120 100
# SE read "rep": taken from the first exact copy (plus 50 unique reads).
# PE pairs: the repeat end comes from the first exact copy, the mate from the flank after the
#   1-mismatch copy, so the reported hit of the repeat end is the AS 145 copy (not the best: negative XD).
# usage: gen_readme.py outdir   (writes ref.fa se.fq pe_1.fq pe_2.fq copies.tsv)
import random, sys
out = sys.argv[1]
rnd = random.Random(4242)
def rseq(n): return ''.join(rnd.choice('ACGT') for _ in range(n))
comp = str.maketrans('ACGT', 'TGCA')
def rc(s): return s.translate(comp)[::-1]
L = {'c1': 500000, 'c2': 500000, 'c3': 500000}
cs = list(L)
ref = {c: list(rseq(n)) for c, n in L.items()}
SEG, RL = 400, 150
MM = [0, 0, 1, 3, 3, 4, 5, 6, 6, 10]
base = rseq(SEG)
copies = []  # (mm, contig, pos)
for slot, mm in enumerate(MM):
    s = list(base)
    if mm:
        while True:  # mismatch positions in the central window, spaced >= 7, so each costs exactly 5
            pos = sorted(rnd.sample(range(122, 229), mm))
            if all(b - a >= 7 for a, b in zip(pos, pos[1:])): break
        for p in pos: s[p] = rnd.choice([x for x in 'ACGT' if x != base[p]])
    c = cs[slot % 3]; p = 2000 + 1500 * (slot // 3)
    ref[c][p:p+SEG] = s
    copies.append((mm, c, p))
ref = {c: ''.join(v) for c, v in ref.items()}
with open(out + '/ref.fa', 'w') as f:
    for c in ref:
        f.write('>%s\n' % c)
        for i in range(0, len(ref[c]), 80): f.write(ref[c][i:i+80] + '\n')
with open(out + '/copies.tsv', 'w') as f:
    f.write('copy\tcontig\tpos\tmismatches\n')
    for i, (mm, c, p) in enumerate(copies): f.write('%d\t%s\t%d\t%d\n' % (i, c, p, mm))
planted_end = 2000 + 1500 * (len(MM) // 3 + 1)
def q(n): return 'I' * n
def window(c, p): return ref[c][p+100:p+100+RL]
mm0, c0, p0 = copies[0]
with open(out + '/se.fq', 'w') as f:
    f.write('@rep\n%s\n+\n%s\n' % (window(c0, p0), q(RL)))
    for i in range(50):  # unique reads, so the run looks like a normal one
        c = rnd.choice(cs); st = rnd.randint(planted_end, L[c] - 1000)
        f.write('@U_%d\n%s\n+\n%s\n' % (i, ref[c][st:st+RL], q(RL)))
mmx, cx, px = copies[2]  # the 1-mismatch copy
with open(out + '/pe_1.fq', 'w') as f1, open(out + '/pe_2.fq', 'w') as f2:
    for k in range(2):
        a = window(c0, p0)
        fl = 400 + rnd.randint(-20, 20)
        st = px + 100
        b = rc(ref[cx][st+fl-RL:st+fl])
        f1.write('@pair_%d/1\n%s\n+\n%s\n' % (k, a, q(RL)))
        f2.write('@pair_%d/2\n%s\n+\n%s\n' % (k, b, q(RL)))
    for i in range(2000):  # unique pairs for the insert size estimate
        c = rnd.choice(cs); fl = max(200, int(rnd.gauss(400, 30)))
        st = rnd.randint(planted_end, L[c] - 1000)
        a = ref[c][st:st+RL]; b = rc(ref[c][st+fl-RL:st+fl])
        f1.write('@PU_%d/1\n%s\n+\n%s\n' % (i, a, q(RL))); f2.write('@PU_%d/2\n%s\n+\n%s\n' % (i, b, q(RL)))
