#!/usr/bin/env python3
# Data for the -Z (strict no-clipping) tests. Fixed seed. Read names start with the case they exercise.
# usage: gen_noclip.py outdir   (writes ref.fa ref.fa.alt se.fq long.fq pe_1.fq pe_2.fq)
import random, sys
out = sys.argv[1]
rnd = random.Random(99)
def rseq(n): return ''.join(rnd.choice('ACGT') for _ in range(n))
comp = str.maketrans('ACGT', 'TGCA')
def rc(s): return s.translate(comp)[::-1]
def mut(s, *pos):
    s = list(s)
    for p in pos: s[p] = rnd.choice([x for x in 'ACGT' if x != s[p]])
    return ''.join(s)
ref = {'c1': rseq(200000), 'c2': rseq(200000), 'c3': rseq(20000)}
ref['c3alt'] = mut(ref['c3'], *range(500, 19500, 97))  # ALT copy of c3
with open(out + '/ref.fa', 'w') as f:
    for c, s in ref.items():
        f.write('>%s\n' % c)
        for i in range(0, len(s), 80): f.write(s[i:i+80] + '\n')
open(out + '/ref.fa.alt', 'w').write('c3alt\t0\tc3\t1\t60\t%dM\t*\t0\t0\n' % len(ref['c3']))
def pick(n, c=None):
    c = c or rnd.choice(['c1', 'c2'])
    st = rnd.randint(1000, len(ref[c]) - n - 1000)
    return c, st, ref[c][st:st+n]
se, lr = [], []
irnd = random.Random(5)  # separate stream, so these cases do not shift the other reads
for i in range(20):
    s = pick(150)[2]
    se.append(('exact_%d' % i, rc(s) if i % 2 else s))
    se.append(('mmend_%d' % i, mut(pick(150)[2], 147 - i % 3)))         # near the read end
    se.append(('mmstart_%d' % i, mut(pick(150)[2], 1 + i % 3)))
    se.append(('mm2end_%d' % i, mut(pick(150)[2], 140, 145)))
for i in range(10):
    se.append(('chim_%d' % i, pick(75, 'c1')[2] + pick(75, 'c2')[2]))
    se.append(('chimtail_%d' % i, pick(120, 'c1')[2] + pick(30, 'c2')[2]))
    se.append(('adapt_%d' % i, pick(110)[2] + 'AGATCGGAAGAGCACACGTCTGAACTCCAGTCACATCACG'))
    n = 5 + i
    se.append(('ovl_%d' % i, rseq(n) + ref['c1'][:150-n]))             # overhangs the contig start
    se.append(('ovr_%d' % i, ref['c1'][-(150-n):] + rseq(n)))          # overhangs the contig end
    c, st, s = pick(200)
    se.append(('del_%d' % i, s[:75] + s[105:180]))                      # 30 bp deletion in the middle
    se.append(('delend_%d' % i, s[:138] + s[141:153]))                  # 3 bp deletion 12 bp from the end
    se.append(('delend8_%d' % i, s[:125] + s[133:158]))                 # 8 bp deletion 25 bp from the end
    se.append(('insend_%d' % i, s[:135] + rseq(6) + s[135:144]))
    se.append(('junk_%d' % i, rseq(150)))
    se.append(('alt_%d' % i, ref['c3alt'][3000+200*i:3150+200*i]))
    c, st, s = pick(2400)
    lr.append(('lrexact_%d' % i, s[:2000]))
    lr.append(('lrdel150_%d' % i, s[:1000] + s[1150:2150]))             # large deletion: patch or gap
    lr.append(('lrdel60_%d' % i, s[:1900] + s[1960:2060]))              # deletion near one end
    lr.append(('lrchim_%d' % i, s[:1000] + pick(1000)[2]))
    lr.append(('lrtail_%d' % i, s[:1500] + rseq(60)))
    lr.append(('lrdel300_%d' % i, s[:1000] + s[1300:2300]))             # longer than 2 x -w: unmapped with -Z
    lr.append(('lrins300_%d' % i, s[:1000] + ''.join(irnd.choice('ACGT') for _ in range(300)) + s[1000:2000]))
def fq(f, name, s): f.write('@%s\n%s\n+\n%s\n' % (name, s, 'I' * len(s)))
with open(out + '/se.fq', 'w') as f:
    for n, s in se: fq(f, n, s)
with open(out + '/long.fq', 'w') as f:
    for n, s in lr: fq(f, n, s)
with open(out + '/pe_1.fq', 'w') as f1, open(out + '/pe_2.fq', 'w') as f2:
    def pair(name, a, b): fq(f1, name + '/1', a); fq(f2, name + '/2', b)
    def frag(c=None):
        fl = max(250, int(rnd.gauss(450, 40)))
        s = pick(fl, c)[2]
        return s[:150], rc(s[-150:])
    for i in range(3000): pair('u_%d' % i, *frag())
    for i in range(20):
        a, b = frag(); pair('pemm_%d' % i, a, mut(b, 147))
        a, b = frag(); pair('resc_%d' % i, a, mut(b, *range(12, 150, 17)))          # no 19 bp seed: needs mate rescue
        a, b = frag(); pair('rescend_%d' % i, a, mut(b, 1, *range(12, 150, 17)))    # ... with a mismatch near an end
        a, b = frag(); pair('resctail_%d' % i, a, mut(b, *range(12, 120, 17))[:120] + rseq(30))
        a, b = frag(); pair('pechim_%d' % i, a, b[:75] + pick(75)[2])
        a, b = frag(); pair('pejunk_%d' % i, a, rseq(150))
        a, b = frag('c3'); pair('pealt_%d' % i, a, b)
