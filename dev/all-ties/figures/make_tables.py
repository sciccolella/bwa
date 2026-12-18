#!/usr/bin/env python3
# Markdown tag tables for the README section "How -J works", generated from the real output
# (example_se.tsv, example_pe.tsv). Writes table_se.md and table_pe.md. usage: make_tables.py
import csv

def fmt(rs, tags_xt):
    xd = ', '.join(r['XD'] for r in rs)
    return '`%s` | %s | %s | %s' % (
        ', '.join(r['AS'] for r in rs), rs[0]['XJ'], xd, rs[0]['XT'] if tags_xt else '-')

def table(path, rows, cmds, read, out, extra=None):
    L = ['| command | AS of the records | `XJ` | `XD` | `XT` |', '|---|---|---|---|---|']
    for c in cmds:
        recs = [r for r in rows if r['cmd'] == c and r['read'] == read]
        # group by (XJ, XT): records come in tier order
        gs, cur = [], None
        for r in recs:
            if cur is None or (r['XJ'], r['XT']) != (cur[0]['XJ'], cur[0]['XT']): cur = [r]; gs.append(cur)
            else: cur.append(r)
        for i, g in enumerate(gs):
            L.append('| %s | %s |' % ('`bwa mem %s ref.fa reads.fq`' % c if i == 0 else '', fmt(g, g[0]['XT'] != '.')))
    open(out, 'w').write('\n'.join(L) + '\n')

se = list(csv.DictReader(open('example_se.tsv'), delimiter='\t'))
table('', se, ['-J 0', '-J 5', '-J 5,2', '-D 0.1 -J 0,0,30', '-D 0.1 -J 5,0,30', '-D 0.1 -J 5,2,30', '-J 0,0,30', '-D 0.9 -J 0,0,30'], 'rep', 'table_se.md')

pe = list(csv.DictReader(open('example_pe.tsv'), delimiter='\t'))
L = ['| command | end | AS of the records | `XJ` | `XD` | `XT` |', '|---|---|---|---|---|---|']
for c in ['-J 0', '-D 0.1 -J 0,0,30', '-D 0.1 -J 5,0,30']:
    first = True
    for end, flags in (('repeat end', ('99', '355')), ('mate end', ('147',))):
        recs = [r for r in pe if r['cmd'] == c and r['read'] == 'pair_0' and r['flag'] in flags]
        gs, cur = [], None
        for r in recs:
            if cur is None or (r['XJ'], r['XT']) != (cur[0]['XJ'], cur[0]['XT']): cur = [r]; gs.append(cur)
            else: cur.append(r)
        for i, g in enumerate(gs):
            L.append('| %s | %s | %s |' % ('`bwa mem %s ref.fa r1.fq r2.fq`' % c if first else '', end if i == 0 else '', fmt(g, g[0]['XT'] != '.')))
            first = False
open('table_pe.md', 'w').write('\n'.join(L) + '\n')
