#!/bin/bash
# Byte-identity: (a) no -J: bwa.orig == bwa.tiers; (b) -J m[,c] without a floor: bwa.tie1 (all-ties HEAD) == bwa.tiers.
# usage: regress_tiers.sh [index-prefix: data/ref.fa|alt/ref.fa]
cd ~/bwa-ties; uptime
D=${1:-data/ref.fa}; mkdir -p out
fail=0
cmp_run() { # name ref-binary args...
  n=$1; rb=$2; shift 2
  case "$n" in pe*) in="$D data/pe_1.fq data/pe_2.fq";; *) in="$D data/se.fq";; esac
  ra=$(echo "$@" | sed 's/\(-J [0-9]*,[0-9]*\),0/\1/') # the old binary has no 3rd -J field; a floor of 0 must equal its absence
  prlimit --as=$((16<<30)) ./$rb mem $ra $in 2>/dev/null | grep -v '^@PG' > out/rt.$n.ref.sam
  prlimit --as=$((16<<30)) ./bwa.tiers mem "$@" $in 2>/dev/null | grep -v '^@PG' > out/rt.$n.new.sam
  if cmp -s out/rt.$n.ref.sam out/rt.$n.new.sam; then echo "IDENTICAL $n ($(grep -vc '^@' out/rt.$n.new.sam) recs)"; else echo "DIFFER $n"; fail=1; fi
}
while read -r name args; do cmp_run $name bwa.orig $args; done <<'LIST'
se_default
se_a -a
se_5 -5
se_M -M
se_t8 -t 8
pe_default
pe_a -a
pe_5 -5
pe_P -P
pe_S -S
pe_t8 -t 8
LIST
while read -r name args; do cmp_run $name bwa.tie1 $args; done <<'LIST'
se_J0 -J 0
se_J5 -J 5
se_J0c2 -J 0,2
se_J5c3 -J 5,3,0
se_aJ0 -a -J 0
se_J0_5 -J 0 -5
se_J0_t8 -J 0 -t 8
pe_J0 -J 0
pe_J5 -J 5
pe_J0c2 -J 0,2
pe_J5c3 -J 5,3,0
pe_aJ0 -a -J 0
pe_J0_P -J 0 -P
pe_J0_S -J 0 -S
pe_J0_t8 -J 0 -t 8
LIST
exit $fail
