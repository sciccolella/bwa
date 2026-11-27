#!/bin/bash
# Tier behaviour tests on the gen_tiers.py dataset. usage: tiers.sh [binary]
cd ~/bwa-ties; uptime
bin=${1:-bwa.tiers}; T=data2; SM=~/sw/mamba/envs/msa7/bin/samtools
mkdir -p $T out
if [ ! -f $T/ref.fa.bwt ]; then python3 gen_tiers.py $T && ./bwa.orig index $T/ref.fa 2>/dev/null; fi
fail=0
while read -r mode margin cap floor all; do
  case $mode in pe) in="$T/ref.fa $T/pe_1.fq $T/pe_2.fq"; extra="$T/truth.tsv";; *) in="$T/ref.fa $T/se.fq"; extra="";; esac
  a="-D 0.1"; [ "$all" = 1 ] && a="$a -a"  # deep tiers need a lower -D: chains below 0.5 of the best are dropped before tiering
  o=out/tr.$mode.$margin.$cap.$floor.$all.sam
  prlimit --as=$((16<<30)) ./$bin mem -t 4 $a -J $margin,$cap,$floor $in 2>/dev/null > $o || echo "RUN FAILED"
  r=$(python3 validate_tiers.py $o $mode $margin $cap $floor $all $extra 2>&1 | tail -3 | tr '\n' ' ')
  echo "$mode -J $margin,$cap,$floor all=$all recs=$(grep -vc '^@' $o) :: $r"
  echo "$r" | grep -q ' OK' || fail=1
done <<'LIST'
se 0 0 0 0
se 0 0 14 0
se 0 0 15 0
se 0 0 30 0
se 0 0 40 0
se 0 0 100 0
se 5 0 30 0
se 5 0 0 0
se 15 0 40 0
se 0 3 40 0
se 0 1 40 0
se 5 2 30 0
se 0 0 40 1
pe 0 0 0 0
pe 0 0 10 0
pe 0 0 30 0
pe 0 0 40 0
pe 5 0 30 0
pe 15 0 40 0
pe 0 3 40 0
pe 5 2 30 0
pe 0 0 40 1
LIST
exit $fail
