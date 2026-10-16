#!/bin/bash
cd ~/bwa-ties; uptime
D=data/ref.fa; SM=~/sw/mamba/envs/msa7/bin/samtools
bin=${1:-bwa.new}; pre=${2:-out/j}
while read -r name mode margin cap all args; do
  case $mode in pe) in="$D data/pe_1.fq data/pe_2.fq";; *) in="$D data/se.fq";; esac
  prlimit --as=$((16<<30)) ./$bin mem -t 4 $args $in 2>$pre.$name.err > $pre.$name.sam || echo "RUN FAILED $name"
  echo "== $name ($args) recs=$(grep -vc '^@' $pre.$name.sam)"
  python3 validate.py $pre.$name.sam $mode $margin $cap $all
  $SM quickcheck $pre.$name.sam 2>&1 | head -2
  $SM view -bS $pre.$name.sam 2>/dev/null > $pre.$name.bam; $SM quickcheck $pre.$name.bam && echo quickcheck-ok
  echo "  XJ>1 records: $($SM view -e '[XJ]>1' $pre.$name.bam | wc -l)"
done <<'LIST'
se_J0 se 0 0 0 -J 0
se_J5 se 5 0 0 -J 5
se_J0c2 se 0 2 0 -J 0,2
se_aJ0 se 0 0 1 -a -J 0
pe_J0 pe 0 0 0 -J 0
pe_J5 pe 5 0 0 -J 5
pe_J0c2 pe 0 2 0 -J 0,2
pe_aJ0 pe 0 0 1 -a -J 0
LIST
