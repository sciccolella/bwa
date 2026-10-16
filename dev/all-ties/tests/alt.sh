#!/bin/bash
cd ~/bwa-ties
bash build.sh ~/bwa-ties/new ~/bwa-ties/bwa.new | tail -1
bash build.sh ~/bwa-ties/asan ~/bwa-ties/bwa.asan asan | tail -1
for v in "1" "1,2" "0,0" "" "a" "1," "1,2,3" "-1" "3,-1"; do ./bwa.new mem -J "$v" data/ref.fa data/se.fq >/dev/null 2>out/e.err; echo "-J '$v' rc=$? $(grep -c '^\[E::' out/e.err)"; done
# ALT index: c3 as ALT
mkdir -p alt; for f in data/ref.fa*; do ln -sf ~/bwa-ties/$f alt/$(basename $f); done
printf 'c3\t0\t*\t0\t0\t*\t*\t0\t0\n' > alt/ref.fa.alt
fail=0
for m in se pe; do
  case $m in pe) in="alt/ref.fa data/pe_1.fq data/pe_2.fq";; *) in="alt/ref.fa data/se.fq";; esac
  for a in "" "-a"; do
    ./bwa.orig mem -t 4 $a $in 2>/dev/null | grep -v '^@PG' > out/alt.o.sam
    ./bwa.new  mem -t 4 $a $in 2>/dev/null | grep -v '^@PG' > out/alt.n.sam
    cmp -s out/alt.o.sam out/alt.n.sam && echo "ALT regress $m [$a] IDENTICAL ($(grep -vc '^@' out/alt.n.sam) recs, alt-hits=$(awk '!/^@/&&$3=="c3"' out/alt.n.sam | wc -l))" || { echo "ALT regress $m [$a] DIFFER"; fail=1; }
  done
  for j in "-J 0" "-J 5,2" "-a -J 0"; do
    ./bwa.asan mem -t 4 $j $in > out/alt.j.sam 2> out/alt.err; rc=$?
    all=0; [[ "$j" == *a* ]] && all=1
    echo "ALT asan $m [$j] rc=$rc sanitizer-lines=$(grep -c Sanitizer out/alt.err) recs=$(grep -vc '^@' out/alt.j.sam) alt-tagged=$(awk '!/^@/&&$3=="c3"&&/XJ:i/' out/alt.j.sam | wc -l)"
    python3 validate.py out/alt.j.sam $m $( [ "$j" = "-J 5,2" ] && echo "5 2" || echo "0 0") $all | grep -E "FAIL|^OK"
  done
done
exit $fail
