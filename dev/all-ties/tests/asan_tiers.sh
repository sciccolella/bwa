#!/bin/bash
# ASan/LSan runs of the tier code on the gen_tiers.py dataset (data2) and the gen.py dataset (data), plus the ALT index.
cd ~/bwa-ties; uptime
export ASAN_OPTIONS=detect_leaks=1
fail=0
run() { # label index reads... -- args
  lab=$1; shift
  ./bwa.tiers_asan mem -t 4 "$@" > out/at.sam 2> out/at.err; rc=$?
  n=$(grep -c 'ERROR: AddressSanitizer\|LeakSanitizer' out/at.err)
  echo "asan $lab rc=$rc recs=$(grep -vc '^@' out/at.sam) asan-lines=$n"
  [ $rc -ne 0 -o $n -ne 0 ] && fail=1
}
for args in "-D 0.1 -J 0,0,40" "-D 0.1 -J 5,2,30" "-D 0.1 -a -J 0,0,40" "-D 0.1 -J 0,1,40" "-D 0.1 -J 0,0,40 -5" "-D 0.1 -J 0,0,40 -M -Y"; do
  run "se data2 [$args]" $args data2/ref.fa data2/se.fq
  run "pe data2 [$args]" $args data2/ref.fa data2/pe_1.fq data2/pe_2.fq
done
for args in "-J 0,0,10" "-J 5,2,20" "-a -J 0,0,50" "-D 0.1 -J 0,0,100"; do
  run "se data [$args]" $args data/ref.fa data/se.fq
  run "pe data [$args]" $args data/ref.fa data/pe_1.fq data/pe_2.fq
  run "se ALT [$args]" $args alt/ref.fa data/se.fq
  run "pe ALT [$args]" $args alt/ref.fa data/pe_1.fq data/pe_2.fq
done
run "-P data2" -D 0.1 -J 0,0,40 -P data2/ref.fa data2/pe_1.fq data2/pe_2.fq
run "-S data2" -D 0.1 -J 0,0,40 -S data2/ref.fa data2/pe_1.fq data2/pe_2.fq
paste - - - - < data2/pe_1.fq > out/a1; paste - - - - < data2/pe_2.fq > out/a2
paste -d'\n' out/a1 out/a2 | tr '\t' '\n' > out/inter2.fq
run "-p data2" -D 0.1 -J 0,0,40 -p data2/ref.fa out/inter2.fq
for e in "1,2,3,4" "1,,2" "1,2,-3" "1,2,x" "1,2," ""; do ./bwa.tiers mem -J "$e" data/ref.fa data/se.fq >/dev/null 2>out/e.err; echo "-J '$e' rc=$? errs=$(grep -c '^\[E::' out/e.err)"; done
exit $fail
