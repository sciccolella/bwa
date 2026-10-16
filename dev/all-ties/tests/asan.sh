#!/bin/bash
cd ~/bwa-ties; uptime
D=data/ref.fa; SM=~/sw/mamba/envs/msa7/bin/samtools
echo "-- ASan runs"
export ASAN_OPTIONS=detect_leaks=1
for args in "-J 0" "-J 5,2" "-a -J 0" "-J 0 -5" "-J 0 -M" "-J 0 -Y -T 20"; do
  for mode in se pe; do
    case $mode in pe) in="$D data/pe_1.fq data/pe_2.fq";; *) in="$D data/se.fq";; esac
    ./bwa.asan mem -t 4 $args $in > out/asan.sam 2> out/asan.err; rc=$?
    echo "asan [$args] $mode rc=$rc recs=$(grep -vc '^@' out/asan.sam) asan-lines=$(grep -c 'ERROR: AddressSanitizer\|LeakSanitizer' out/asan.err)"
  done
done
# modes that route through no_pairing / interleaved
./bwa.asan mem -t 4 -J 0 -P $D data/pe_1.fq data/pe_2.fq > out/asan.sam 2> out/asan.err; echo "asan -P rc=$? asan-lines=$(grep -c Sanitizer out/asan.err)"
python3 validate.py out/asan.sam se 0 0 0 2>&1 | tail -2
./bwa.asan mem -t 4 -J 0 -S $D data/pe_1.fq data/pe_2.fq > out/asan.sam 2> out/asan.err; echo "asan -S rc=$? asan-lines=$(grep -c Sanitizer out/asan.err)"
paste -d'\n' <(awk 'NR%4==1||NR%4==2||NR%4==3||NR%4==0' data/pe_1.fq | paste - - - -) <(paste - - - - < data/pe_2.fq) | tr '\t' '\n' > out/inter.fq
./bwa.asan mem -t 4 -J 0 -p $D out/inter.fq > out/asan.sam 2> out/asan.err; echo "asan -p rc=$? recs=$(grep -vc '^@' out/asan.sam) asan-lines=$(grep -c Sanitizer out/asan.err)"
python3 validate.py out/asan.sam pe 0 0 0 2>&1 | tail -2
