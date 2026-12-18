#!/bin/bash
# Run the README example commands on the toy data (run on genml-mendel).
# usage: run_readme.sh   (expects ~/bwa-ties/readme/{gen_readme.py,src/} ; writes ~/bwa-ties/readme/out/example_*.tsv)
set -e
W=~/bwa-ties/readme; cd $W; uptime
mkdir -p data out
[ -f data/ref.fa ] || python3 gen_readme.py data
B=$W/bwa.readme
[ -f data/ref.fa.bwt ] || $B index data/ref.fa 2>/dev/null
# extract(sam, label): one line per record of reads rep/pair_*: FLAG RNAME POS MAPQ AS XJ XD XT
ext() { awk -v L="$2" 'BEGIN{OFS="\t"} !/^@/ && ($1=="rep" || $1 ~ /^pair_/) {
    as=xj=xd=xt="."; for(i=12;i<=NF;i++){ if($i~/^AS:i:/)as=substr($i,6); else if($i~/^XJ:i:/)xj=substr($i,6);
      else if($i~/^XD:i:/)xd=substr($i,6); else if($i~/^XT:i:/)xt=substr($i,6) }
    print L,$1,$2,$3,$4,$5,as,xj,xd,xt}' "$1"; }
printf 'cmd\tread\tflag\trname\tpos\tmapq\tAS\tXJ\tXD\tXT\n' > out/example_se.tsv
cp out/example_se.tsv out/example_pe.tsv
run() { # mode label opts...
  local mode=$1 lab=$2; shift 2
  if [ $mode = se ]; then in="data/ref.fa data/se.fq"; else in="data/ref.fa data/pe_1.fq data/pe_2.fq"; fi
  prlimit --as=$((16<<30)) $B mem -t 4 "$@" $in 2>/dev/null > out/$mode.$lab.sam
  ext out/$mode.$lab.sam "${*:-(none)}" >> out/example_$mode.tsv
}
run se plain
run se J0 -J 0
run se J5 -J 5
run se J5_2 -J 5,2
run se D05_J0_0_30 -J 0,0,30
run se D01_J0_0_30 -D 0.1 -J 0,0,30
run se D01_J5_0_30 -D 0.1 -J 5,0,30
run se D01_J5_2_30 -D 0.1 -J 5,2,30
run se D09_J0_0_30 -D 0.9 -J 0,0,30
run se a -a
run se a_D01 -a -D 0.1
run pe plain
run pe J0 -J 0
run pe J5 -J 5
run pe D01_J0_0_30 -D 0.1 -J 0,0,30
run pe D01_J5_0_30 -D 0.1 -J 5,0,30
run pe a_D01 -a -D 0.1
