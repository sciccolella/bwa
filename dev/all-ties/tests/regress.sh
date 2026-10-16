#!/bin/bash
cd ~/bwa-ties; uptime
D=data/ref.fa; mkdir -p out
run() { # name binary args...
  n=$1; b=$2; shift 2
  prlimit --as=$((16<<30)) ./$b mem "$@" 2>/dev/null | grep -v '^@PG' > out/$n.sam
}
fail=0
while read -r name args; do
  for b in orig new; do
    case "$name" in pe*) in="$D data/pe_1.fq data/pe_2.fq";; *) in="$D data/se.fq";; esac
    run $name.$b bwa.$b $args $in
  done
  if cmp -s out/$name.orig.sam out/$name.new.sam; then echo "IDENTICAL $name ($(grep -vc '^@' out/$name.new.sam) recs)"; else echo "DIFFER $name"; fail=1; fi
done <<'LIST'
se_default
se_a -a
se_5 -5
se_M -M
se_t8 -t 8
se_a_t8 -a -t 8
se_Y -Y -T 20
pe_default
pe_a -a
pe_5 -5
pe_M -M
pe_t8 -t 8
pe_P -P
pe_S -S
pe_a_t8 -a -t 8
pe_h -h 1
LIST
exit $fail
