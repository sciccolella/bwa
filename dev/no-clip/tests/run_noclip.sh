#!/bin/bash
# -Z tests (run on genml-mendel). Needs in ~/bwa-ties/noclip: gen_noclip.py check_noclip.py, binaries bwa.new and bwa.asan,
# and the baseline ~/bwa-ties/readme/bwa.readme (same code as 683545d).
W=~/bwa-ties/noclip; cd $W; uptime
mkdir -p data out
[ -f data/ref.fa ] || python3 gen_noclip.py data
[ -f data/ref.fa.bwt ] || ./bwa.new index data/ref.fa 2>/dev/null
BASE=~/bwa-ties/readme/bwa.readme
lim="prlimit --as=$((16<<30))"
fail=0

echo "== 1. without -Z: identical to the baseline"
same=0; diff=0
for set in "noclip:$W/data:se" "noclip:$W/data:long" "noclip:$W/data:pe" "gen:$HOME/bwa-ties/data:se" "gen:$HOME/bwa-ties/data:pe" "tiers:$HOME/bwa-ties/data2:se" "tiers:$HOME/bwa-ties/data2:pe"; do
  IFS=: read -r tag d mode <<< "$set"
  if [ $mode = pe ]; then in="$d/ref.fa $d/pe_1.fq $d/pe_2.fq"; else in="$d/ref.fa $d/$mode.fq"; fi
  for a in "" "-a" "-5" "-M" "-Y" "-P" "-S" "-t 2" "-J 0" "-J 5,2" "-D 0.1 -J 0,0,40" "-a -J 0" "-L 0" "-L 100" "-x intractg" "-x pacbio"; do
    $lim $BASE mem $a $in 2>/dev/null | grep -v '^@PG' > out/reg.ref.sam
    $lim ./bwa.new mem $a $in 2>/dev/null | grep -v '^@PG' > out/reg.new.sam
    if cmp -s out/reg.ref.sam out/reg.new.sam; then same=$((same+1)); else diff=$((diff+1)); echo "DIFFER $tag $mode [$a]"; fail=1; fi
  done
done
echo "identical=$same differ=$diff"

echo "== 2. with -Z: no clipping anywhere"
for bin in bwa.new bwa.asan; do
  for mode in se long pe; do
    if [ $mode = pe ]; then fq="data/pe_1.fq data/pe_2.fq"; else fq="data/$mode.fq"; fi
    for a in "" "-a" "-5" "-M" "-Y" "-P" "-S" "-u" "-J 0" "-J 5,2" "-D 0.1 -J 0,0,40" "-a -J 0" "-L 0" "-L 100" "-x intractg" "-x pacbio" "-x ont2d" "-T 0" "-j"; do
      ASAN_OPTIONS=detect_leaks=1 ./$bin mem -t 2 -Z $a data/ref.fa $fq > out/z.sam 2> out/z.err; rc=$?
      san=$(grep -c 'AddressSanitizer\|LeakSanitizer\|Assertion' out/z.err)
      r=$(python3 check_noclip.py out/z.sam $fq); crc=$?
      case "$a" in *-x*|*-T*) r=$(echo "$r" | sed 's/ AS!=recomputed=[^ ]*//');; esac
      [ $rc -eq 0 -a $san -eq 0 -a $crc -eq 0 ] || { fail=1; echo "FAIL $bin $mode [$a] rc=$rc san=$san"; }
      [ $bin = bwa.new ] && echo "$mode [$a] $r"
    done
  done
  echo "$bin done"
done
# tier and gen data sets, too
for d in $HOME/bwa-ties/data $HOME/bwa-ties/data2; do
  for mode in se pe; do
    if [ $mode = pe ]; then fq="$d/pe_1.fq $d/pe_2.fq"; else fq="$d/se.fq"; fi
    for a in "" "-a" "-J 0" "-D 0.1 -J 0,0,40"; do
      ./bwa.asan mem -t 2 -Z $a $d/ref.fa $fq > out/z.sam 2> out/z.err; rc=$?
      san=$(grep -c 'AddressSanitizer\|LeakSanitizer\|Assertion' out/z.err)
      r=$(python3 check_noclip.py out/z.sam $fq) || fail=1
      [ $rc -eq 0 -a $san -eq 0 ] || { fail=1; echo "FAIL asan $d $mode [$a]"; }
      echo "$(basename $d) $mode [$a] $r"
    done
  done
done

echo "== 3. per case, default vs -Z (mapped primaries / records with S or H / median AS)"
for mode in se long pe; do
  if [ $mode = pe ]; then fq="data/pe_1.fq data/pe_2.fq"; else fq="data/$mode.fq"; fi
  ./bwa.new mem -t 2 data/ref.fa $fq 2>/dev/null > out/$mode.def.sam
  ./bwa.new mem -t 2 -Z data/ref.fa $fq 2>/dev/null > out/$mode.z.sam
  echo "-- $mode"; python3 check_noclip.py out/$mode.def.sam $fq --report-only; python3 check_noclip.py out/$mode.z.sam $fq --report-only
  python3 - out/$mode.def.sam out/$mode.z.sam <<'PY'
import sys, collections, statistics, re
res = []
for p in sys.argv[1:]:
    d = collections.defaultdict(lambda: [0, 0, []])
    for l in open(p):
        if l[0] == '@': continue
        f = l.split('\t'); flag = int(f[1]); case = f[0].rsplit('_', 1)[0]
        if case == 'u' or (case.startswith(('pe', 'resc')) and not flag & 0x80): continue  # PE: the altered end is read 2
        d[case][1] += bool(re.search('[SH]', f[5]))
        if flag & 0x904: continue
        d[case][0] += 1
        m = re.search(r'AS:i:(\d+)', l)
        if m: d[case][2].append(int(m.group(1)))
    res.append(d)
for c in sorted(set(res[0]) | set(res[1])):
    print('%-10s ' % c + '   |   '.join('mapped=%-3d clipped=%-3d AS=%s' % (r[c][0], r[c][1], statistics.median(r[c][2]) if r[c][2] else '-') for r in res))
PY
done
echo "exit=$fail"
exit $fail
