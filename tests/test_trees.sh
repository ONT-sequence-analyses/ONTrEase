#!/usr/bin/env bash
# TrEase tree methods (FastME / RAxML-NG / MrBayes) and merged support values with stand-in programs
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; LIB="$HERE/../lib"
B="$HERE/../bin/ONTrEase"
T="$(mktemp -d)"; EUPID=""; trap '[ -z "$EUPID" ] || kill "$EUPID" 2>/dev/null || true; rm -rf "$T"' EXIT
printf 'ENV_BIN=%s/mock_bin\nBLAST_DB=%s/nt\nTHREADS=2\n' "$HERE" "$T" > "$T/test.conf"
export no_proxy=127.0.0.1 NO_PROXY=127.0.0.1
fail=0; ok() { echo "  ok    $*"; }; bad() { echo "  FAIL  $*"; fail=1; }
t() { local d="$1"; shift; if "$@" >"$T/last.log" 2>&1; then ok "$d"; else bad "$d"; sed 's/^/        /' "$T/last.log" | tail -15; fi; }
tf() { local d="$1"; shift; if "$@" >"$T/last.log" 2>&1; then bad "$d (should have failed)"; else ok "$d"; fi; }
has() { [ -s "$1" ] && ok "exists: ${1#"$T"/}" || bad "missing: ${1#"$T"/}"; }
hasnot() { [ ! -e "$1" ] && ok "absent: ${1#"$T"/}" || bad "should not exist: ${1#"$T"/}"; }
logq() { grep -q -- "$1" "$T/last.log" && ok "$2" || { bad "$2 (no '$1' in the output)"; tail -6 "$T/last.log" | sed 's/^/        /'; }; }
fileq() { grep -q -e "$1" "$2" && ok "$3" || { bad "$3 (no '$1' in ${2#"$T"/})"; tail -4 "$2" | sed 's/^/        /'; }; }
nofileq() { ! grep -q -- "$1" "$2" 2>/dev/null && ok "$3" || bad "$3 ('$1' found in ${2#"$T"/})"; }
col() { awk -F'\t' -v c="$2" 'NR==1{for(i=1;i<=NF;i++) if($i==c) k=i; next} {print $k}' "$1"; }   # col FILE NAME -> values
C="-c $T/test.conf"

echo "-- TrEase: tree methods"
mkdir -p "$T/phin"
python3 - "$HERE/mock_bin/mocktool.py" "$T/phin/reads.fasta" <<'PY'
import subprocess, sys, random
mt, out = sys.argv[1], sys.argv[2]
subj = lambda acc, a, b: subprocess.check_output(["python3", mt, "subject", acc, str(a), str(b)], text=True).strip()
rnd = random.Random(7); reads = {}
for i, (acc, a) in enumerate([("SUBJ1.1", 500), ("SUBJ2.1", 900), ("SUBJ3.1", 1300), ("SUBJ1.1", 1700), ("SUBJ2.1", 300)]):
    reads[f"q{i}"] = "".join(rnd.choice("ACGT") for _ in range(10)) + subj(acc, a, a + 89)
open(out, "w").write("".join(f">{k}\n{v}\n" for k, v in reads.items()))
PY
PHX="$B TrEase -i $T/phin/reads.fasta --blast-db $T/nt $C"
export MOCK_RAXML_ARGS="$T/rx.txt" MOCK_MB_ARGS="$T/mb.txt" MOCK_FASTME_ARGS="$T/fm.txt"
: > "$T/fm.txt"; : > "$T/rx.txt"
t "default: FastME only"                     $PHX -o "$T/p1"
D="$T/p1/03_TrEase/reads"
has "$D/tree.nwk"; has "$D/trees/fastme/tree.nwk"; has "$D/trees/fastme/tree.png"; hasnot "$D/trees/merged_support"; hasnot "$D/trees/raxml-ng"; hasnot "$D/trees/mrbayes"
[ ! -s "$T/rx.txt" ] && ok "  raxml-ng not called" || bad "raxml-ng called"
fileq "-dT" "$T/fm.txt" "  FastME with -dT = TN93 (default)"; fileq "1000" "$T/fm.txt" "  and 1000 bootstraps"
t "fastme + raxml-ng + mrbayes"              $PHX -o "$T/p2" --tree fastme,raxml-ng,mrbayes
D="$T/p2/03_TrEase/reads"
for m in fastme raxml-ng mrbayes; do has "$D/trees/$m/tree.nwk"; has "$D/trees/$m/tree.png"; has "$D/trees/$m/tree.svg"; done
for f in tree_merged_support.nwk tree_merged_support.png tree_merged_support.svg merged_support.tsv; do has "$D/trees/merged_support/$f"; done
has "$D/trees/mrbayes/convergence.tsv"; has "$D/trees/raxml-ng/raw/raxml.raxml.support"; has "$D/trees/mrbayes/raw/mrbayes.con.tre"
head -1 "$D/trees/merged_support/merged_support.tsv" | grep -q "support_fastme.support_raxml-ng.support_mrbayes" && ok "  merged_support.tsv: one column per method, in the order given" || bad "merged header: $(head -1 "$D/trees/merged_support/merged_support.tsv")"
col "$D/trees/merged_support/merged_support.tsv" merged | grep -Eq '^[0-9X-]{3}/[0-9X-]{3}/[0-9X-]{3}$' && ok "  support written as 3-digit percentages a/b/c: $(col "$D/trees/merged_support/merged_support.tsv" merged | head -1)" || bad "merged format"
grep -Eq '\)[0-9X-]{3}/[0-9X-]{3}/[0-9X-]{3}' "$D/trees/merged_support/tree_merged_support.nwk" && ok "  labels are on the branches of the merged tree" || bad "labels in tree: $(cat "$D/trees/merged_support/tree_merged_support.nwk")"
# the original trees stay as the programs wrote them
grep -q ")91" "$D/trees/raxml-ng/raw/raxml.raxml.support" && grep -q ")91" "$D/trees/raxml-ng/tree.nwk" && ok "  RAxML-NG tree has its own bootstrap values (unchanged, not percentages of the merge)" || bad "raxml tree changed: $(cat "$D/trees/raxml-ng/tree.nwk")"
grep -q "prob=" "$D/trees/mrbayes/raw/mrbayes.con.tre" && ok "  MrBayes consensus tree kept as written" || bad "mrbayes con.tre"
fileq "GTR+I+G" "$T/rx.txt" "  RAxML-NG: GTR+I+G (default)"; fileq "--bs-trees 1000" "$T/rx.txt" "  1000 bootstraps"; fileq "--all" "$T/rx.txt" "  ML search + bootstrap (--all)"
for kw in "nst=6" "rates=equal" "ngen=5000000" "nruns=2" "nchains=4" "samplefreq=1000"; do fileq "$kw" "$T/mb.txt.nex" "  MrBayes block: $kw"; done
grep -Eq 'burninfrac=0?\.3|relburnin=yes' "$T/mb.txt.nex" && ok "  MrBayes: 30 % burn-in" || bad "burnin: $(grep -i burn "$T/mb.txt.nex")"
awk -F'\t' 'NR>1{exit !($0 ~ /0\.004/)}' "$D/trees/mrbayes/convergence.tsv" && ok "  convergence.tsv records ASDSF" || bad "convergence: $(cat "$D/trees/mrbayes/convergence.tsv")"
tail -1 "$T/p2/03_TrEase/TrEase_summary.tsv" | awk -F'\t' '{exit !($(NF-1)=="fastme,raxml-ng,mrbayes" && $NF=="yes")}' && ok "  summary lists methods and merged_support=yes" || bad "summary: $(tail -1 "$T/p2/03_TrEase/TrEase_summary.tsv")"
# the first tree gives the topology; order of the options = order of the values
t "--tree mrbayes,fastme: first = topology"  $PHX -o "$T/p3" --tree mrbayes,fastme
D3="$T/p3/03_TrEase/reads"
head -1 "$D3/trees/merged_support/merged_support.tsv" | grep -q "support_mrbayes.support_fastme" && ok "  column order follows the option" || bad "order: $(head -1 "$D3/trees/merged_support/merged_support.tsv")"
col "$D3/trees/merged_support/merged_support.tsv" merged | grep -Eq '^[0-9X-]{3}/[0-9X-]{3}$' && ok "  two values per clade" || bad "two-method labels"
cmp -s "$D3/tree.nwk" "$D3/trees/mrbayes/tree.nwk" && ok "  tree.nwk of the sample = the first method's tree" || bad "tree.nwk is not the mrbayes tree"
t "--no-merge-support"                       $PHX -o "$T/p4" --tree fastme,raxml-ng --no-merge-support
hasnot "$T/p4/03_TrEase/reads/trees/merged_support"; has "$T/p4/03_TrEase/reads/trees/raxml-ng/tree.nwk"
tail -1 "$T/p4/03_TrEase/TrEase_summary.tsv" | awk -F'\t' '{exit !($NF=="off")}' && ok "  summary: merged_support=off" || bad "summary p4: $(tail -1 "$T/p4/03_TrEase/TrEase_summary.tsv")"
t "single non-default method: raxml-ng only" $PHX -o "$T/p5" --tree raxml-ng
has "$T/p5/03_TrEase/reads/trees/raxml-ng/tree.nwk"; hasnot "$T/p5/03_TrEase/reads/trees/fastme"; hasnot "$T/p5/03_TrEase/reads/trees/merged_support"
has "$T/p5/03_TrEase/reads/tree.nwk"
tf "unknown tree method"                      $PHX -o "$T/p6" --tree fasttree
logq "fastme" "  message lists the methods"
t "a failing RAxML-NG: warning, the other trees and the merge go on" env MOCK_RAXML_FAIL=1 $PHX -o "$T/p7" --tree fastme,raxml-ng,mrbayes
D7="$T/p7/03_TrEase/reads"
logq "raxml-ng" "  warning names raxml-ng"; has "$D7/trees/fastme/tree.nwk"; has "$D7/trees/mrbayes/tree.nwk"; hasnot "$D7/trees/raxml-ng/tree.nwk"
col "$D7/trees/merged_support/merged_support.tsv" merged | grep -Eq '^[0-9X-]{3}/[0-9X-]{3}$' && ok "  merge uses the two trees that worked" || bad "merged after failure: $(cat "$D7/trees/merged_support/merged_support.tsv" 2>/dev/null | head -2)"
t "a failing first method: the topology comes from the next one" env MOCK_RAXML_FAIL=1 $PHX -o "$T/p8" --tree raxml-ng,mrbayes
has "$T/p8/03_TrEase/reads/tree.nwk"
tf "all methods failing fails the sample"     env MOCK_RAXML_FAIL=1 MOCK_MB_FAIL=1 $PHX -o "$T/p9" --tree raxml-ng,mrbayes
t "MrBayes not converged (ASDSF 0.05 > 0.01): warning, tree kept" env MOCK_MB_ASDSF=0.05 $PHX -o "$T/p10" --tree mrbayes
logq -i "converge" "  convergence warning"; has "$T/p10/03_TrEase/reads/trees/mrbayes/tree.nwk"
fileq "0.05" "$T/p10/03_TrEase/reads/trees/mrbayes/convergence.tsv" "  ASDSF in convergence.tsv"
: > "$T/rx.txt"
t "RAxML-NG: too many threads -> retried with fewer" env MOCK_RAXML_NO_THREADS=1 $PHX -o "$T/p11" --tree raxml-ng
has "$T/p11/03_TrEase/reads/trees/raxml-ng/tree.nwk"; [ "$(grep -c . "$T/rx.txt")" -ge 2 ] && ok "  raxml-ng called again with --threads 1" || bad "no retry: $(cat "$T/rx.txt")"
t "--bootstrap, --raxml-model, --mrbayes-ngen, --mrbayes-burnin" $PHX -o "$T/p12" --tree fastme,raxml-ng,mrbayes --bootstrap 50 --raxml-model GTR+G --mrbayes-ngen 200000 --mrbayes-burnin 25
fileq "--bs-trees 50" "$T/rx.txt" "  raxml bootstraps"; fileq "GTR+G" "$T/rx.txt" "  raxml model"; fileq "ngen=200000" "$T/mb.txt.nex" "  mrbayes generations"
grep -Eq 'burninfrac=0?\.25' "$T/mb.txt.nex" && ok "  mrbayes burn-in 25 %" || bad "burnin 25: $(grep -i burn "$T/mb.txt.nex")"

echo "-- merging of support values (XXX = clade not in the tree, --- = clade without a value)"
mkdir -p "$T/mg"
echo '((a:1,b:1)90:1,(c:1,d:1)80:1,(e:1,f:1)70:1);' > "$T/mg/A.nwk"
echo '((a:1,b:1)87:1,(c:1,e:1)44:1,(d:1,f:1)33:1);' > "$T/mg/B.nwk"
echo '((a:1,b:1):1,(c:1,d:1)0.55:1,e:1,f:1);' > "$T/mg/C.nwk"
python3 -I "$LIB/tree_tools.py" merge --tree fastme="$T/mg/A.nwk":1 --tree raxml-ng="$T/mg/B.nwk":1 --tree mrbayes="$T/mg/C.nwk":100 --out-nwk "$T/mg/m.nwk" --out-tsv "$T/mg/m.tsv" >/dev/null
[ "$(cat "$T/mg/m.nwk")" = '((a:1,b:1)090/087/---:1,(c:1,d:1)080/XXX/055:1,(e:1,f:1)070/XXX/XXX:1);' ] && ok "  090/087/---  080/XXX/055  070/XXX/XXX (percent, 3 digits, XXX, ---)" || bad "merge: $(cat "$T/mg/m.nwk")"
echo '(((a,b)100,c)95,(d,e)88,f);' > "$T/mg/D.nwk"; echo '(((b,a)0.99,c)0.5,(e,d)1.0,f);' > "$T/mg/E.nwk"
python3 -I "$LIB/tree_tools.py" merge --tree raxml-ng="$T/mg/D.nwk":1 --tree mrbayes="$T/mg/E.nwk":100 --out-nwk "$T/mg/m2.nwk" --out-tsv "$T/mg/m2.tsv" >/dev/null
grep -q '100/099' "$T/mg/m2.nwk" && grep -q '088/100' "$T/mg/m2.nwk" && ok "  sister order and probabilities x100 handled: 100/099, 088/100" || bad "merge 2: $(cat "$T/mg/m2.nwk")"

echo
[ "$fail" = 0 ] && echo "ALL FEATURE TESTS (part 2) PASSED" || { echo "SOME FEATURE TESTS FAILED"; exit 1; }
