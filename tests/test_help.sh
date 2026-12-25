#!/usr/bin/env bash
# Tests of the --help / -h pages of ONTrEase: every module and workflow has its own page that lists the options it understands, and only those.
set -u
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; B="$HERE/../bin/ONTrEase"
fail=0; ok() { echo "  ok    $*"; }; bad() { echo "  FAIL  $*"; fail=1; }
H() { "$B" "$@" 2>&1; }
has()   { local t="$1" o="$2"; shift 2; H "$@" | grep -q -- "$o" && ok "$t" || bad "$t ('$o' missing from: ONTrEase $*)"; }
hasnot() { local t="$1" o="$2"; shift 2; H "$@" | grep -q -- "$o" && bad "$t ('$o' is in: ONTrEase $*)" || ok "$t"; }

echo "-- the main page"
for a in --help -h help; do H $a | grep -q "^MODULES" && ok "ONTrEase $a" || bad "ONTrEase $a"; done
H | grep -q "^MODULES" && ok "no arguments: the main page" || bad "no arguments"
has "main page: how to get the page of a part" "ONTrEase <module|workflow> --help" --help
has "main page: --help-all and the manual" "--help-all | docs/ONTrEase_Manual.md" --help
has "main page points to the other packages" "https://github.com/ONT-sequence-analyses" --help
has "every page points to the manual" "docs/ONTrEase_Manual.md" basecalling --help
H --help-all | grep -qi kraken && bad "kraken in --help-all" || ok "no kraken in --help-all"
[ "$(H --help-all | grep -c '^ONTrEase 1\.')" = 6 ] && ok "--help-all = main page + modules + workflows (6 pages)" || bad "--help-all: $(H --help-all | grep -c '^ONTrEase 1\.') pages"
H --help | head -1 | grep -q "^ONTrEase $(cat "$HERE/../VERSION")" && ok "title line: package name and version" || bad "title line"

echo "-- every module and workflow answers --help and -h"
for n in basecalling cleanreads TrEase basecalling-cleanreads-TrEase basecalling-cleanreads all ontrease trease; do
  for f in --help -h; do
    out="$(H $n $f)"
    echo "$out" | grep -q "^USAGE" && ok "ONTrEase $n $f" || bad "ONTrEase $n $f: $(echo "$out" | head -2)"
  done
done
for n in check report workflows; do H $n --help | grep -q "^USAGE" && ok "ONTrEase $n --help" || bad "$n --help"; done
H basecalling --help --dry-run | grep -q "^USAGE" && ok "--help wins over other options" || bad "--help after other options"
H workflow basecalling-cleanreads-TrEase --help | grep -q "workflow basecalling-cleanreads-TrEase" && ok "ONTrEase workflow NAME --help" || bad "workflow NAME --help"

echo "-- a page lists the options of its part (and only of its part)"
has   "basecalling: --model"              "--model NAME" basecalling --help
has   "basecalling: --kit"                "--kit NAME" basecalling --help
has   "basecalling: --include-unclassified" "--include-unclassified" basecalling --help
hasnot "basecalling: no --min-q"          "--min-q" basecalling --help
hasnot "basecalling: no --flat (not available there)" "^  --flat" basecalling --help
has   "cleanreads: --min-q / --min-len"   "--min-len N" cleanreads --help
has   "cleanreads: --kit"                 "--kit NAME" cleanreads --help
has   "cleanreads: --flat and --pool"     "^  --pool" cleanreads --help
hasnot "cleanreads: no --model"           "--model NAME" cleanreads --help
has   "TrEase: --tree and the model options" "--mrbayes-ngen N" TrEase --help
has   "TrEase: default all reads"         "default: all reads" TrEase --help
has   "TrEase: --blast-db"                "--blast-db" TrEase --help
hasnot "TrEase: no --assign"              "--assign" TrEase --help
hasnot "TrEase: no --kit"                 "--kit NAME" TrEase --help
hasnot "cleanreads: no --tree"            "--tree LIST" cleanreads --help
echo "-- workflows = the modules of the chain"
has   "TrEase options + basecalling" "--bootstrap N" ONTrEase --help
hasnot "no BLAST-subset-for-MEGAN options (--assign)" "--assign" ONTrEase --help
hasnot "no --contam-taxa"          "--contam-taxa" ONTrEase --help
has   "workflow starting with basecalling: --flat explained as not available" "not available when the run starts with basecalling" ONTrEase --help

echo "-- every option a page names is accepted by the program (the page does not promise what is not there)"
tmp="$(mktemp -d)"; trap 'rm -rf "$tmp"' EXIT
for n in basecalling cleanreads TrEase basecalling-cleanreads-TrEase; do
  H $n --help | grep -oE '^ {2,6}--[A-Za-z0-9-]+' | sed 's/ //g' | sort -u | while read -r o; do
    case "$o" in --help|--flat|--pool) continue;; esac
    if "$B" $n "$o" 1 2>&1 | grep -q "unknown option: $o"; then echo "  FAIL  $n --help names $o, which the program does not know"; echo 1 > "$tmp/fail"; fi
  done
done
[ -e "$tmp/fail" ] && fail=1 || ok "no unknown option in any page"

echo "-- every option the program accepts is described in --help-all or in the manual"
grep -oE '^    (-[a-z]\|)?--[a-zA-Z0-9-]+(\|--[a-zA-Z0-9-]+)*\)' "$HERE/../bin/ONTrEase" | tr -d ' )' | tr '|' '\n' | grep '^--' | sort -u > "$tmp/parser"
H --help-all > "$tmp/all"; miss=""
ALIASES=" --pod5 --bam --fastq --fasta --xml --xml-dir --kit-name --tree-methods "      # accepted, but not listed on the short pages: they must be in the manual
while read -r o; do
  case "$ALIASES" in *" $o "*) grep -q -- "$o" "$HERE/../docs/ONTrEase_Manual.md" || miss+=" $o(manual)";; *) grep -q -- "$o" "$tmp/all" || miss+=" $o";; esac
done < "$tmp/parser"
[ -z "$miss" ] && ok "all $(wc -l < "$tmp/parser") options of the parser are in the help" || bad "not in the help:$miss"

echo; [ "$fail" = 0 ] && echo "ALL HELP TESTS PASSED" || { echo "SOME HELP TESTS FAILED"; exit 1; }
