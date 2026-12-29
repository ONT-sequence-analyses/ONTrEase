#!/usr/bin/env bash
# ONTrEase contains only its own modules and options: basecalling, cleanreads and TrEase. Checks the command names, the options that belong to the other packages of the
# ONTanalyzer family (they must be refused), the aliases and the package files. Mock tools only.
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; ROOT="$HERE/.."; B="$ROOT/bin/ONTrEase"
T="$(mktemp -d)"; trap 'rm -rf "$T"' EXIT
fail=0; ok() { echo "  ok    $*"; }; bad() { echo "  FAIL  $*"; fail=1; }
printf 'ENV_BIN=%s/mock_bin\nBLAST_DB=%s/nt\nTHREADS=2\nMEGAN_DIR=%s/megan\n' "$HERE" "$T" "$T" > "$T/test.conf"; C="-c $T/test.conf"
mkdir -p "$T/megan/tools"; cp "$HERE"/mock_bin/blast2rma "$HERE"/mock_bin/rma2info "$T/megan/tools/" 2>/dev/null
python3 "$HERE/mock_bin/mocktool.py" mkpod5 "$T/pod5" >/dev/null 2>&1

echo "-- identity"
[ "$("$B" version)" = "ONTrEase $(cat "$ROOT/VERSION")" ] && ok "version: $("$B" version)" || bad "version string: $("$B" version)"
[ "$(cat "$ROOT/VERSION")" = 1.0.3 ] && ok "VERSION 1.0.3" || bad "VERSION"
"$B" --help > "$T/help.txt" 2>&1 && ok "--help works" || bad "--help"
head -1 "$T/help.txt" | grep -q "^ONTrEase 1.0.3" && ok "  title line names the package" || bad "help title"
grep -q "ONT-sequence-analyses" "$T/help.txt" && ok "help points to the other packages" || bad "no package link in the help"
"$B" workflows | grep "^basecalling-cleanreads-TrEase" >/dev/null && ok "workflows lists basecalling-cleanreads-TrEase" || bad "workflow name"

echo "-- commands of the other packages are unknown"
for c in GENOMise flye blastNxml blastNphy basecalling-cleanreads-GENOMise GENOMiseONT ONTanalyzer MEGANise meganise blast basecalling-cleanreads-MEGANise cleanreads-MEGANise MEGANiseONT; do
  if "$B" "$c" -i "$T/pod5" -o "$T/x" $C --kit SQK-NBD114-24 --dry-run >"$T/last.log" 2>&1; then bad "'$c' should be refused"; else grep -q "unknown command" "$T/last.log" && ok "'$c' -> unknown command" || bad "'$c': $(head -2 "$T/last.log")"; fi
done

echo "-- options of the other packages are unknown"
if "$B" cleanreads -i "$T/pod5" -o "$T/x" $C --contam-fasta x --dry-run >"$T/last.log" 2>&1; then bad "--contam-fasta x should be refused"; else grep -q "unknown option" "$T/last.log" && ok "--contam-fasta -> unknown option" || bad "--contam-fasta x: $(head -2 "$T/last.log")"; fi
if "$B" cleanreads -i "$T/pod5" -o "$T/x" $C --contam-taxa Bacteria --dry-run >"$T/last.log" 2>&1; then bad "--contam-taxa Bacteria should be refused"; else grep -q "unknown option" "$T/last.log" && ok "--contam-taxa -> unknown option" || bad "--contam-taxa Bacteria: $(head -2 "$T/last.log")"; fi
if "$B" cleanreads -i "$T/pod5" -o "$T/x" $C --kraken-db x --dry-run >"$T/last.log" 2>&1; then bad "--kraken-db x should be refused"; else grep -q "unknown option" "$T/last.log" && ok "--kraken-db -> unknown option" || bad "--kraken-db x: $(head -2 "$T/last.log")"; fi
if "$B" cleanreads -i "$T/pod5" -o "$T/x" $C --flye-threads 4 --dry-run >"$T/last.log" 2>&1; then bad "--flye-threads 4 should be refused"; else grep -q "unknown option" "$T/last.log" && ok "--flye-threads -> unknown option" || bad "--flye-threads 4: $(head -2 "$T/last.log")"; fi
if "$B" cleanreads -i "$T/pod5" -o "$T/x" $C --busco-lineage x --dry-run >"$T/last.log" 2>&1; then bad "--busco-lineage x should be refused"; else grep -q "unknown option" "$T/last.log" && ok "--busco-lineage -> unknown option" || bad "--busco-lineage x: $(head -2 "$T/last.log")"; fi
if "$B" cleanreads -i "$T/pod5" -o "$T/x" $C --assign readCount --dry-run >"$T/last.log" 2>&1; then bad "--assign readCount should be refused"; else grep -q "unknown option" "$T/last.log" && ok "--assign -> unknown option" || bad "--assign readCount: $(head -2 "$T/last.log")"; fi
if "$B" cleanreads -i "$T/pod5" -o "$T/x" $C --blast-only --dry-run >"$T/last.log" 2>&1; then bad "--blast-only should be refused"; else grep -q "unknown option" "$T/last.log" && ok "--blast-only -> unknown option" || bad "--blast-only: $(head -2 "$T/last.log")"; fi

echo "-- aliases"
for a in basecalling-cleanreads-TrEase all ontrease; do
  "$B" "$a" -i "$T/pod5" -o "$T/d_$a" $C --kit SQK-NBD114-24 --dry-run >"$T/last.log" 2>&1 && ok "'$a' accepted (dry run)" || bad "'$a': $(tail -3 "$T/last.log")"
  [ ! -e "$T/d_$a/01_basecalling" ] && ok "  a dry run writes nothing" || bad "dry run wrote output"
done
"$B" check basecalling $C > "$T/last.log" 2>&1; grep -q "samtools" "$T/last.log" && ok "check basecalling lists samtools" || bad "check basecalling"

echo "-- files of the package"
for f in README.md VERSION install.sh uninstall.sh environment.yml config/ONTrEase.conf.example bin/ONTrEase docs/ONTrEase_Manual.md lib/common.sh lib/help.sh lib/report.py lib/stats.py lib/basecalling.sh lib/cleanreads.sh lib/subset_reads.py lib/TrEase.sh lib/phy_tools.py lib/tree_tools.py lib/draw_tree.py; do
  [ -e "$ROOT/$f" ] && ok "exists: $f" || bad "missing: $f"
done
for f in lib/GENOMise.sh lib/contam_taxa.py lib/MEGANise.sh lib/megan_batch.py; do
  [ ! -e "$ROOT/$f" ] && ok "not included: $f" || bad "should not be in this package: $f"
done
{ grep -rIn "ONTanalyzer" "$ROOT/bin" "$ROOT/lib" "$ROOT/config" "$ROOT/install.sh" "$ROOT/uninstall.sh" "$ROOT/environment.yml" | grep -v "Other analyses (assembly, BLAST + MEGAN, trees): ONTanalyzer" | grep -v family-note | grep -q . ; } && bad "leftover ONTanalyzer: $(grep -rIn ONTanalyzer "$ROOT/bin" "$ROOT/lib" "$ROOT/config" "$ROOT/install.sh" "$ROOT/uninstall.sh" "$ROOT/environment.yml" | grep -v 'Other analyses (assembly' | head -3)" || ok "no leftover 'ONTanalyzer' in code and config (the help only names it as the multi-purpose package)"
for l in ONTanalyzer MEGANiseONT GENOMiseONT ONTrEase ONT2cleanDuplex; do
  grep -q "https://github.com/ONT-sequence-analyses/$l" "$ROOT/README.md" && ok "README links $l" || bad "README lacks the link to $l"
done
grep -q "several kinds of analyses of nanopore data" "$ROOT/README.md" && ok "README: 'several kinds of analyses of nanopore data'" || bad "README wording"
! grep -q "all kinds of analyses" "$ROOT/README.md" && ok "README does not say 'all kinds of analyses'" || bad "README says 'all kinds'"
{ [ -z "$(ls "$ROOT/tools" 2>/dev/null)" ] && [ ! -e "$ROOT/config/ONTrEase.conf" ]; } && ok "no tools/ and no personal config in the package" || bad "tools or personal config present"
! grep -rIqi "kraken" "$ROOT" --exclude-dir=tests 2>/dev/null && ok "no kraken anywhere" || bad "kraken mentioned: $(grep -rIli kraken "$ROOT" --exclude-dir=tests | head -3)"

echo; [ "$fail" = 0 ] && echo "ALL PACKAGE TESTS PASSED" || { echo "SOME PACKAGE TESTS FAILED"; exit 1; }
