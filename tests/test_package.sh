#!/usr/bin/env bash
# ONTrEase contains only its own modules and options: basecalling, cleanreads and TrEase. Checks the command names, the options that belong
# to the other pipelines of the ONTanalyzer family (they must be refused), the aliases and the package files. Mock tools only.
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; ROOT="$HERE/.."; B="$ROOT/bin/ONTrEase"
T="$(mktemp -d)"; trap 'rm -rf "$T"' EXIT
fail=0; ok() { echo "  ok    $*"; }; bad() { echo "  FAIL  $*"; fail=1; }
printf 'ENV_BIN=%s/mock_bin\nBLAST_DB=%s/nt\nTHREADS=2\n' "$HERE" "$T" > "$T/test.conf"; C="-c $T/test.conf"
python3 "$HERE/mock_bin/mocktool.py" mkpod5 "$T/pod5" >/dev/null 2>&1

echo "-- identity"
[ "$("$B" version)" = "ONTrEase $(cat "$ROOT/VERSION")" ] && ok "version: $("$B" version)" || bad "version string: $("$B" version)"
[ "$(cat "$ROOT/VERSION")" = 1.0.0 ] && ok "VERSION 1.0.0" || bad "VERSION"
"$B" --help > "$T/help.txt" 2>&1 && ok "--help works" || bad "--help"
head -1 "$T/help.txt" | grep -q "^ONTrEase 1.0.0" && ok "  title line names the package" || bad "help title"
[ "$("$B" workflows | wc -l)" = 2 ] && ok "two workflows listed" || bad "workflows"
"$B" workflows | grep -q "^basecalling-cleanreads-TrEase" && ok "  ...including basecalling-cleanreads-TrEase" || bad "workflow name"
grep -q "ONT-sequence-analyses" "$T/help.txt" && ok "help points to the other packages" || bad "no package link in the help"
for w in "GENOMise" "MEGANise" "--blast-only" "--assign"; do
  grep -q -- "$w" "$T/help.txt" && { [ "$w" = "GENOMise" ] || [ "$w" = "MEGANise" ]; } && continue
  grep -q -- "$w" "$T/help.txt" && bad "help mentions $w" || ok "help does not mention $w"
done

echo "-- commands of the other pipelines are unknown"
for c in MEGANise GENOMise blast meganise basecalling-cleanreads-MEGANise basecalling-cleanreads-GENOMise cleanreads-MEGANise flye blastNxml blastNphy MEGANiseONT ONTanalyzer; do
  if "$B" "$c" -i "$T/pod5" -o "$T/x" $C --kit SQK-NBD114-24 --dry-run >"$T/last.log" 2>&1; then bad "'$c' should be refused"; else grep -q "unknown command" "$T/last.log" && ok "'$c' -> unknown command" || bad "'$c': $(head -2 "$T/last.log")"; fi
done

echo "-- options of the other pipelines are unknown"
if "$B" TrEase -i "$T/pod5" -o "$T/x" $C --exclude-bacteria --dry-run >"$T/last.log" 2>&1; then bad "--exclude-bacteria should be refused"; else grep -q "unknown option" "$T/last.log" && ok "--exclude-bacteria -> unknown option" || bad "--exclude-bacteria: $(head -2 "$T/last.log")"; fi
if "$B" TrEase -i "$T/pod5" -o "$T/x" $C --meta --dry-run >"$T/last.log" 2>&1; then bad "--meta should be refused"; else grep -q "unknown option" "$T/last.log" && ok "--meta -> unknown option" || bad "--meta: $(head -2 "$T/last.log")"; fi
if "$B" TrEase -i "$T/pod5" -o "$T/x" $C --busco-lineage x --dry-run >"$T/last.log" 2>&1; then bad "--busco-lineage x should be refused"; else grep -q "unknown option" "$T/last.log" && ok "--busco-lineage -> unknown option" || bad "--busco-lineage x: $(head -2 "$T/last.log")"; fi
if "$B" TrEase -i "$T/pod5" -o "$T/x" $C --flye-iterations 2 --dry-run >"$T/last.log" 2>&1; then bad "--flye-iterations 2 should be refused"; else grep -q "unknown option" "$T/last.log" && ok "--flye-iterations -> unknown option" || bad "--flye-iterations 2: $(head -2 "$T/last.log")"; fi
if "$B" TrEase -i "$T/pod5" -o "$T/x" $C --kraken-db x --dry-run >"$T/last.log" 2>&1; then bad "--kraken-db x should be refused"; else grep -q "unknown option" "$T/last.log" && ok "--kraken-db -> unknown option" || bad "--kraken-db x: $(head -2 "$T/last.log")"; fi

echo "-- aliases and the package's own options"
for a in basecalling-cleanreads-TrEase all basecalling-cleanreads-trease; do
  "$B" "$a" -i "$T/pod5" -o "$T/d_$a" $C --kit SQK-NBD114-24 --blast-db /x --tree fastme,raxml-ng --random-percent 10 --bootstrap 100 --dry-run >"$T/last.log" 2>&1 && ok "'$a' accepted (dry run)" || { bad "'$a': $(tail -3 "$T/last.log")"; }
  [ ! -e "$T/d_$a/01_basecalling" ] && ok "  a dry run writes nothing" || bad "dry run wrote output"
done
"$B" ontrease -i "$T/pod5" -o "$T/d_name" $C --kit SQK-NBD114-24 --blast-db /x --tree fastme,raxml-ng --random-percent 10 --bootstrap 100 --dry-run >"$T/last.log" 2>&1 && ok "the package name is an alias of the workflow" || bad "package-name alias: $(tail -2 "$T/last.log")"
"$B" basecalling-cleanreads -i "$T/pod5" -o "$T/d_bc" $C --kit SQK-NBD114-24 --dry-run >"$T/last.log" 2>&1 && ok "basecalling-cleanreads accepted" || bad "basecalling-cleanreads"
grep -q "03_TrEase" "$T/last.log" && bad "basecalling-cleanreads would run TrEase" || ok "  and does not include TrEase"
"$B" check TrEase $C > "$T/last.log" 2>&1; grep -q "^TrEase" "$T/last.log" && ok "check TrEase lists the module" || bad "check TrEase"
if "$B" check GENOMise $C >"$T/last.log" 2>&1; then bad "check GENOMise should be refused"; else ok "check GENOMise refused"; fi

echo "-- files of the package"
for f in README.md VERSION install.sh uninstall.sh environment.yml config/ONTrEase.conf.example bin/ONTrEase lib/common.sh lib/TrEase.sh lib/report.py lib/stats.py lib/basecalling.sh lib/cleanreads.sh; do
  [ -e "$ROOT/$f" ] && ok "exists: $f" || bad "missing: $f"
done
for f in lib/blast.sh lib/MEGANise.sh lib/megan_batch.py lib/GENOMise.sh lib/genomise_tools.py environment.busco.yml; do
  [ ! -e "$ROOT/$f" ] && ok "not included: $f" || bad "should not be in this package: $f"
done
{ grep -rIn "ONTanalyzer" "$ROOT/bin" "$ROOT/lib" "$ROOT/config" "$ROOT/install.sh" "$ROOT/uninstall.sh" "$ROOT/environment.yml" | grep -v "multi-purpose package ONTanalyzer" | grep -q . ; } && bad "leftover ONTanalyzer: $(grep -rIn ONTanalyzer "$ROOT/bin" "$ROOT/lib" "$ROOT/config" "$ROOT/install.sh" "$ROOT/uninstall.sh" "$ROOT/environment.yml" | grep -v 'multi-purpose package ONTanalyzer' | head -3)" || ok "no leftover 'ONTanalyzer' in code and config (the help only names it as the multi-purpose package)"
for l in ONTanalyzer MEGANiseONT GENOMiseONT ONTrEase ONT2cleanDuplex; do
  grep -q "https://github.com/ONT-sequence-analyses/$l" "$ROOT/README.md" && ok "README links $l" || bad "README lacks the link to $l"
done
grep -q "several kinds of analyses of nanopore data" "$ROOT/README.md" && ok "README: 'several kinds of analyses of nanopore data'" || bad "README wording"
! grep -q "all kinds of analyses" "$ROOT/README.md" && ok "README does not say 'all kinds of analyses'" || bad "README says 'all kinds'"
{ [ -z "$(ls "$ROOT/tools" 2>/dev/null)" ] && [ ! -e "$ROOT/config/ONTrEase.conf" ]; } && ok "no tools/ and no personal config in the package" || bad "tools or personal config present"

echo; [ "$fail" = 0 ] && echo "ALL PACKAGE TESTS PASSED" || { echo "SOME PACKAGE TESTS FAILED"; exit 1; }
