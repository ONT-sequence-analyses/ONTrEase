#!/usr/bin/env bash
# Plumbing test for ONTrEase WITHOUT a GPU, real data or the real tools.
# Uses tiny stand-in programs (tests/mock_bin) that imitate dorado, pod5, samtools, porechop, NanoFilt,
# It does NOT test the real tools - run `ONTrEase check` and a small real dataset for that.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; LIB_DIR="$HERE/../lib"
B="$HERE/../bin/ONTrEase"
T="$(mktemp -d)"; trap 'rm -rf "$T"' EXIT
python3 "$HERE/mock_bin/mocktool.py" mkpod5 "$T/pod5"                  # barcoded run: barcodes 01 03 05 07
python3 "$HERE/mock_bin/mocktool.py" mkpod5 "$T/pod5_plain" nobarcode  # same reads, no barcodes
cat > "$T/test.conf" <<CONF
ENV_BIN=$HERE/mock_bin
BLAST_DB=$T/nt
THREADS=2
RANDOM_PERCENT=100
CONF
grep -v "^THREADS=" "$T/test.conf" > "$T/test0.conf"     # same, but no thread setting (flye then defaults to 12)
export MOCK_BLAST_ARGS="$T/blast_args.txt" MOCK_FLYE_ARGS="$T/flye_args.txt" MOCK_ARGLOG="$T/b2r_args.txt" MOCK_FASTME_ARGS="$T/fastme_args.txt"
fail=0; ok() { echo "  ok    $*"; }; bad() { echo "  FAIL  $*"; fail=1; }
t() { local d="$1"; shift; if "$@" >"$T/last.log" 2>&1; then ok "$d"; else bad "$d"; sed 's/^/        /' "$T/last.log" | tail -15; fi; }
has() { [ -s "$1" ] && ok "exists: ${1#"$T"/}" || bad "missing: ${1#"$T"/}"; }
C="-c $T/test.conf"; K="--kit SQK-NBD114-24"

t "check passes (everything)"        "$B" check $K $C
[ "$("$B" workflows | wc -l)" = 2 ] && ok "2 workflows listed" || bad "expected 2 workflows"

echo "-- workflow 1: basecalling-cleanreads-TrEase, multiplexing kit"
t "dry run"                          "$B" basecalling-cleanreads-TrEase -i "$T/pod5" -o "$T/dry" $K $C --dry-run
t "full run"                         "$B" basecalling-cleanreads-TrEase -i "$T/pod5" -o "$T/w1" -n demo $K $C
O="$T/w1"
for b in 01 03 05 07; do has "$O/01_basecalling/duplex/barcode$b.duplex.bam"; done
[ ! -e "$O/01_basecalling/duplex/unclassified.duplex.bam" ] && ok "unclassified left out of duplex" || bad "unclassified duplex"
has "$O/01_basecalling/counts/duplex_counts.tsv"
awk -F'\t' 'NR>1 && $2==$3+$4+$5+$6 {n++} END{exit !(n==4)}' "$O/01_basecalling/counts/duplex_counts.tsv" && ok "counts add up (4 barcodes)" || bad "counts do not add up"
grep -q "^barcode05	6	0	6	0" "$O/01_basecalling/counts/duplex_counts.tsv" && ok "barcode05: only simplex parents counted" || bad "barcode05 counts"
[ ! -d "$O/01_basecalling/intermediate" ] && ok "simplex/demux/pod5-subset intermediates removed" || bad "intermediates kept"
for f in fastq/barcode01.clean.fastq fastq/barcode03.clean.fastq fastq/barcode07.clean.fastq fasta/BC01.fasta fasta/BC03.fasta fasta/BC07.fasta \
         cleanreads_report.tsv cleanreads_report.html sample_map.tsv; do has "$O/02_cleanreads/$f"; done
[ ! -e "$O/02_cleanreads/fasta/BC05.fasta" ] && grep -q barcode05 "$O/02_cleanreads/skipped_samples.txt" && ok "barcode05 (only parents) skipped and listed" || bad "barcode05 handling"
grep -q "dorado demux --kit-name SQK-NBD114-24" "$O/logs/cleanreads.log" && ok "multiplexed: dorado demux run again per barcode" || bad "no re-demux"
for st in input remove_simplex_parents trim_adapters_barcodes porechop min_avg_Q_20 min_length_1000 GC_0.01_0.99; do
  grep -q "^barcode01	$st	" "$O/02_cleanreads/cleanreads_report.tsv" && ok "  report step: $st" || bad "  report lacks step $st"
done
awk -F'\t' '$1=="barcode01"{r[$2]=$3} END{exit !(r["input"]>=r["remove_simplex_parents"] && r["remove_simplex_parents"]>=r["min_avg_Q_20"] && r["min_avg_Q_20"]>=r["min_length_1000"])}' "$O/02_cleanreads/cleanreads_report.tsv" && ok "  read numbers shrink step by step" || bad "  report numbers"
t "rerun skips finished modules"     "$B" basecalling-cleanreads-TrEase -i "$T/pod5" -o "$O" -n demo $K $C
rm -f "$O"/.done_*
t "rerun inside modules resumes"     "$B" basecalling-cleanreads-TrEase -i "$T/pod5" -o "$O" -n demo $K $C
grep -q "already present in .* skipping basecalling" "$T/last.log" && ok "  (basecalling not repeated)" || bad "basecalling repeated"
t "'all' is an alias of workflow 1"  "$B" all -i "$T/pod5" -o "$O" -n demo $K $C

echo "-- workflow 1 with a NON-multiplexing kit (duplex on the whole run)"
t "run"                              "$B" basecalling-cleanreads-TrEase -i "$T/pod5_plain" -o "$T/w1b" -n plain --kit SQK-LSK114 $C
P="$T/w1b"
has "$P/01_basecalling/duplex/plain.duplex.bam"; has "$P/01_basecalling/counts/duplex_counts.tsv"
[ "$(ls "$P/01_basecalling/duplex" | wc -l)" = 1 ] && ok "one duplex BAM for the whole run" || bad "expected one duplex BAM"
grep -q "dorado trim --sequencing-kit SQK-LSK114 --no-trim-primers" "$P/logs/cleanreads.log" && ok "dorado trim --no-trim-primers used" || bad "no dorado trim"
! grep -q "dorado demux" "$P/logs/cleanreads.log" && ok "no demux for a non-multiplexing kit" || bad "demux ran"
has "$P/02_cleanreads/fasta/plain.fasta"

echo "-- workflow 2: cleanreads"
t "duplex BAM folder (-i = folder)"  "$B" cleanreads -i "$O/01_basecalling/duplex" -o "$T/w2a" $K $C

t "ONE BAM file"                     "$B" cleanreads -i "$O/01_basecalling/duplex/barcode01.duplex.bam" -o "$T/w2b" $K $C
has "$T/w2b/02_cleanreads/fasta/BC01.fasta"
R="$T/tree"; mkdir -p "$R/runA/barcode01" "$R/runA/barcode03" "$R/runA/unclassified" "$R/runA/bam_fail/barcode01"
cp "$O/01_basecalling/duplex/barcode01.duplex.bam" "$R/runA/barcode01/"; cp "$O/01_basecalling/duplex/barcode03.duplex.bam" "$R/runA/barcode03/"
cp "$O/01_basecalling/duplex/barcode01.duplex.bam" "$R/runA/unclassified/"; cp "$O/01_basecalling/duplex/barcode01.duplex.bam" "$R/runA/bam_fail/barcode01/"
t "nested folders of BAMs (--flat: one run, one sample per folder)" "$B" cleanreads -i "$R" -o "$T/w2c" --flat $K $C
[ "$(ls "$T/w2c/02_cleanreads/fasta" | wc -l)" = 2 ] && ok "  one sample per barcode folder; unclassified and *_fail left out" || bad "nested samples: $(ls "$T/w2c/02_cleanreads/fasta")"
mkdir -p "$T/fq"; cp "$P/02_cleanreads/fastq/plain.clean.fastq" "$T/fq/sampleX.fastq"; gzip -c "$P/02_cleanreads/fastq/plain.clean.fastq" > "$T/fq/sampleY.fastq.gz"
t "FASTQ files (plain + .gz), non-multiplexing kit" "$B" cleanreads -i "$T/fq" -o "$T/w2d" --kit SQK-LSK114 $C
has "$T/w2d/02_cleanreads/fasta/sampleX.fasta"; has "$T/w2d/02_cleanreads/fasta/sampleY.fasta"
grep -q "dorado trim --sequencing-kit SQK-LSK114" "$T/w2d/logs/cleanreads.log" && ok "  dorado trim applied to FASTQ" || bad "FASTQ not trimmed"

echo "-- every module on its own"
S="$T/solo"
t "basecalling"                      "$B" basecalling -i "$T/pod5" -o "$S" -n solo $K $C
[ -s "$S/01_basecalling/duplex/barcode01.duplex.bam" ] && [ ! -d "$S/02_cleanreads" ] && ok "  only basecalling output created" || bad "basecalling alone"
t "cleanreads (input found in outdir)" "$B" cleanreads -o "$S" -n solo $K $C
has "$S/02_cleanreads/fasta/BC01.fasta"

echo "-- workflow: basecalling-cleanreads-TrEase"
t "full run"                             "$B" basecalling-cleanreads-TrEase -i "$T/pod5" -o "$T/w4" -n demo $K $C
for b in 01 03 07; do has "$T/w4/03_TrEase/BC$b/tree.nwk"; done
has "$T/w4/03_TrEase/TrEase_summary.tsv"
grep -q "all reads" "$T/last.log" && ok "  default: all reads are used" || bad "TrEase default is not all reads"
t "rerun skips finished modules"         "$B" basecalling-cleanreads-TrEase -i "$T/pod5" -o "$T/w4" -n demo $K $C
grep -q "already completed" "$T/last.log" && ok "  (skipped)" || bad "workflow rerun"
echo "-- workflow: basecalling-cleanreads (stops before TrEase)"
t "full run"                             "$B" basecalling-cleanreads -i "$T/pod5" -o "$T/w5" -n demo $K $C
has "$T/w5/01_basecalling/counts/duplex_counts.tsv"; has "$T/w5/02_cleanreads/fasta/BC01.fasta"; has "$T/w5/02_cleanreads/cleanreads_report.tsv"
[ ! -d "$T/w5/03_TrEase" ] && ok "  stops after cleanreads" || bad "workflow ran too much"

nfa() { grep -c '^>' "$1"; }
nfq() { echo $(( $(wc -l < "$1") / 4 )); }
echo "-- TrEase module"
PH="$T/phy"; mkdir -p "$PH"
python3 - "$HERE/mock_bin/mocktool.py" "$PH/reads.fasta" <<'PY'
import subprocess, sys, random
mt, out = sys.argv[1], sys.argv[2]
def subj(acc, a, b, rc=False):
    return subprocess.check_output(["python3", mt, "subject", acc, str(a), str(b)] + (["rc"] if rc else []), text=True).strip()
comp = dict(zip("ACGT", "TGCA"))
rnd = random.Random(5)
def junk(n, avoid):                       # n random bases; the one next to the match differs from `avoid`
    j = [rnd.choice("ACGT") for _ in range(n)]
    while j[-1] == avoid: j[-1] = rnd.choice("ACGT")
    return "".join(j)
rcs = lambda x: "".join(comp[c] for c in reversed(x))
core1 = subj("SUBJ1.1", 500, 589)
q1 = junk(10, subj("SUBJ1.1", 499, 499)) + core1                        # plus strand, 10 unaligned bases at the start
core2 = subj("SUBJ2.1", 1000, 1089, rc=True)
q2 = junk(10, comp[subj("SUBJ2.1", 1090, 1090)])[::-1][::-1] + core2    # minus strand
q1sub = q1[20:80]
reads = {"q1": q1, "q1dup": q1, "q1sub": q1sub, "q1rc": rcs(q1), "q2": q2, "nohit": "".join(rnd.choice("ACGT") for _ in range(100))}
open(out, "w").write("".join(f">{k} extra words\n{v}\n" for k, v in reads.items()))
PY
t "check TrEase"                    "$B" check TrEase $C --blast-db "$T/nt"
t "run"                                "$B" TrEase -i "$PH/reads.fasta" -o "$T/p1" --blast-db "$T/nt" $C
D="$T/p1/03_TrEase/reads"
for f in queries.fasta blast_hits.tsv best_hits.tsv hits_table.tsv intermediate_dataset.fasta nonredundant.fasta dedup_clusters.tsv aligned.fasta tree.nwk tree.png tree.svg; do has "$D/$f"; done
has "$T/p1/03_TrEase/TrEase_summary.tsv"
[ "$(nfa "$D/queries.fasta")" = 6 ] && ok "all 6 reads used by default" || bad "default reads"
awk -F'\t' '$1=="q1"{exit !($4=="SUBJ1.1" && $6=="plus")}' "$D/hits_table.tsv" && ok "best hit = highest bitscore (decoy ignored)" || bad "best hit choice"
awk -F'\t' '$1=="q1"{exit !($17=="485-594" && $18==110)}' "$D/hits_table.tsv" && ok "plus hit: extracted 485-594 (query 11-100 on 500-589, +5 % each side)" || bad "plus range: $(awk -F'\t' '$1=="q1"' "$D/hits_table.tsv")"
awk -F'\t' '$1=="q2"{exit !($4=="SUBJ2.1" && $6=="minus" && $17=="995-1104")}' "$D/hits_table.tsv" && ok "minus hit: extracted 995-1104" || bad "minus range: $(awk -F'\t' '$1=="q2"' "$D/hits_table.tsv")"
awk -F'\t' '$1=="nohit"{exit !($3=="no_hit")}' "$D/hits_table.tsv" && ok "read without hit is listed as no_hit" || bad "no_hit row"
h2="$(awk -F'\t' '$1=="q2"{print $19}' "$D/hits_table.tsv")"
got="$(awk -v n=">$h2" '$0==n{getline; print; exit}' "$D/intermediate_dataset.fasta")"
[ "$got" = "$(python3 "$HERE/mock_bin/mocktool.py" subject SUBJ2.1 995 1104 rc)" ] && ok "minus-strand hit was reverse-complemented to the query orientation" || bad "hit orientation"
h1="$(awk -F'\t' '$1=="q1"{print $19}' "$D/hits_table.tsv")"
got="$(awk -v n=">$h1" '$0==n{getline; print; exit}' "$D/intermediate_dataset.fasta")"
[ "$got" = "$(python3 "$HERE/mock_bin/mocktool.py" subject SUBJ1.1 485 594)" ] && ok "plus-strand hit kept as is" || bad "plus hit sequence"
[ "$(nfa "$D/intermediate_dataset.fasta")" = 10 ] && ok "intermediate dataset: 6 queries + 4 distinct hit sequences" || bad "intermediate count: $(nfa "$D/intermediate_dataset.fasta")"
[ "$(nfa "$D/nonredundant.fasta")" = 5 ] && ok "duplicates, contained and reverse-complement copies removed (10 -> 5)" || bad "non-redundant count: $(nfa "$D/nonredundant.fasta")"
! grep -q "^>Q_q1dup\|^>Q_q1sub\|^>Q_q1rc" "$D/nonredundant.fasta" && grep -q "^>Q_q1$" "$D/nonredundant.fasta" && ok "  the copies are gone, the original read stays" || bad "wrong sequences kept"
grep -q "Q_q1dup" "$D/dedup_clusters.tsv" && ok "  dedup_clusters.tsv records what was merged" || bad "dedup_clusters.tsv"
[ "$(awk '/^>/{if(n)print l; n++; l=0; next}{l+=length($0)} END{print l}' "$D/aligned.fasta" | sort -u | wc -l)" = 1 ] && ok "alignment: all sequences same length" || bad "alignment not rectangular"
grep -q "Q_q1" "$D/tree.nwk" && grep -q "H_SUBJ1.1_485-594_fwd" "$D/tree.nwk" && ! grep -q "s00000" "$D/tree.nwk" && ok "tree: real names restored" || bad "tree names: $(head -c 300 "$D/tree.nwk")"
has "$D/aligned.phy"; has "$D/phylip_names.tsv"
head -1 "$D/aligned.phy" | grep -qE '^ *[0-9]+ +[0-9]+$' && awk 'NR>1{ if (length($1)>10 || $1 !~ /^s[0-9]{6}$/) exit 1 }' "$D/aligned.phy" && ok "FastME input: PHYLIP, short names s000001 ... (max 10 characters)" || bad "aligned.phy: $(head -3 "$D/aligned.phy" | cut -c1-60)"
[ "$(wc -l < "$D/phylip_names.tsv")" = "$(nfa "$D/aligned.fasta")" ] && grep -q "Q_q1" "$D/phylip_names.tsv" && ok "  phylip_names.tsv: short -> original name for every sequence" || bad "phylip_names.tsv"
grep -q -- "-dT" "$T/fastme_args.txt" && ok "fastme called with TN93 (-dT); without it FastME reads a distance matrix" || bad "no -d in: $(cat "$T/fastme_args.txt")"
! grep -q -- ":-" "$D/tree.nwk" && ! grep -q ":0\.000000" "$D/tree.nwk" && grep -q ":0\.000001" "$D/tree.nwk" && ok "tree: negative and 0.000000 branch lengths -> 0.000001" || bad "branch lengths: $(head -c 300 "$D/tree.nwk")"
grep -q "branch length(s) <= 0 set to 0.000001" "$T/p1/logs/TrEase.log" && ok "  the fix is logged" || bad "fix not logged"
printf '(a_long:-1.5,b:0.000000,(c:1e-7,d:0.0000004):0.25,e:-0.000000);\n' > "$T/nwk_in.txt"
n=$(python3 "$LIB_DIR/phy_tools.py" fix-lengths --in "$T/nwk_in.txt" --out "$T/nwk_out.txt")
[ "$n" = 3 ] && [ "$(cat "$T/nwk_out.txt")" = '(a_long:0.000001,b:0.000001,(c:1e-7,d:0.0000004):0.25,e:0.000001);' ] && ok "fix-lengths: negatives and zeros fixed, small positive values and names untouched" || bad "fix-lengths: $n $(cat "$T/nwk_out.txt")"
grep -q -- "-b 1000 -z 1" "$T/fastme_args.txt" && ok "fastme: 1000 bootstrap replicates by default (-b 1000, seed -z 1)" || bad "no -b in: $(head -1 "$T/fastme_args.txt")"
grep -q ")95:0\.03" "$D/tree.nwk" && ! grep -q ")947:\|)94\.7:" "$D/tree.nwk" && ok "tree: bootstrap counts (947 of 1000) shown as whole-number percent (95)" || bad "support values: $(head -c 300 "$D/tree.nwk")"
grep -q "converted from counts (of 1000) to percent" "$T/p1/logs/TrEase.log" && ok "  conversion logged" || bad "conversion not logged"
printf '((a:0.1,b:0.2)947:0.3,(c:0.1,d:0.1)1000:0.1,(e:1,f:1)5:0.2);\n' > "$T/sup_in.txt"
r=$(python3 "$LIB_DIR/phy_tools.py" supports --in "$T/sup_in.txt" --out "$T/sup_out.txt" --replicates 1000)
[ "$r" = "converted 3 1000" ] && [ "$(cat "$T/sup_out.txt")" = '((a:0.1,b:0.2)95:0.3,(c:0.1,d:0.1)100:0.1,(e:1,f:1)1:0.2);' ] && ok "supports: 947/1000 -> 95, 1000 -> 100, 5 -> 1 (whole numbers, half up)" || bad "supports: $r $(cat "$T/sup_out.txt")"
printf '((a:0.1,b:0.2)95:0.3,(c:0.1,d:0.1)100:0.1);\n' > "$T/sup_in2.txt"
r=$(python3 "$LIB_DIR/phy_tools.py" supports --in "$T/sup_in2.txt" --out "$T/sup_out2.txt" --replicates 1000)
[ "${r%% *}" = "kept" ] && cmp -s "$T/sup_in2.txt" "$T/sup_out2.txt" && ok "supports: values that already look like percent are left alone" || bad "supports kept case: $r"
t "--bootstrap 0 = no bootstrap"       "$B" TrEase -i "$PH/reads.fasta" -o "$T/p1nb" --blast-db "$T/nt" --bootstrap 0 $C
tail -1 "$T/fastme_args.txt" | grep -q -- " -b " && bad "-b passed although --bootstrap 0" || ok "  fastme without -b"
grep -qE ")[0-9.]+:" "$T/p1nb/03_TrEase/reads/tree.nwk" && bad "support values in a tree without bootstrap" || ok "  tree without support values"
t "--set PHY_FASTME_MODEL=K --bootstrap 100" "$B" TrEase -i "$PH/reads.fasta" -o "$T/p1k" --blast-db "$T/nt" --set PHY_FASTME_MODEL=K --bootstrap 100 $C
tail -1 "$T/fastme_args.txt" | grep -q -- "-dK -b 100" && grep -q ")94:0\.03" "$T/p1k/03_TrEase/reads/tree.nwk" && ok "  model and replicate number are configurable (94/100 -> 94)" || bad "model/bootstrap options: $(tail -1 "$T/fastme_args.txt")"
MOCK_FASTME_NO_T=1 "$B" TrEase -i "$PH/reads.fasta" -o "$T/p1t" --blast-db "$T/nt" $C >"$T/last.log" 2>&1 && grep -q "trying a single thread" "$T/last.log" && has "$T/p1t/03_TrEase/reads/tree.nwk" && ok "  FastME without -T support: retried with one thread" || bad "single-thread retry"
python3 -c "import sys; assert open(sys.argv[1],'rb').read(8)==b'\x89PNG\r\n\x1a\n'" "$D/tree.png" && ok "tree.png is a PNG" || bad "tree.png"
grep -q "<svg" "$D/tree.svg" && ok "tree.svg is an SVG" || bad "tree.svg"
echo "-- TrEase: MSA cropped to the first query, gappy sequences removed, tree from the cleaned MSA"
has "$D/aligned_clean.fasta"; has "$D/cleaning_report.tsv"; has "$D/dropped_sequences.tsv"
rep() { awk -F'\t' -v k="$2" '$1==k{print $2}' "$1/cleaning_report.tsv"; }
[ "$(rep "$D" reference_sequence)" = "Q_q1" ] && [ "$(rep "$D" reference_is_first_query)" = "yes" ] && ok "reference = the first query (Q_q1)" || bad "reference: $(cat "$D/cleaning_report.tsv")"
[ "$(rep "$D" columns_cropped_left)" = 0 ] && [ "$(rep "$D" columns_cropped_right)" = 10 ] && ok "cropped: 0 columns left, 10 right (first query is 100 long, the alignment 110)" || bad "crop columns: $(cat "$D/cleaning_report.tsv")"
[ "$(awk '/^>/{if(n)print l; n++; l=0; next}{l+=length($0)} END{print l}' "$D/aligned_clean.fasta" | sort -u)" = 100 ] && ok "  cleaned MSA is rectangular, 100 columns" || bad "cleaned MSA width"
[ "$(rep "$D" sequences_dropped)" = 0 ] && [ "$(nfa "$D/aligned_clean.fasta")" = 5 ] && ok "  nothing had > 80 % gaps: 5 sequences kept" || bad "dropped: $(cat "$D/cleaning_report.tsv")"
[ "$(wc -l < "$D/phylip_names.tsv")" = "$(nfa "$D/aligned_clean.fasta")" ] && ok "tree is built from the cleaned MSA (same sequences as aligned_clean.fasta)" || bad "tree input"
grep -q "MSA cropped to the first query (Q_q1): 0 column(s) removed on the left, 10 on the right" "$T/p1/logs/TrEase.log" && grep -q "sequences with > 80 % gaps removed: 0 of 5" "$T/p1/logs/TrEase.log" && ok "cropping and removal are reported in the log" || bad "log lines"
awk -F'\t' 'NR==1{exit !($8=="cropped_left" && $9=="cropped_right" && $10=="sequences_dropped" && $11=="reads_dropped" && $12=="sequences_in_tree")} ' "$T/p1/03_TrEase/TrEase_summary.tsv" && ok "summary table has the crop/drop columns" || bad "summary header: $(head -1 "$T/p1/03_TrEase/TrEase_summary.tsv")"
MOCK_MAFFT_REFSHIFT=5 MOCK_MAFFT_GAPPY=1 "$B" TrEase -i "$PH/reads.fasta" -o "$T/p1g" --blast-db "$T/nt" $C >"$T/last.log" 2>&1 && ok "run with a shifted first query and a gappy hit" || { bad "gappy run"; tail -8 "$T/last.log"; }
G="$T/p1g/03_TrEase/reads"
[ "$(rep "$G" columns_cropped_left)" = 5 ] && [ "$(rep "$G" columns_cropped_right)" = 5 ] && ok "cropped 5 columns on each side" || bad "crop: $(cat "$G/cleaning_report.tsv")"
[ "$(rep "$G" nucleotides_removed_left_all_sequences)" = 15 ] && [ "$(rep "$G" nucleotides_removed_right_all_sequences)" = 10 ] && ok "  nucleotides removed: 15 left (3 sequences x 5; the first query and the gappy hit have gaps there), 10 right (2 hits x 5)" || bad "nucleotides: $(cat "$G/cleaning_report.tsv")"
[ "$(rep "$G" sequences_dropped)" = 1 ] && [ "$(rep "$G" hit_sequences_dropped_H)" = 1 ] && [ "$(rep "$G" reads_dropped_Q)" = 0 ] && ok "1 sequence dropped (a database hit, 0 reads)" || bad "dropped: $(cat "$G/cleaning_report.tsv")"
grep -q "^H_SUBJ1.*	90.0$" "$G/dropped_sequences.tsv" && ok "  dropped_sequences.tsv lists it with its gap percentage (90.0)" || bad "dropped list: $(cat "$G/dropped_sequences.tsv")"
[ "$(nfa "$G/aligned_clean.fasta")" = 4 ] && [ "$(wc -l < "$G/phylip_names.tsv")" = 4 ] && ! grep -q "H_SUBJ1" "$G/tree.nwk" && grep -q "Q_q1" "$G/tree.nwk" && ok "tree built from the 4 remaining sequences" || bad "tree after cleaning: $(head -c 200 "$G/tree.nwk")"
grep -q "5 columns\|5 column(s) removed on the left, 5 on the right" "$T/p1g/logs/TrEase.log" && grep -q "removed: 1 of 5 (0 reads, 1 database hits)" "$T/p1g/logs/TrEase.log" && ok "  reported: 5 + 5 columns cropped, 1 sequence (0 reads) dropped" || bad "log: $(grep -i 'MSA cropped\|gaps removed' "$T/p1g/logs/TrEase.log")"
t "--max-gap-percent 95 keeps the 90 % gappy hit" env MOCK_MAFFT_REFSHIFT=5 MOCK_MAFFT_GAPPY=1 "$B" TrEase -i "$PH/reads.fasta" -o "$T/p1h" --blast-db "$T/nt" --max-gap-percent 95 $C
[ "$(nfa "$T/p1h/03_TrEase/reads/aligned_clean.fasta")" = 5 ] && ok "  threshold is configurable (95 %: nothing dropped)" || bad "max-gap-percent"
python3 - "$LIB_DIR/phy_tools.py" "$T" <<'PY' && ok "crop-clean unit test: boundary (exactly 80 % kept, 81 % dropped), reference merged away, left/right crop" || bad "crop-clean unit test"
import subprocess, sys, os
tool, T = sys.argv[1], sys.argv[2]
def run(aln, order, gap=80):
    open(f"{T}/u.aln", "w").write("".join(f">{h}\n{s}\n" for h, s in aln)); open(f"{T}/u.order", "w").write("".join(f">{h}\nA\n" for h in order))
    r = subprocess.run(["python3", tool, "crop-clean", "--in", f"{T}/u.aln", "--order", f"{T}/u.order", "--out", f"{T}/u.out", "--report", f"{T}/u.rep", "--dropped", f"{T}/u.drop", "--max-gap", str(gap)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    kept = [l[1:].strip() for l in open(f"{T}/u.out") if l.startswith(">")]
    return r.stdout.split(), kept
# reference spans columns 10..109 of 130; B has 80 gaps in the span, C has 81, D none
ref = "-" * 10 + "A" * 100 + "-" * 20
B = "A" * 10 + "-" * 80 + "A" * 20 + "A" * 20
C = "A" * 10 + "-" * 81 + "A" * 19 + "A" * 20
D = "A" * 130
out, kept = run([("Q_first", ref), ("Q_B", B), ("Q_C", C), ("H_D", D)], ["Q_first", "Q_B", "Q_C"])
assert out == ["Q_first", "yes", "10", "20", "30", "60", "4", "1", "1", "0", "3", "100"], out
assert kept == ["Q_first", "Q_B", "H_D"], kept          # C has 81/100 gaps -> dropped; B exactly 80 -> kept
# the first query is not in the alignment (merged): the next one is the reference
out, kept = run([("Q_second", ref), ("H_D", D)], ["Q_gone", "Q_second"])
assert out[0] == "Q_second" and out[1] == "no", out
PY
t "rerun reuses finished steps"        "$B" TrEase -i "$PH/reads.fasta" -o "$T/p1" --blast-db "$T/nt" $C
grep -q "blast table already present" "$T/last.log" && grep -q "tree already present" "$T/last.log" && ok "  (BLAST and tree not repeated)" || bad "TrEase rerun"
PYTHONPATH="$HERE/../lib" python3 -c "
import phy_tools as p
assert p.flank_region(10,30,30,203,223,5000,5)==(192,224,True), 'plus example'
" && ok "your example: query 10-30 (length 30), subject 203-223 -> 192-224" || bad "flank example"
t "--longest-percent 50"               "$B" TrEase -i "$PH/reads.fasta" -o "$T/p2" --blast-db "$T/nt" --longest-percent 50 $C
[ "$(nfa "$T/p2/03_TrEase/reads/queries.fasta")" = 3 ] && ok "  3 of 6 reads used" || bad "phy longest"
t "--random-percent 50"                "$B" TrEase -i "$PH/reads.fasta" -o "$T/p3" --blast-db "$T/nt" --random-percent 50 --seed 3 $C
[ "$(nfa "$T/p3/03_TrEase/reads/queries.fasta")" = 3 ] && ok "  3 of 6 reads used" || bad "phy random"
t "FASTQ + --bestQ-percent"           "$B" TrEase -i "$O/02_cleanreads/fastq/barcode01.clean.fastq" -o "$T/p4" --blast-db "$T/nt" --bestQ-percent 50 $C
has "$T/p4/03_TrEase/BC01/queries.fasta"; has "$T/p4/03_TrEase/BC01/aligned.fasta"

echo "-- read subsets: default = all reads; the three options"
grep -v "^RANDOM_PERCENT=" "$T/test.conf" > "$T/test_def.conf"; CD="-c $T/test_def.conf"
t "TrEase default (no subset option)"  "$B" TrEase -i "$PH/reads.fasta" -o "$T/d2" --blast-db "$T/nt" $CD
grep -q "all reads" "$T/last.log" && ok "  log says: all reads" || bad "TrEase default label"
[ "$(nfa "$T/d2/03_TrEase/reads/queries.fasta")" = 6 ] && ok "  6 of 6 reads used" || bad "TrEase default not all reads"
t "TrEase --random-percent 50"         "$B" TrEase -i "$PH/reads.fasta" -o "$T/d6" --blast-db "$T/nt" --random-percent 50 --seed 3 $CD
[ "$(nfa "$T/d6/03_TrEase/reads/queries.fasta")" = 3 ] && ok "  3 of 6 reads used" || bad "TrEase random 50"
t "TrEase --longest-percent 50"        "$B" TrEase -i "$PH/reads.fasta" -o "$T/d9" --blast-db "$T/nt" --longest-percent 50 $CD
grep -q "longest 50 %" "$T/last.log" && [ "$(nfa "$T/d9/03_TrEase/reads/queries.fasta")" = 3 ] && ok "  longest 50 %: 3 of 6 reads" || bad "TrEase longest 50"
t "TrEase --bestQ-percent 50 (FASTQ)"  "$B" TrEase -i "$O/02_cleanreads/fastq/barcode01.clean.fastq" -o "$T/d5" --blast-db "$T/nt" --bestQ-percent 50 $CD
grep -q "best 50 % by quality" "$T/last.log" && ok "  best 50 % by quality" || bad "bestQ label"
if "$B" TrEase -i "$PH/reads.fasta" -o "$T/d8" --blast-db "$T/nt" --bestQ-percent 50 $CD >"$T/last.log" 2>&1; then bad "bestQ on FASTA should fail"; else grep -q "needs FASTQ" "$T/last.log" && ok "  --bestQ-percent on FASTA refused" || bad "bestQ FASTA message"; fi
if "$B" TrEase -i "$PH/reads.fasta" -o "$T/d8" --blast-db "$T/nt" --longest-percent 50 --random-percent 50 $CD >"$T/last.log" 2>&1; then bad "two subsets should fail"; else grep -q "only ONE subset" "$T/last.log" && ok "  two subsets refused" || bad "two-subset message"; fi
t "workflow: --random-percent reaches TrEase" "$B" cleanreads -i "$O/01_basecalling/duplex" -o "$T/d10" $K $C
t "  then TrEase on the clean reads, 50 %" "$B" TrEase -o "$T/d10" --blast-db "$T/nt" --random-percent 50 $C
has "$T/d10/03_TrEase/BC01/queries.fasta"

echo "-- kit handling and errors"
if "$B" basecalling -i "$T/pod5" -o "$T/e1" $C </dev/null >"$T/last.log" 2>&1; then bad "no kit should fail"; else grep -q "no sequencing kit" "$T/last.log" && ok "missing kit -> clear message" || bad "kit message"; fi
if "$B" basecalling -i "$T/pod5" -o "$T/e2" --kit SQK-XYZ999 $C </dev/null >"$T/last.log" 2>&1; then bad "unknown kit should fail non-interactively"; else grep -q "unknown kit.*--multiplexed" "$T/last.log" && ok "unknown kit -> asks for --multiplexed yes|no" || bad "unknown kit message"; fi
t "unknown kit + --multiplexed yes"  "$B" basecalling -i "$T/pod5" -o "$T/e3" --kit SQK-XYZ999 --multiplexed yes $C
has "$T/e3/01_basecalling/duplex/barcode01.duplex.bam"
t "--keep-intermediate keeps simplex/demux/pod5 subsets" "$B" basecalling -i "$T/pod5" -o "$T/e4" --kit SQK-NBD114-24 --keep-intermediate $C
[ -s "$T/e4/01_basecalling/intermediate/simplex/calls.bam" ] && ok "  intermediates kept" || bad "keep-intermediate"
t "--include-unclassified"           "$B" basecalling -i "$T/pod5" -o "$T/e5" --kit SQK-NBD114-24 --include-unclassified $C
echo "-- dorado duplex crashes (e.g. segmentation fault)"
export MOCK_DUPLEX_ARGS="$T/duplex_args.txt" MOCK_DUPLEX_MARK="$T/mockmark"; : > "$MOCK_DUPLEX_ARGS"
MOCK_DUPLEX_CRASH="barcode03:smallbatch" "$B" basecalling -i "$T/pod5" -o "$T/c1" $K $C >"$T/last.log" 2>&1 && ok "a crash that a smaller batch size cures: run completes" || { bad "retry run"; tail -8 "$T/last.log"; }
has "$T/c1/01_basecalling/duplex/barcode03.duplex.bam"
grep -q "\[barcode03\] dorado duplex crashed (exit 139) - trying once more with: --batchsize 64" "$T/last.log" && ok "  crash reported (exit 139) and retried with --batchsize 64" || bad "retry message: $(grep -i crash "$T/last.log")"
grep -q -- "--batchsize 64" "$MOCK_DUPLEX_ARGS" && [ "$(grep -c -- "--batchsize" "$MOCK_DUPLEX_ARGS")" = 1 ] && ok "  only the retry carries --batchsize" || bad "duplex args: $(cat "$MOCK_DUPLEX_ARGS")"
has "$T/c1/01_basecalling/logs/dorado_duplex_barcode03.log"
ls "$T"/c1/01_basecalling/duplex/*.part >/dev/null 2>&1 && bad ".part file left behind" || ok "  no half-written .part files"
rm -f "$T"/mockmark.*
if MOCK_DUPLEX_CRASH="barcode03" "$B" basecalling -i "$T/pod5" -o "$T/c2" $K $C >"$T/last.log" 2>&1; then bad "a barcode that always crashes should end with an error"; else ok "a barcode that always crashes -> non-zero exit"; fi
grep -q "dorado duplex did not work for: barcode03" "$T/last.log" && ok "  the failed barcode is named" || bad "failed barcode not named: $(tail -5 "$T/last.log")"
has "$T/c2/01_basecalling/duplex/barcode01.duplex.bam"; has "$T/c2/01_basecalling/duplex/barcode07.duplex.bam"
[ ! -e "$T/c2/01_basecalling/duplex/barcode03.duplex.bam" ] && ok "  the other barcodes finished, the failed one has no BAM" || bad "failed barcode has a BAM"
grep -q "about to crash" "$T/c2/01_basecalling/logs/dorado_duplex_barcode03.log" && ok "  dorado's messages are in logs/dorado_duplex_barcode03.log" || bad "dorado log"
[ -d "$T/c2/01_basecalling/intermediate/pod5_by_barcode/barcode03" ] && ok "  pod5 subset of the failed barcode kept for debugging" || bad "pod5 subset removed"
rm -f "$T"/mockmark.*
"$B" basecalling -i "$T/pod5" -o "$T/c2" $K $C >"$T/last.log" 2>&1 && has "$T/c2/01_basecalling/duplex/barcode03.duplex.bam" && ok "  rerun of the same command finishes only the failed barcode" || { bad "rerun after crash"; tail -6 "$T/last.log"; }
grep -q "barcode01\] duplex BAM already exists - keeping" "$T/last.log" && [ ! -d "$T/c2/01_basecalling/intermediate" ] && ok "  finished barcodes kept; intermediates removed after success" || bad "rerun details"
rm -f "$T"/mockmark.*
if MOCK_DUPLEX_CRASH="plain" "$B" basecalling -i "$T/pod5_plain" -o "$T/c3" --kit SQK-LSK114 $C >"$T/last.log" 2>&1; then bad "non-multiplexed crash should fail"; else grep -q "dorado duplex failed for the whole run" "$T/last.log" && ok "non-multiplexed run: crash -> clear error with the log name" || bad "non-multiplexed crash message"; fi
rm -f "$T"/mockmark.*
MOCK_DUPLEX_CRASH="barcode03:once" "$B" basecalling -i "$T/pod5" -o "$T/c4" $K --set DORADO_DUPLEX_RETRY_EXTRA= $C >"$T/last.log" 2>&1 && bad "retry switched off: crash should fail" || ok "DORADO_DUPLEX_RETRY_EXTRA empty -> no retry"
unset MOCK_DUPLEX_ARGS MOCK_DUPLEX_MARK; rm -f "$T"/mockmark.*

echo "-- explicit tool paths (MAFFT_BIN, ... in the config) and missing-tool messages"
mkdir -p "$T/own" "$T/emptyenv"
printf '#!/usr/bin/env bash\necho "own-mafft 9.9"\n' > "$T/own/mafft"; chmod +x "$T/own/mafft"
printf '%s\n' "ENV_BIN=$HERE/mock_bin" "BLAST_DB=$T/nt" "THREADS=2" "MAFFT_BIN=$T/own/mafft" "RANDOM_PERCENT=100" > "$T/own.conf"
"$B" check TrEase -c "$T/own.conf" >"$T/last.log" 2>&1 || true
grep -q "own-mafft 9.9" "$T/last.log" && grep -q "$T/own/mafft" "$T/last.log" && ok "MAFFT_BIN beats the mafft of ENV_BIN" || { bad "MAFFT_BIN not used"; cat "$T/last.log" | head -20; }
grep -q "$HERE/mock_bin/fastme" "$T/last.log" && ok "  the other tools still come from ENV_BIN" || bad "other tools not from ENV_BIN"
printf '%s\n' "ENV_BIN=$HERE/mock_bin" "BLAST_DB=$T/nt" "FASTME_BIN=$T/own/does_not_exist" > "$T/own2.conf"
"$B" check TrEase -c "$T/own2.conf" >"$T/last.log" 2>&1 || true
grep -q "FASTME_BIN=.*not an executable file" "$T/last.log" && ok "a FASTME_BIN that is not executable gives a warning" || bad "no warning for a bad FASTME_BIN"
grep -q "$HERE/mock_bin/fastme" "$T/last.log" && ok "  and the tool is looked up in PATH instead" || bad "no fallback to PATH"
printf '%s\n' "ENV_BIN=$T/emptyenv" "BLAST_DB=$T/nt" > "$T/own3.conf"
if ! PATH="/usr/bin:/bin" command -v mafft >/dev/null 2>&1; then
  if PATH="/usr/bin:/bin" "$B" check TrEase -c "$T/own3.conf" >"$T/last.log" 2>&1; then bad "check should fail without mafft"; else ok "check fails when a tool is missing"; fi
  grep -q "MAFFT_BIN=/path/to/mafft" "$T/last.log" && grep -q "install.sh" "$T/last.log" && ok "  the message says how to fix it (install.sh or MAFFT_BIN)" || bad "missing-tool hint: $(grep -i mafft "$T/last.log")"
fi

if "$B" cleanreads -o "$T/empty" $K $C >"$T/last.log" 2>&1; then bad "cleanreads with no input should fail"; else grep -q "needs duplex BAM" "$T/last.log" && ok "cleanreads without input -> clear message" || bad "cleanreads message"; fi
if "$B" basecalling -i "$T/nonexistent" -o "$T/e6" $K $C >"$T/last.log" 2>&1; then bad "missing pod5 should fail"; else ok "missing input rejected"; fi
if "$B" nonsense >"$T/last.log" 2>&1; then bad "unknown command should fail"; else ok "unknown command rejected"; fi

echo; [ "$fail" = 0 ] && echo "ALL TESTS PASSED" || { echo "SOME TESTS FAILED"; exit 1; }
