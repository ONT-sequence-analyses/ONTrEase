#!/usr/bin/env bash
# help.sh - the --help / -h texts of ONTrEase (sourced by bin/ONTrEase)
#
#   ONTrEase --help                         the whole program: modules, workflows, options that every part understands
#   ONTrEase --help-all                     everything: the main page followed by the page of every module and workflow
#   ONTrEase <module> --help                basecalling | cleanreads | TrEase
#   ONTrEase <workflow> --help              basecalling-cleanreads-TrEase (alias: all, ONTrEase), basecalling-cleanreads
#   ONTrEase check|report|workflows --help
#
# A page lists ONLY what belongs to it: the options every part understands (-i -o -n -c -t ...), the options of the modules
# in that part (a workflow = the options of its modules, one section per module), and nothing else.

# ---- small helpers ------------------------------------------------------------------------------------------------
_first_of() { set -- $1; printf '%s' "$1"; }                       # first word of a chain
_in_chain() { case " $1 " in *" $2 "*) return 0;; esac; return 1; }  # _in_chain "a b c" b

_sections() { printf '%s' "$1"; }                                                                           # the module sections of a chain

# ---- what a module does (one line each) ----------------------------------------------------------------------------
_about() {
  case "$1" in
    basecalling) echo "pod5 folder -> duplex BAM per barcode (or for the whole run) + duplex count table";;
    cleanreads)  echo "duplex BAM/FASTQ -> clean FASTQ + FASTA (simplex parents removed, trimmed, porechop, NanoFilt)";;
    TrEase)      echo "FASTA/FASTQ -> best BLAST hit of every read -> alignment -> trees (FastME, RAxML-NG, MrBayes)";;
  esac
}
_usage_args() {  # $1 = first module of the chain, $2 = chain
  local extra=""
  case "$1" in basecalling|cleanreads) case " $2 " in *" TrEase "*) extra=" --blast-db DB";; esac;; esac
  case "$1" in
    basecalling) echo "-i POD5_DIR -o OUTDIR --kit KIT${extra} [options]";;
    cleanreads)  echo "-i INPUT -o OUTDIR --kit KIT${extra} [options]";;
    TrEase) echo "-i READS -o OUTDIR --blast-db DB [options]";;
  esac
}
# description of a chain: "basecalling -> cleanreads -> MEGANise: pod5 folder -> .rma6 files"
_chain_about() {  # $1 = sections
  local first last start end
  first="$(_first_of "$1")"; last="${1##* }"
  case "$first" in basecalling) start="pod5 folder";; cleanreads) start="duplex BAM/FASTQ";; *) start="reads";; esac
  case "$last" in
    TrEase) end="alignment + trees (one set per barcode)";;
    *) end="clean reads (stops before the next module)";;
  esac
  [ "$1" = "basecalling cleanreads" ] && end="duplex BAMs -> clean reads (stops after the clean reads)"
  echo "$(echo "$1" | sed 's/ / -> /g'): $start -> $end"
}

# ---- general options -----------------------------------------------------------------------------------------------
_opt_input() {   # $1 = first module of the chain
  case "$1" in
    basecalling) echo "  -i, --input DIR       pod5 folder; every folder below it that holds .pod5 files is analysed on its own";;
    cleanreads)
      echo "  -i, --input PATH      a BAM/FASTQ file, or a folder of them (nested folders: each folder on its own)"
      echo "                        without -i: the output of the previous module in -o";;
    TrEase)
      echo "  -i, --input PATH      a FASTA/FASTQ file, or a folder of them (one tree per file)"
      echo "                        without -i: the output of the previous module in -o";;
  esac
}
_opt_output() {  # $1 = chain
  local m dirs=""
  for m in $1; do
    case "$m" in basecalling) dirs+=" 01_basecalling,";; cleanreads) dirs+=" 02_cleanreads,";; TrEase) dirs+=" 03_TrEase,";; esac
  done
  echo "  -o, --outdir DIR      output folder (creates${dirs} logs)"
}
_opt_common() {  # $1 = chain
  _opt_input "$(_first_of "$1")"
  _opt_output "$1"
  cat <<'EOF2'
  -n, --name NAME       run name (default: name of the output folder)
  -c, --config FILE     config file
  -t, --threads N       threads (default: all cores)
EOF2
}
_opt_general() {
  cat <<'EOF2'
  --set KEY=VALUE       override a config setting for this run
  --no-report | --force | --dry-run
  -h, --help
EOF2
}
_opt_nested() {  # $1 = chain
  local first; first="$(_first_of "$1")"
  echo "  --include-fail-skip   also analyse *_fail / *_skip folders"
  case "$first" in
    basecalling)
      if [ "$(echo "$1" | wc -w)" -gt 1 ]; then
        echo "  (--flat and --pool are not available when the run starts with basecalling; they work from cleanreads on)"
      fi;;
    cleanreads)
      echo "  --flat                one run for a nested input: one sample per sub-folder, results together"
      echo "  --pool                merge the reads of the files into ONE sample (with --flat: of all folders)";;
    *)        echo "  --flat                one run for a nested input: one sample per sub-folder, results together";;
  esac
}

# ---- options of the modules ----------------------------------------------------------------------------------------
_opt_kit() {
  cat <<'EOF2'
  --kit NAME            sequencing kit, e.g. SQK-NBD114-24 (required)
  --multiplexed yes|no  override the kit lookup (unknown kits: ONTrEase asks)
EOF2
}
_opt_basecalling() {
  cat <<'EOF2'
  --model NAME          sup (default) | hac | fast | path to a model
  --keep-intermediate   keep simplex calls, demux BAMs and pod5 subsets
  --include-unclassified  also run duplex on unclassified reads
  More: --set DORADO_EXTRA= / DORADO_DUPLEX_EXTRA= / DORADO_DEMUX_EXTRA=   (extra dorado options)
EOF2
}
_opt_cleanreads() {
  cat <<'EOF2'
  --min-q N             minimum average read Q (default 20)
  --min-len N           minimum read length (default 1000)
  More: --set USE_PORECHOP=0 | MIN_GC= | MAX_GC=   (default 0.01 / 0.99)
EOF2
}
_opt_blastdb() {
  cat <<'EOF2'
  --blast-db PATH       BLAST database, e.g. /db/nt (required)
  --blast-threads N     blastn threads (default 4)
EOF2
}
_opt_subset() {  # $1 = chain
  local def="all reads"
  cat <<EOF2
  Which reads are blasted (at most ONE of these; default: $def)
    --bestQ-percent N     the best N % by read quality (FASTQ only)
    --longest-percent N   the longest N % of the reads
    --random-percent N    a random N % of the reads            --seed N (default 1)
EOF2
}
_opt_trease() {
  cat <<'EOF2'
  --tree LIST           fastme (default), raxml-ng, mrbayes; comma list, the FIRST gives the topology
  --no-merge-support    no merged-support tree (default: written when more than one method is used)
  --bootstrap N         FastME / RAxML-NG bootstrap replicates (default 1000; 0 = none)
  --fastme-model T|4|K|J|p|L   FastME distance model (default T = TN93)
  --raxml-model M       RAxML-NG model (default GTR+I+G)
  --mrbayes-ngen N      MrBayes generations (default 5000000)
  --mrbayes-burnin F    MrBayes burn-in fraction (default 0.30)
  --max-gap-percent N   drop sequences with more than N % gaps after cropping (default 80)
  --flank-percent N     hit sequence kept on each side, % of the query length (default 5)
EOF2
}

# ---- one page: title, alias line, chain (modules in order), the name to type -----------------------------------------
_page() {
  local title="$1" aka="$2" chain="$3" first secs s n=0
  first="$(_first_of "$chain")"; secs="$(_sections "$chain")"; for s in $secs; do n=$((n + 1)); done
  echo "ONTrEase $VERSION - $title"
  [ -z "$aka" ] || echo "$aka"
  echo
  echo "USAGE"
  echo "  ONTrEase ${4:-$title} $(_usage_args "$first" "$secs")"
  echo
  if [ "$n" -gt 1 ]; then _chain_about "$secs"; else _about "$secs"; fi
  echo
  echo "GENERAL OPTIONS"
  _opt_common "$chain"
  _opt_general | sed '$d'
  _opt_nested "$chain"
  echo "  -h, --help"
  echo
  for s in $secs; do
    case "$s" in
      basecalling) echo "BASECALLING OPTIONS"; _opt_kit; _opt_basecalling; echo;;
      cleanreads)
        echo "CLEANREADS OPTIONS"
        if ! _in_chain "$secs" basecalling; then _opt_kit; fi
        _opt_cleanreads; echo;;
      TrEase)   echo "TREASE OPTIONS"; _opt_blastdb; _opt_subset "$chain"; _opt_trease; echo;;
    esac
  done
}

_examples() {  # $1 = topic
  echo "EXAMPLE"
  case "$1" in
    basecalling) echo "  ONTrEase basecalling -i pod5 -o results --kit SQK-NBD114-24 --model hac";;
    cleanreads)  echo "  ONTrEase cleanreads -i duplex_bams -o results --kit SQK-NBD114-24 --min-q 18";;
    TrEase) echo "  ONTrEase TrEase -i fasta -o results --blast-db /db/nt --random-percent 10 --tree fastme,raxml-ng,mrbayes";;
    "$W_PHY")   echo "  ONTrEase basecalling-cleanreads-TrEase -i pod5 -o results --kit SQK-NBD114-24 --blast-db /db/nt --tree fastme,raxml-ng";;
    "$W_BC")    echo "  ONTrEase basecalling-cleanreads -i pod5 -o results --kit SQK-NBD114-24";;
  esac
  echo
  case "$1" in
    TrEase)    echo "Manual: docs/ONTrEase_Manual.md   (tutorials 6 and 7)";;
    *)         echo "Manual: docs/ONTrEase_Manual.md";;
  esac
}

# ---- the main page -------------------------------------------------------------------------------------------------
help_main() {
  local WF_TABLE
  WF_TABLE="$(printf '  %-33s %-26s %s\n' \
    "$W_PHY" "pod5 -> alignment + trees" "(alias: all)" \
    "$W_BC" "pod5 -> clean reads" "")"
  cat <<EOF2
ONTrEase $VERSION - nanopore pod5 -> duplex reads -> clean reads -> reads placed on trees

USAGE
  ONTrEase <module|workflow> -i INPUT -o OUTDIR [options]
  ONTrEase <module|workflow> --help        options of that part only

MODULES (each can be run alone)
  basecalling   pod5 folder -> duplex BAM per barcode
  cleanreads    duplex BAM/FASTQ -> clean FASTQ + FASTA
  TrEase        reads -> best BLAST hit -> alignment -> trees (FastME, RAxML-NG, MrBayes)

WORKFLOWS (modules chained; -i = input of the first module)
$WF_TABLE
  Other chains: run the modules one after the other with the same -o.

OTHER COMMANDS
  check [module|workflow]   verify tools, GPU, databases
  report -o OUTDIR          rebuild the HTML report of a finished run
  workflows | version
  MakeSyntax "sentence"     write the complete command line(s) from a sentence; asks for what is missing

GENERAL OPTIONS (every module and workflow)
  -i, --input PATH      input of the first module
  -o, --outdir DIR      output folder
  -n, --name NAME       run name (default: name of the output folder)
  -c, --config FILE     config file
  -t, --threads N       threads (default: all cores)
  --set KEY=VALUE       override a config setting for this run
  --no-report | --force | --dry-run
  -h, --help            this page, or the page of a module / workflow

EXAMPLE
  ONTrEase $W_PHY -i pod5 -o results --kit SQK-NBD114-24 --blast-db /db/nt

More: ONTrEase <part> --help | --help-all | docs/ONTrEase_Manual.md
Other analyses (assembly, BLAST + MEGAN, trees): ONTanalyzer, https://github.com/ONT-sequence-analyses
EOF2
}

help_check() {
  cat <<EOF
ONTrEase $VERSION - check

USAGE
  ONTrEase check [module|workflow] [--kit NAME] [--blast-db PATH]

WHAT IT DOES
  Verifies the programs, the GPU (for dorado), the databases and the config for a module or workflow (default: everything) and
  prints one line per item. Nothing is run and nothing is written.

OPTIONS
  [module|workflow]     basecalling | cleanreads | TrEase, or a workflow name
  -c, --config FILE     config file to check (default: ./ONTrEase.conf, ~/.config/ONTrEase/ONTrEase.conf, <bundle>/config/)
  --blast-db PATH       BLAST database to check (TrEase)
  --kit NAME            sequencing kit to check
  -h, --help            this page

EXAMPLES
  ONTrEase check
  ONTrEase check TrEase --blast-db /db/nt
EOF
}

help_report() {
  cat <<EOF
ONTrEase $VERSION - report

USAGE
  ONTrEase report -o OUTDIR

WHAT IT DOES
  Rebuilds the HTML report(s) of a finished run from the files in OUTDIR (a report is written automatically at the end of every
  run; use this after you changed something by hand, or when a run was stopped).

OPTIONS
  -o, --outdir DIR      the output folder of the run
  -h, --help            this page

EXAMPLE
  ONTrEase report -o /data/results/run1
EOF
}

help_makesyntax() {
  python3 -I "$ONTANALYZER_HOME/lib/makesyntax.py" --prog "ONTrEase" --home "$ONTANALYZER_HOME" -- --help
}

help_workflows() {
  cat <<EOF
ONTrEase $VERSION - workflows

USAGE
  ONTrEase workflows            list the workflows
  ONTrEase <workflow> --help    the options of one workflow

WORKFLOWS
  $W_PHY   (also: all)
  $W_BC
EOF
}

# help_topic NAME  (canonical module / workflow name, or main|check|report|workflows)
help_topic() {
  case "$1" in
    basecalling|cleanreads|TrEase)
      _page "$1" "" "$1" "$1"; _examples "$1";;
    "$W_PHY")   _page "workflow $W_PHY" "(alias: all, ONTrEase)" "$(workflow_chain "$W_PHY")" "$W_PHY"; _examples "$W_PHY";;
    "$W_BC")    _page "workflow $W_BC" "" "$(workflow_chain "$W_BC")" "$W_BC"; _examples "$W_BC";;
    check) help_check;;
    report) help_report;;
    workflows|workflow) help_workflows;;
    makesyntax) help_makesyntax;;
    *) help_main;;
  esac
}

help_all() {
  local t
  help_main
  for t in basecalling cleanreads TrEase "$W_PHY" "$W_BC" makesyntax; do
    printf '\n%s\n\n' "================================================================================================"
    help_topic "$t"
  done
}
