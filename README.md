# ONTrEase

Nanopore **pod5 → duplex reads → clean reads → individual reads placed on phylogenetic trees** — three modules (`basecalling`, `cleanreads`, `TrEase`). Each module runs on its own, or all three are chained in one command. Nested input folders are analysed folder by folder; a read-statistics table and an HTML report are written for every run.

Repository: <https://github.com/ONT-sequence-analyses/ONTrEase> · **Version 1.0.3**

```bash
git clone https://github.com/ONT-sequence-analyses/ONTrEase.git && cd ONTrEase
./install.sh --install-miniforge --link-bin ~/.local/bin          # installs every program listed below
ONTrEase basecalling-cleanreads-TrEase -i /path/to/pod5 -o /path/to/results --kit SQK-NBD114-24 --blast-db /db/nt
./uninstall.sh                                                    # removes it all again
```

## Help
```bash
ONTrEase --help                              # the whole program: modules, workflows, options every part understands
ONTrEase basecalling --help                  # one module: only the options of basecalling (+ the general ones)
ONTrEase TrEase --help                         # modules: basecalling | cleanreads | TrEase
ONTrEase basecalling-cleanreads-TrEase --help    # a workflow: one section per module of the chain
ONTrEase --help-all                          # every page, one after the other
```
`-h` works in place of `--help`; the aliases `--pod5`, `--bam`, `--fastq`, `--fasta` (for `-i`) and `--kit-name` (for `--kit`) are accepted but no longer listed on the pages; `ONTrEase check --help`, `report --help` and `workflows --help` describe the other commands.

**Manual with tutorials:** [`docs/ONTrEase_Manual.md`](docs/ONTrEase_Manual.md) — step-by-step tutorials for every analysis, a reference of all settings, and the complete text of every help page.

## Which package do you need? ONTrEase and its sister packages

**ONTrEase is a stand-alone package for one analysis: it gives you the best BLAST hit of every read, an alignment of reads and hits, and trees (FastME, RAxML-NG, MrBayes).** It is the same pipeline as the ONTanalyzer workflow `basecalling-cleanreads-TrEase` — same code, same options, same results — but it installs only the programs this analysis needs.

**ONTanalyzer is the multi-purpose package.** It deals with several kinds of analyses of nanopore data: taxonomic classification of reads (BLAST → MEGAN), phylogenetic placement of individual reads, and assembly of the dataset, always with basecalling and cleaning of the reads at the base. If you need more than one of these, use ONTanalyzer; if you are interested in one specific analysis only, use the matching package. All packages are separate repositories in <https://github.com/ONT-sequence-analyses>:

| package | = ONTanalyzer workflow | what it does | repository |
|---|---|---|---|
| **ONTanalyzer** | all of them | several kinds of analyses of nanopore data in one install (BLAST → MEGAN, assemblies, trees) | <https://github.com/ONT-sequence-analyses/ONTanalyzer> |
| **MEGANiseONT** | `basecalling-cleanreads-MEGANise` | pod5 → clean reads → BLAST → MEGAN (`.rma6`, reads per taxon) | <https://github.com/ONT-sequence-analyses/MEGANiseONT> |
| **GENOMiseONT** | `basecalling-cleanreads-GENOMise` | pod5 → clean reads → genome assembly + QUAST / gfastats / Inspector / BUSCO | <https://github.com/ONT-sequence-analyses/GENOMiseONT> |
| **ONTrEase** (this package) | `basecalling-cleanreads-TrEase` | pod5 → clean reads → best BLAST hit per read → alignment → trees (placement of individual reads) | <https://github.com/ONT-sequence-analyses/ONTrEase> |
| **ONT2cleanDuplex** | `basecalling-cleanreads` | pod5 → duplex reads → clean reads | <https://github.com/ONT-sequence-analyses/ONT2cleanDuplex> |

## Software needed (all of it is installed by `./install.sh`, or you point to your own copy)
| program | needed by | `install.sh` installs it from | use your own copy |
|---|---|---|---|
| **Dorado** (2.1.1) — `dorado` | basecalling, cleanreads | ONT download site → `tools/dorado-…/` | `--dorado-path FILE` · `DORADO_BIN` |
| **pod5** — `pod5` | basecalling (barcoded kits) | pip → conda env | `--pod5-path FILE` · `POD5_BIN` |
| **samtools** ≥ 1.17 | basecalling, cleanreads | conda; else built from source (`tools/samtools-…/`) | `--samtools-path FILE` · `SAMTOOLS_BIN` |
| **Porechop** 0.2.4 — `porechop` | cleanreads | GitHub source, built → `tools/Porechop-…/` | `--porechop-path FILE` · `PORECHOP_BIN` |
| **NanoFilt** | cleanreads | conda; else pip | `--nanofilt-path FILE` · `NANOFILT_BIN` |
| **BLAST+** (2.16.0) — `blastn`, `blastdbcmd` | TrEase | conda; else NCBI binaries (`tools/ncbi-blast-…/`) | `--blast-path FILE|DIR` · `BLASTN_BIN`, `BLASTDBCMD_BIN` |
| **MAFFT** — `mafft` | TrEase | conda | `--mafft-path FILE` · `MAFFT_BIN` |
| **FastME** — `fastme` | TrEase (default tree method) | conda | `--fastme-path FILE` · `FASTME_BIN` |
| **CD-HIT** — `cd-hit-est` | TrEase (redundancy removal) | conda | `--cdhit-path FILE` · `CDHIT_BIN` |
| **RAxML-NG** — `raxml-ng` | TrEase (`--tree raxml-ng`) | conda | `--raxml-ng-path FILE` · `RAXMLNG_BIN` |
| **MrBayes** — `mb` | TrEase (`--tree mrbayes`) | conda | `--mrbayes-path FILE` · `MRBAYES_BIN` |
| **Python** ≥ 3.8 + **matplotlib** | reports, tree pictures, helper scripts | conda env (`tools/env`) | any `python3` with matplotlib in PATH |
| **perl** with threads | cleanreads (read selection) | not installed — comes with Linux | — |
| **NVIDIA GPU + driver** | basecalling | not installable by a user | — |

For every program the rule is the same: a path you give (`--<tool>-path`, or `<TOOL>_BIN=` in the config) is used and nothing is installed for it; otherwise `install.sh` installs it and writes the path it used into `config/ONTrEase.conf`. A path in the config always beats the same program found in `PATH`. `ONTrEase check` lists what is found and where.

## Modules

| module | input → output | what it does |
|---|---|---|
| `basecalling` | pod5 folder (nested folders ok) → `01_basecalling/duplex/*.duplex.bam`, `counts/duplex_counts.tsv` | **Multiplexing kit:** `dorado basecaller --kit-name` → `dorado demux --no-classify` → per barcode: read IDs → `pod5 subset` → `dorado duplex`. **Other kits:** `dorado duplex` on the whole run. Then a table of how many duplex reads were made. Simplex calls, demux BAMs and pod5 subsets are deleted afterwards (`--keep-intermediate` keeps them). |
| `cleanreads` | duplex BAM/FASTQ → `02_cleanreads/` | remove simplex reads that contributed to duplex reads (`dx:i:-1`) → trim adapters/barcodes (multiplexed: `dorado demux --kit-name` again per barcode; otherwise `dorado trim --sequencing-kit --no-trim-primers`; primers are never trimmed) → porechop → min. average Q (`--min-q`, 20) → min. length (`--min-len`, 1000) → GC → rename reads → FASTQ + FASTA |
| `TrEase` | FASTA/FASTQ → `03_TrEase/<sample>/` | best BLAST hit of every read → hit region cut out → reads + hits → redundancy removed (CD-HIT) → MAFFT → alignment cropped to the first query and gappy sequences removed → **FastME** (default) / **RAxML-NG** / **MrBayes** trees → pictures; merged support values for several methods. Default: **all reads** (`--longest-percent`, `--random-percent`, `--bestQ-percent` choose a subset) |

## Workflows

| workflow | starts from | |
|---|---|---|
| `basecalling-cleanreads-TrEase` (also `all`, or the package name `ontrease`) | pod5 folder — the reads of every barcode on trees | the whole pipeline |
| `basecalling-cleanreads` | pod5 folder — stops after the clean reads | = **ONT2cleanDuplex** |

Other chains: run the modules one after the other with the same `-o` (a module without `-i` reads the previous module's output). `ONTrEase <workflow> -i INPUT -o OUTDIR ...` — `-i` is the input of the **first** module. `ONTrEase workflows` lists them; `ONTrEase check [module|workflow]` verifies the tools.

## Nested input folders (`--flat`, `--pool`)
A **unit** is any folder, at any depth, that directly holds the input files of the first module (`.pod5`; BAM/FASTQ; FASTA/FASTQ).

* **Every unit is analysed on its own** and its results go to `OUTDIR/<path below -i>/` — so `-i project` with `project/run1/pod5` and `project/run2/sub/pod5` gives `OUTDIR/run1/…` and `OUTDIR/run2/sub/…`. Every result folder holds `input_path.txt` (where the data came from); `OUTDIR/unit_map.tsv` lists result folder, input folder, number of input files, run name and status; `combined_read_statistics.tsv` and `combined_report.html` cover all folders.
* Folders called `*_fail`, `*_skip`, hidden folders (and `unclassified*` for reads) are skipped; `--include-fail-skip` includes `*_fail` / `*_skip`.
* A failing unit does **not** stop the others; the exit status is 1 if any unit failed, and the same command resumes where it stopped. A single folder (even deep below `-i`) gives flat output in `OUTDIR` as usual. The folders ONTrEase itself made in an earlier run (`01_basecalling/duplex`, `02_cleanreads/fastq`, …) are not repeated in the new paths, so the output of an earlier run can be used as `-i`.
* `-n NAME` is the run name; with nested folders each unit is called `NAME_<path with _>`.
* **`--flat`** (from `cleanreads` on; **not** for `basecalling`) = no splitting: ONE run — a folder with sub-folders = one sample per sub-folder, all results together in `OUTDIR`.
* **`--pool`** merges the reads into ONE sample; **`--flat --pool`** merges the reads of all folders into one sample.

## Read statistics (error-probability quality)
The quality of a read is the **error-probability based** one: `Q = −10·log10( mean( 10^(−q/10) ) )` over the bases of the read; an arithmetic mean of Phred values is never used (a read with Q10 and Q20 bases is Q 12.6, not 15). The mean Q of a set of reads is calculated the same way over the reads (so poor reads weigh in, as they should). `cleanreads` filters with NanoFilt, whose `-q` check is the error-probability one; `ONTrEase check cleanreads` verifies this with a two-read test.

For every unit a **read-statistics funnel** is written (`read_statistics.tsv`): reads, bases, mean read length, N50, mean and median read Q after every step of every module that ran (all reads of the barcode → duplex reads → cleanreads steps).

## Report
At the end of every run (and with `ONTrEase report -o OUTDIR` for a finished one; `--no-report` switches it off) a **detailed report** is written: `ONTrEase_report.html` (one self-contained file with the plots embedded) plus `report_tables/*.tsv` and `report_plots/*.png`. Sections depend on the modules that ran:

* run summary: command line, version, input/output paths, the **settings that differ from the defaults**, date, host, threads
* read statistics (the funnel above, with plots)
* basecalling: reads, duplex/simplex counts per barcode
* cleanreads: reads and bases after each step, histograms of read length and quality
* TrEase: sequences used and dropped, the alignment, the trees, MrBayes convergence
* **software used for which part of the analysis, with versions** (`logs/software_versions.tsv`)
* paths of all result files

Nested runs get one report per unit plus `combined_report.html` with links.

## TrEase
`ONTrEase TrEase -i reads.fasta -o OUT --blast-db /db/nt [options]` (input: a FASTA/FASTQ file or a folder of them; a folder gives one analysis per file). Per sample, in `OUT/03_TrEase/<sample>/`:

| file | content |
|---|---|
| `blast_hits.tsv`, `best_hits.tsv`, `hits_table.tsv` | all hits, the best hit per read (highest bit score) and the table per read (`no_hit` / `fetch_failed` too) |
| `intermediate_dataset.fasta` | all reads (`Q_…`) + the extracted hit sequences (`H_<accession>_<from>-<to>_<fwd\|rev>`) |
| `nonredundant.fasta`, `dedup_clusters.tsv` | identical, contained and reverse-complement copies removed, and what went into which representative |
| `aligned.fasta`, `aligned_clean.fasta`, `cleaning_report.tsv`, `dropped_sequences.tsv` | the MAFFT alignment and the alignment cropped to the first query with gappy sequences removed — **the trees are built from the cleaned one** |
| `trees/<method>/` | `tree.nwk/.png/.svg` for `fastme`, `raxml-ng`, `mrbayes` (+ `convergence.tsv`); with several methods `trees/merged_support/` has the support values of all methods on the first tree (`100/087/034`) |
| `OUT/03_TrEase/TrEase_summary.tsv` | one row per sample |

* **Which reads:** all reads by default; `--bestQ-percent N`, `--longest-percent N` or `--random-percent N` (`--seed N`) choose a subset. A tree needs at least 4 distinct sequences.
* **Trees:** `--tree fastme,raxml-ng,mrbayes` (the first gives the topology); FastME TN93 with 1000 bootstrap replicates (shown as percent), RAxML-NG `--all` with GTR+I+G, MrBayes GTR (`nst=6`) 5 000 000 generations with 30 % burn-in; `--bootstrap N`, `--fastme-model`, `--raxml-model`, `--mrbayes-ngen`, `--mrbayes-burnin`, `--max-gap-percent N`, `--flank-percent N`.

## Databases: where to download them and how ONTrEase finds them

ONTrEase installs programs, **not** databases (they are very large). You download them once, and then tell ONTrEase the path — either with an option on every run or once in `config/ONTrEase.conf` (a copy of `config/ONTrEase.conf.example`). `ONTrEase check` tells you whether the databases are found and usable.

### BLAST database (for TrEase)
* **BLAST+** is installed by `./install.sh` (see "Software needed"); or point to your own with `--blast-path`.
* **BLAST database:** the NCBI `nt` database (very large, > 300 GB) or any other BLAST nucleotide database. `./install.sh --with-nt /data/blast` downloads and unpacks nt (hours; rerun to resume) and writes `BLAST_DB=/data/blast/nt` into the config; or do it yourself (`update_blastdb.pl --decompress nt`) and give it with `--blast-db /data/blast/nt` or `BLAST_DB` in the config. Give the path **with the database name and without an extension**. 
* `ONTrEase check TrEase --blast-db /data/blast/nt` verifies the programs and the database.

### Other downloads
* **Dorado models** are downloaded by dorado at first use (internet needed; or `dorado download --model sup` beforehand).

## MakeSyntax: write the command from a sentence
```bash
ONTrEase MakeSyntax "make a phylogenetic tree with fastme and raxml from /data/reads.fasta, 10 percent random reads"
```
prints the complete command line(s) for what the sentence says. Whatever is missing (organism, paths, kit, BLAST database …) is **asked for** instead of left out; in a script
(`--no-ask`) the open questions are printed together with the `--answer KEY=VALUE` options that answer them. It works offline (a dictionary of the words people use
for the options, tolerant to typos, plus a reader of numbers such as `2 kb`, `q10`, `>= 10`, `10 percent`), it never runs anything, and every command is made only
of options of this package. `--verify` tests the printed commands with `--dry-run`; `--teach "PHRASE" --means "--option value"` adds your own words.
Tutorial and a worked example: `docs/ONTrEase_Manual.md`; `ONTrEase MakeSyntax --help`.
Not tested here: the BUSCO lineage names it suggests from the organism and the organelle fallback taxa (written from memory; check them with `busco --list-datasets`).

## Requirements
* Linux x86_64, no root. **NVIDIA GPU + driver** for `basecalling`; the other modules need none.
* perl with threads (normal on Debian/Ubuntu/RHEL); conda/mamba is used when present (`--install-miniforge` sets it up), without conda the tools are built directly and `make` + `g++` are needed
* Internet during install and for Dorado's first model download
* A BLAST database such as nt (see "Databases"; `--with-nt DIR` downloads it).

## Install
```bash
tar xzf ONTrEase-1.0.3.tar.gz && cd ONTrEase      # or: git clone https://github.com/ONT-sequence-analyses/ONTrEase.git
./install.sh --install-miniforge --link-bin ~/.local/bin
```
For **every** program in the table at the top, `install.sh` first uses the executable you name (`--<tool>-path`; nothing is downloaded for it); everything else is installed: one conda environment in `tools/env` (python, matplotlib and every conda tool you did not give a path for), Dorado and Porechop in `tools/`. The path that ends up being used for each program is written to `config/ONTrEase.conf` (`SAMTOOLS_BIN=…`), so nothing has to be added to `PATH` by hand.
```bash
./install.sh --install-miniforge                                   # install everything
./install.sh --mafft-path /opt/mafft/bin/mafft --skip-tool mrbayes     # use your own MAFFT, no MrBayes
./install.sh --skip-env --dorado-path /opt/dorado/bin/dorado       # no conda: PATH tools are used, the rest is built into tools/
./install.sh --dry-run                                             # show the plan, write nothing
```
The conda step uses the fast libmamba solver (mamba/micromamba, conda ≥ 23.10, or conda-libmamba-solver); with an older conda, `--install-miniforge` makes the installer use a private Miniforge in `tools/` instead. Options: `--prefix`, `--env-name NAME` (a named conda env), `--skip-env`, `--link-bin DIR`, `--skip-tool NAME`; `./install.sh --help` lists all. Then edit `config/ONTrEase.conf` if you want other defaults and run `ONTrEase check`.

## Uninstall
```bash
./uninstall.sh --dry-run     # list what would be removed
./uninstall.sh               # asks, then removes tools/ (what install.sh created), the named conda env, the --link-bin link and config/ONTrEase.conf
./uninstall.sh --keep-config --yes
```
Kept: programs you pointed to with `--<tool>-path`, a BLAST database from `--with-nt` (delete that folder yourself), your result folders and the package folder itself (`rm -rf` it as the last step). `install.sh` records what it did in `tools/.ONTrEase_install`.

## Kits: multiplexed or not
`--kit NAME` (or `KIT_NAME` in the config) is required for `basecalling` and `cleanreads`. ONTrEase knows the common kits: barcoded (`NBD`, `RBK`, `RAB`, `16S`, `PCB`, `MAB`, `PBK`, `PBC`, `LWB`, `RLB`, `RPB`, `BCS` in the name) and non-barcoded (`LSK`, `RAD`, `ULK`, `DCS`, `PCS`, `RNA`, `APK`, `LRK`, `CS9`). For any other kit it **asks whether it is barcoded**; in a non-interactive run pass `--multiplexed yes|no`. A kit name written after another option (`--kit SQK-NBD114-24 SQK-LSK114`) or without `--kit` gets a hint.

## Input shapes for `cleanreads`
| input | what is cleaned |
|---|---|
| one `.bam` / `.fastq` / `.fq` (`.gz` ok) | that file, one sample |
| folder with read files | all files of the folder = one sample (e.g. `barcode01/`); loose files in `-i` itself: one sample per file (`--pool`: one sample) |
| folder with sub-folders (any depth) | one analysis per folder, see "Nested input folders" (`--flat`: one sample per folder in one run) |

`unclassified*`, `*_fail`, `*_skip` and hidden names are skipped. Directly after `basecalling`, each barcode is cleaned on its own (unclassified is never part of it). A label containing `barcodeNN` gives the FASTA name `BCNN`.

## Output layout
```
OUTDIR/
  01_basecalling/  duplex/<barcodeNN|NAME>.duplex.bam   counts/duplex_counts.tsv
  02_cleanreads/   fastq/*.clean.fastq   fasta/BCnn.fasta (all clean reads)   cleanreads_report.tsv/.html   sample_map.tsv   skipped_samples.txt
  03_TrEase/       <sample>/ (alignment, trees/)   TrEase_summary.tsv
  logs/            run_info.tsv   software_versions.tsv   <module>.log
  read_statistics.tsv   ONTrEase_report.html   report_tables/   report_plots/
  (nested input:)  <unit path>/ with the same layout for every unit,   unit_map.tsv   combined_read_statistics.tsv   combined_report.html
```

## Resume
Finished work is skipped on rerun (duplex BAMs, cleaned samples, complete BLAST XML, finished tree analyses); a workflow skips completed modules (`.done_<module>`); with nested folders only the unfinished units are run. `--force` redoes everything; `--dry-run` shows the plan.

## If dorado duplex crashes (segmentation fault)
`basecalling` writes dorado's own messages for every barcode to `01_basecalling/logs/dorado_duplex_<barcode>.log` and reports the exit code (139 = segmentation fault, 137 = killed, often out of memory). A crash is retried once with `DORADO_DUPLEX_RETRY_EXTRA` (default `--batchsize 64`; set it empty for no retry). A barcode that still fails does not stop the others: they are finished, the failed barcode is named, its pod5 subset and the demux BAMs are kept, and the run ends with an error. Rerun the same command to finish only the failed barcode.

## Important notes
* Removal of duplex-parent simplex reads needs the `dx` tag, which BAM carries. FASTQ input without `dx` in the headers cannot be filtered this way (a warning is printed).
* Config search order: `-c FILE`, `$ONTANALYZER_CONFIG`, `./ONTrEase.conf`, `~/.config/ONTrEase/ONTrEase.conf`, `<bundle>/config/ONTrEase.conf`. Any setting: `--set KEY=VALUE`; `config/ONTrEase.conf.example` lists them all.

## Tests
```bash
bash tests/run_tests.sh          # modules, workflows, resume, kits, dorado crashes, tool paths
bash tests/test_features.sh      # nested folders, --flat/--pool, read statistics, reports, option forms, module names
bash tests/test_help.sh          # --help pages: every part lists its options, and only those
bash tests/test_manual.sh        # every ONTrEase command in the tutorials of docs/ONTrEase_Manual.md is accepted (--dry-run)
bash tests/test_makesyntax.sh     # MakeSyntax: sentences -> commands, questions, --verify through the real parser, --teach
bash tests/test_package.sh       # only this package's modules and options exist; links to the other packages
bash tests/test_installer.sh     # install.sh with a stand-in conda
bash tests/test_uninstall.sh     # install.sh + uninstall.sh
```
No GPU, network or real tools needed.

## Changes
**1.0.3** — new command `ONTrEase MakeSyntax "sentence"`: writes the complete command line(s) from a sentence and asks for what is missing (offline, nothing is run; `--answer`, `--no-ask`, `--verify`, `--save`, `--teach`). The version number follows ONTanalyzer. No change of analysis behaviour.
**1.0.3** — brought up to the version of the ONTanalyzer family (same code as the TrEase part of ONTanalyzer 1.0.3). New compared with 1.0.0: a short `--help` page for every module and workflow (`--help-all` and Part 3 of the manual hold the long text) and a manual with tutorials (`docs/ONTrEase_Manual.md`).
**1.0.0** — first public release.
