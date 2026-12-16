# ONTrEase

Nanopore **pod5 → duplex reads → clean reads → phylogenetic placement of individual reads**: for every read the best BLAST hit is found, read and hit are aligned, and a tree is built (FastME by default, RAxML-NG and MrBayes optional, with the support values of all methods on one tree) — three modules (`basecalling`, `cleanreads`, `TrEase`). Each module runs on its own, or all three are chained in one command. Nested input folders are analysed folder by folder; a read-statistics table and an HTML report are written for every run.

Repository: <https://github.com/ONT-sequence-analyses/ONTrEase> · **Version 1.0.0**

```bash
git clone https://github.com/ONT-sequence-analyses/ONTrEase.git && cd ONTrEase
./install.sh --install-miniforge --link-bin ~/.local/bin          # installs every program listed below
ONTrEase basecalling-cleanreads-TrEase -i /path/to/pod5 -o /path/to/results --kit SQK-NBD114-24 --blast-db /path/to/nt
./uninstall.sh                                                    # removes it all again
```

## Which package do you need? ONTrEase and its sister packages

**ONTrEase is a stand-alone package for one analysis: placement of individual reads on a phylogenetic tree (best BLAST hit → alignment → FastME / RAxML-NG / MrBayes).** It is the same pipeline as the ONTanalyzer workflow `basecalling-cleanreads-TrEase` — same code, same options, same results — but it installs only the programs this analysis needs.

| package | = ONTrEase workflow | what it does | repository |
|---|---|---|---|
| **ONTrEase** | `basecalling-cleanreads-TrEase` | pod5 → clean reads → best BLAST hit per read → alignment → trees (placement of individual reads) | <https://github.com/ONT-sequence-analyses/ONTrEase> |

## Software needed (all of it is installed by `./install.sh`, or you point to your own copy)
| program | needed by | `install.sh` installs it from | use your own copy |
|---|---|---|---|
| **Dorado** (2.1.1) — `dorado` | basecalling, cleanreads | ONT download site → `tools/dorado-…/` | `--dorado-path FILE` · `DORADO_BIN` |
| **pod5** — `pod5` | basecalling (barcoded kits) | pip → conda env | `--pod5-path FILE` · `POD5_BIN` |
| **samtools** ≥ 1.17 | basecalling, cleanreads | conda; else built from source (`tools/samtools-…/`) | `--samtools-path FILE` · `SAMTOOLS_BIN` |
| **Porechop** 0.2.4 — `porechop` | cleanreads | GitHub source, built → `tools/Porechop-…/` | `--porechop-path FILE` · `PORECHOP_BIN` |
| **NanoFilt** | cleanreads | conda; else pip | `--nanofilt-path FILE` · `NANOFILT_BIN` |
| **BLAST+** ≥ 2.14 — `blastn`, `blastdbcmd`, `update_blastdb.pl` | TrEase | conda; else NCBI binaries (`tools/ncbi-blast-…/`) | `--blast-path FILE-or-DIR` · `BLASTN_BIN`, `BLASTDBCMD_BIN`, `UPDATE_BLASTDB_BIN` |
| **MAFFT** — `mafft` | TrEase | conda; else source build (`tools/mafft-…/`) | `--mafft-path FILE` · `MAFFT_BIN` |
| **FastME** — `fastme` | TrEase (default tree) | conda; else source build (best effort) | `--fastme-path FILE` · `FASTME_BIN` |
| **RAxML-NG** — `raxml-ng` | TrEase (`--tree raxml-ng`) | conda; else release binary (`tools/raxml-ng-…/`) | `--raxml-ng-path FILE` · `RAXMLNG_BIN` |
| **MrBayes** — `mb` | TrEase (`--tree mrbayes`) | conda; else source build (`tools/mrbayes-…/`) | `--mrbayes-path FILE` · `MRBAYES_BIN` |
| **CD-HIT** — `cd-hit-est` | TrEase | conda; else GitHub source, built (`tools/cd-hit-…/`) | `--cdhit-path FILE` · `CDHIT_BIN` |
| **Python** ≥ 3.8 + **matplotlib** | reports, tree pictures, helper scripts | conda env (`tools/env`) | any `python3` with matplotlib in PATH |
| **perl** with threads | cleanreads (read selection) | not installed — comes with Linux | — |
| **BLAST database** (e.g. NCBI NT) | TrEase | only with `--with-nt DIR` (> 300 GB) | `--blast-db` · `BLAST_DB` |
| **NVIDIA GPU + driver** | basecalling | not installable by a user | — |

For every program the rule is the same: a path you give (`--<tool>-path`, or `<TOOL>_BIN=` in the config) is used and nothing is installed for it; otherwise `install.sh` installs it and writes the path it used into `config/ONTrEase.conf`. A path in the config always beats the same program found in `PATH`. `ONTrEase check` lists what is found and where. NCBI RefSeq organelle genomes (`--organelle-taxon`) are fetched from NCBI Entrez at run time (internet needed for that step only).

## Modules

| module | input → output | what it does |
|---|---|---|
| `basecalling` | pod5 folder (nested folders ok) → `01_basecalling/duplex/*.duplex.bam`, `counts/duplex_counts.tsv` | **Multiplexing kit:** `dorado basecaller --kit-name` → `dorado demux --no-classify` → per barcode: read IDs → `pod5 subset` → `dorado duplex`. **Other kits:** `dorado duplex` on the whole run. Then a table of how many duplex reads were made. Simplex calls, demux BAMs and pod5 subsets are deleted at the end (`--keep-intermediate` keeps them). |
| `cleanreads` | duplex BAM/FASTQ → `02_cleanreads/` | remove simplex reads that contributed to duplex reads (`dx:i:-1`) → trim adapters/barcodes (multiplexed: `dorado demux --kit-name` again per barcode; otherwise `dorado trim --sequencing-kit --no-trim-primers`; primers are never trimmed) → porechop → min. average Q (`--min-q`, 20) → min. length (`--min-len`, 1000) → GC → rename reads → FASTQ + FASTA + a table of reads, bases, mean length, N50 and mean/median Q left after each step |
| `TrEase` | FASTA/FASTQ → `03_TrEase/<sample>/` | best BLAST hit of every read → hit region cut out (+5 % flanks, reverse-complemented when on the minus strand) → reads + hit sequences → redundancy removed → MAFFT → MSA cleaning → **trees: FastME (default), RAxML-NG, MrBayes — one or several** → picture(s); with several methods the support values of all trees are written onto the first tree (see below). **All reads are used by default**; `--bestQ-percent`, `--longest-percent` or `--random-percent` choose a subset |

## Workflows

| workflow | starts from | |
|---|---|---|
| `basecalling-cleanreads-TrEase` (also `all`, or the package name `ontrease`) | pod5 folder — one alignment + tree set per barcode | the whole pipeline |
| `basecalling-cleanreads` | pod5 folder — stops after the clean reads | = **ONT2cleanDuplex** |

Other chains: run the modules one after the other with the same `-o` (a module without `-i` reads the previous module's output). `ONTrEase <workflow> -i INPUT -o OUTDIR ...` — `-i` is the input of the **first** module. `ONTrEase workflows` lists them; `ONTrEase check [module|workflow]` verifies the tools.

## Nested input folders (`--flat`, `--pool`)
A **unit** is any folder, at any depth, that directly holds the input files of the first module (`.pod5`; BAM/FASTQ; FASTA/FASTQ; `*.xml`).

* **Every unit is analysed on its own** and its results go to `OUTDIR/<path below -i>/` — so `-i project` with `project/run1/pod5` and `project/run2/sub/pod5` gives `OUTDIR/run1/…` and `OUTDIR/run2/sub/…`. Every result folder holds `input_path.txt` (where the data came from); `OUTDIR/unit_map.tsv` lists result folder, input folder, number of input files, run name and status; `combined_read_statistics.tsv` and `combined_report.html` cover all units. A `barcodeNN` folder is one sample.
* Folders called `*_fail`, `*_skip`, hidden folders (and `unclassified*` for reads) are skipped; `--include-fail-skip` includes `*_fail` / `*_skip`.
* A failing unit does **not** stop the others; the exit status is 1 if any unit failed, and the same command resumes where it stopped. A single folder (even deep below `-i`) gives flat output in `OUTDIR` as usual. The folders ONTrEase itself made in an earlier run (`01_basecalling/duplex`, `02_cleanreads/fastq`, …) are not repeated in the new paths, so the output of an earlier run can be used as `-i`.
* `-n NAME` is the run name; with nested folders each unit is called `NAME_<path with _>`.
* **`--flat`** (from `cleanreads` on; **not** for `basecalling`) = no splitting: ONE run, the old behaviour — a folder with sub-folders = one sample per sub-folder , all results together in `OUTDIR`.
* **`--pool`** merges the reads into ONE sample; **`--flat --pool`** merges the reads of all folders into one sample (one assembly, one tree analysis, …).

## Read statistics (error-probability quality)
The quality of a read is the **error-probability based** one: `Q = −10·log10( mean( 10^(−q/10) ) )` over the bases of the read; an arithmetic mean of Phred values is never used (a read with Q10 and Q20 bases is Q 12.6, not 15). The mean Q of a set of reads is calculated the same way over the reads (so poor reads weigh in, as they should). `cleanreads` filters with NanoFilt, whose `-q` check is also error-probability based — `ONTrEase check cleanreads` verifies this on your installed NanoFilt with a two-read test.

For every unit a **read-statistics funnel** is written (`read_statistics.tsv`): reads, bases, mean read length, N50, mean and median read Q after every step of every module that ran (all reads of the barcode → duplex reads → cleanreads steps → reads sent to BLAST → reads with a BLAST hit → reads assigned to a taxon; GENOMise: input → after Bacteria/Archaea removal → after organelle removal → reads used for the assembly). Nested runs add `combined_read_statistics.tsv`.

## Report
At the end of every run (and with `ONTrEase report -o OUTDIR` for a finished one; `--no-report` switches it off) a **detailed report** is written: `ONTrEase_report.html` (one self-contained file with the plots embedded) plus `report_tables/*.tsv` and `report_plots/*.png`. Sections depend on the modules that ran:

* run summary: command line, version, input/output paths, the **settings that differ from the defaults**, date, host, threads
* read statistics (the funnel above, with plots)
* basecalling: reads, duplex/simplex counts per barcode
* cleanreads: reads and bases after each step, histograms of read length and quality
* TrEase: sequences used and dropped, alignment, which trees were built, the tree pictures, MrBayes convergence
* **software used for which part of the analysis, with versions** (`logs/software_versions.tsv`)
* paths of all result files

Nested runs get one report per unit plus `combined_report.html` with links.

## TrEase in detail
`ONTrEase TrEase -i reads.fasta -o OUT --blast-db /db/nt` (a folder of FASTA/FASTQ files gives one analysis per file; nested folders see above; after `cleanreads` no `-i` is needed). Per sample, in `OUT/03_TrEase/<sample>/`:

| file | content |
|---|---|
| `blast_hits.tsv`, `best_hits.tsv` | blastn table (`-max_hsps 1`); best hit per read = highest bitscore, with the region to extract |
| `hits_table.tsv` | per read: subject, title, strand, query/subject positions, bitscore, extracted range and length, name of the hit sequence (`no_hit` / `fetch_failed` are listed too) |
| `intermediate_dataset.fasta` | **all reads (`Q_…`) + all extracted hit sequences (`H_<accession>_<from>-<to>_<fwd|rev>`)**; `rev` = was reverse-complemented to match its read |
| `nonredundant.fasta`, `dedup_clusters.tsv` | identical, contained and reverse-complement copies removed; the table says what went into which representative |
| `aligned.fasta`, `reversed_by_mafft.txt` | MAFFT (`--auto --adjustdirection`) alignment; reads that MAFFT flipped are listed |
| `aligned_clean.fasta`, `cleaning_report.tsv`, `dropped_sequences.tsv` | the MSA after cleaning (below); **the trees are built from this** |
| `aligned.phy`, `phylip_names.tsv` | what the tree programs read: PHYLIP with short names (`s000001` …) and the short → original name table |
| `trees/<method>/` | `tree.nwk`, `tree.png`, `tree.svg` and `raw/` (the programs' own files) for `fastme`, `raxml-ng`, `mrbayes` (+ `convergence.tsv`) — **as the programs produced them** |
| `trees/merged_support/` | only with more than one method: `tree_merged_support.nwk/.png/.svg` and `merged_support.tsv` |
| `tree.nwk`, `tree.png`, `tree.svg` | copy of the tree of the first method that worked |

The region rule: the unaligned ends of the query are projected onto the subject, then `--flank-percent` (default 5) of the query length is added on each side, clipped to the subject. A tree needs at least 4 distinct sequences; with thousands of reads the alignment and trees get slow — use `--longest-percent` /`--bestQ-percent` /`--random-percent`.

### MSA cleaning
1. **Crop:** the reference is the **first query sequence**; all columns left of its first and right of its last nucleotide are removed from every sequence.
2. **Remove gappy sequences:** every sequence with **more than 80 %** gaps in the cropped MSA is dropped (`--max-gap-percent N`; the reference is never dropped).
3. Reported in the log, `cleaning_report.tsv` and `TrEase_summary.tsv`; `aligned.fasta` stays the full MAFFT alignment.

### Tree methods (`--tree fastme,raxml-ng,mrbayes`)
`--tree` takes one or more methods; **the order is the priority**, the first gives the topology of the merged-support tree. Default `fastme`.

| method | default settings |
|---|---|
| **FastME** | TN93 (`-dT`; `--fastme-model`), **1000 bootstrap replicates** (`--bootstrap`), shown as percent; branch lengths ≤ 0 become 0.000001 |
| **RAxML-NG** | `--all`: ML search + **1000 bootstrap** replicates, model **GTR+I+G** (`--raxml-model`); retried with one thread when it rejects the thread count |
| **MrBayes** | **GTR** (`nst=6`, `rates=equal`), **5 000 000 generations** (`--mrbayes-ngen`), **30 % burn-in** (`--mrbayes-burnin`; `0.30` or `30`), 2 runs × 4 chains, sampling every 1000 generations. The average standard deviation of split frequencies (ASDSF) is written to `convergence.tsv`; **above 0.01 a warning** says the runs have not converged. |

A method that fails is reported and skipped; the others go on (if the first fails, the topology comes from the next one). If **no** method gives a tree, the run ends with an error.

**Merged support values** (more than one method; on by default, `--no-merge-support` switches them off): onto the topology (and branch lengths) of the **first** tree, the support of the same clade in every method is written in the order of the options, all as **percentages with three digits**, separated by `/` — with `--tree fastme,raxml-ng,mrbayes`: `100/087/034`, `045/XXX/---`. `XXX` = this clade is not in that method's tree, `---` = the clade is there but has no value. MrBayes posterior probabilities are multiplied by 100. Clades are compared as unrooted splits on the taxa the trees share. The original trees are not changed. `merged_support.tsv` lists every clade with its taxa and each method's value; `tree_merged_support.png` has a legend.

## Databases: where to download them and how ONTrEase finds them

ONTrEase installs programs, **not** databases (they are very large). You download them once, and then tell ONTrEase the path — either with an option on every run or once in `config/ONTrEase.conf` (a copy of `config/ONTrEase.conf.example`). `ONTrEase check` tells you whether the databases are found and usable.

### BLAST database (for `TrEase`) — NCBI NT

* **Where from:** the pre-formatted databases are on the NCBI FTP site, <https://ftp.ncbi.nlm.nih.gov/blast/db/>. The download tool `update_blastdb.pl` is part of BLAST+, which `install.sh` installs (it is in `tools/` or in the conda environment).
* **Download** into a folder of your choice (NT is > 300 GB; the download is resumable by running the same command again):
  ```bash
  mkdir -p /data/blastdb && cd /data/blastdb
  update_blastdb.pl --decompress nt          # the full NT.   Smaller alternative: core_nt (NT without most eukaryotic chromosomes)
  update_blastdb.pl --decompress taxdb       # optional: scientific names for BLAST tools
  ```
  or let the installer do it: `./install.sh --with-nt /data/blastdb`. The folder then holds many files `nt.000.nhr`, `nt.000.nin`, … (or `nt.00.*` in older numbering) plus `nt.nal`/`nt.nin` etc. Nothing has to be merged or renamed — BLAST uses the volumes together.
* **Tell ONTrEase where it is:** give the path **with the database name but without any extension** — `/data/blastdb/nt` (not the folder alone, not `nt.000.nhr`):
  ```bash
  ONTrEase TrEase -i reads/ -o out --blast-db /data/blastdb/nt          # per run
  ```
  or once in the config: `BLAST_DB=/data/blastdb/nt`. `ONTrEase check TrEase` runs `blastdbcmd -info` on it.
* `core_nt` works the same way (`--blast-db /data/blastdb/core_nt`). Your own database made with `makeblastdb -parse_seqids -taxid_map …` also works if it carries TaxIDs.

## Requirements
* Linux x86_64, no root. **NVIDIA GPU + driver** for `basecalling`; the other modules need none.
* perl with threads (normal on Debian/Ubuntu/RHEL); conda/mamba is used when present (`--install-miniforge` sets it up), without conda the tools are built directly and `make` + `g++` are needed
* Internet during install and for Dorado's first model download
* A local BLAST database (e.g. NCBI NT; see "Databases"). Trees need at least 4 distinct sequences per sample.

## Install
```bash
tar xzf ONTrEase-1.0.0.tar.gz && cd ONTrEase      # or: git clone https://github.com/ONT-sequence-analyses/ONTrEase.git
./install.sh --install-miniforge --link-bin ~/.local/bin
```
For **every** program in the table at the top, `install.sh` first uses the executable you name (`--<tool>-path`; nothing is downloaded for it); everything else is installed: one conda environment in `tools/env` (python, matplotlib and every conda tool you did not give a path for), Dorado and Porechop in `tools/`. The path that ends up being used for each program is written to `config/ONTrEase.conf` (`SAMTOOLS_BIN=…`), so nothing has to be added to `PATH`.
```bash
./install.sh --install-miniforge                                   # install everything
./install.sh --mafft-path /opt/mafft/bin/mafft --blast-path /opt/ncbi-blast/bin --skip-tool mrbayes   # use these two, no MrBayes
./install.sh --skip-env --dorado-path /opt/dorado/bin/dorado       # no conda: PATH tools are used, the rest is built into tools/
./install.sh --with-nt /data/blastdb                               # also download the NCBI NT database (very large)
./install.sh --dry-run                                             # show the plan, write nothing
```
The conda step uses the fast libmamba solver (mamba/micromamba, conda ≥ 23.10, or conda-libmamba-solver); with an older conda, `--install-miniforge` makes the installer use a private Miniforge in `tools/` instead. Options: `--prefix`, `--env-name NAME` (named conda env `NAME`), `--skip-env`, `--link-bin DIR`, `--skip-tool NAME`; `./install.sh --help` lists all. Then edit `config/ONTrEase.conf` if you want other defaults and run `ONTrEase check`.

## Uninstall
```bash
./uninstall.sh --dry-run     # list what would be removed
./uninstall.sh               # asks, then removes tools/ (what install.sh created), the named conda envs, the --link-bin link and config/ONTrEase.conf
./uninstall.sh --keep-config --yes
```
Kept: programs you pointed to with `--<tool>-path`, BLAST databases (also one made with `--with-nt`), your result folders and the package folder itself (`rm -rf` it as the last step). `install.sh` records what it did in `tools/.ONTrEase_install`.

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
  03_TrEase/       <sample>/ (see above)   TrEase_summary.tsv
  logs/            run_info.tsv   software_versions.tsv   <module>.log
  read_statistics.tsv   ONTrEase_report.html   report_tables/   report_plots/
  (nested input:)  <unit path>/ with the same layout for every unit,   unit_map.tsv   combined_read_statistics.tsv   combined_report.html
```

## Resume
Finished work is skipped on rerun (duplex BAMs, cleaned samples, finished trees); a workflow skips completed modules (`.done_<module>`); with nested folders only the unfinished units are run. `--force` redoes everything; `--dry-run` shows the plan.

## If dorado duplex crashes (segmentation fault)
`basecalling` writes dorado's own messages for every barcode to `01_basecalling/logs/dorado_duplex_<barcode>.log` and reports the exit code (139 = segmentation fault, 137 = killed, often out of memory). A crash is retried once with `DORADO_DUPLEX_RETRY_EXTRA` (default `--batchsize 64`; set it empty for no retry). A barcode that still fails does not stop the others: they are finished, the failed barcode is named, its pod5 subset and the demux BAMs are kept, and the run ends with an error. Rerun the same command after fixing the cause: finished barcodes are skipped. `DORADO_DUPLEX_EXTRA` (e.g. `--device cuda:0`) adds options to `dorado duplex` only.

## Important notes
* **Which reads are used (TrEase):** **all** reads by default. You can choose ONE subset: `--bestQ-percent N` (best N % by error-probability quality, FASTQ only), `--longest-percent N` or `--random-percent N` (seed `--seed`, default 1); two subsets together are refused. Trees of thousands of reads get slow — a subset is the way to keep them manageable.
* Removal of duplex-parent simplex reads needs the `dx` tag, which BAM carries. FASTQ input without `dx` in the headers cannot be filtered this way (a warning is printed).
* Dorado's exact trimming of barcodes/adapters in duplex reads is not documented in detail; check a small real run.
* Config search order: `-c FILE`, `$ONTANALYZER_CONFIG`, `./ONTrEase.conf`, `~/.config/ONTrEase/ONTrEase.conf`, `<bundle>/config/ONTrEase.conf`. Any setting: `--set KEY=VALUE`; `config/ONTrEase.conf.example` lists them all.
`.gitignore` leaves out `tools/` (installed programs) and `config/ONTrEase.conf` (your paths).
