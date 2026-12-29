# ONTrEase — Manual

**Version 1.0.3** · nanopore **pod5 → duplex reads → clean reads → individual reads placed on phylogenetic trees**

This manual has three parts.

* **Part 1 — Tutorials.** Step-by-step recipes for the analyses you can do with the package. Every command in it is a command that `ONTrEase` accepts (they are checked with `--dry-run` for every release).
* **Part 2 — Reference.** Modules and workflows, input and output layout, databases, every setting of the config file.
* **Part 3 — Complete option reference.** The full, detailed text of every help page. The built-in `--help` pages are short; whatever they leave out is here.

In all examples `reads.fasta`, `pod5/`, `/db/nt` … are placeholders for your own files or folders.

ONTrEase is one of several stand-alone packages of the same family (all at <https://github.com/ONT-sequence-analyses>); the multi-purpose package ONTanalyzer contains all of them.

---

# Part 1 — Tutorials

## Contents
1. First steps: check the installation
2. The whole pipeline: choose a workflow
3. Several runs or sub-folders in one command
4. Running the modules one after the other
5. Clean reads from duplex BAMs you already have
6. Placing reads on a tree: `TrEase`
7. TrEase: tree methods, support values, alignment cleaning
8. Getting a BLAST database
9. Config file, `--set`, resume, `--force`, `--dry-run`
10. Reading the results and rebuilding the report
11. When something goes wrong
12. Writing the command from a sentence: `MakeSyntax`

---

## 1. First steps: check the installation

```bash
ONTrEase --help                # what the program does and which options exist
ONTrEase check                 # verify every program and the GPU and the databases
ONTrEase check TrEase --blast-db /db/nt     # what the TrEase module needs, incl. the BLAST database
```

`check` lists every program with its path and version and says what is missing. Fix the missing ones with `./install.sh` (see the README), or give a path: `./install.sh --samtools-path /opt/samtools/bin/samtools`.

Every module and every workflow has its own short help page: `ONTrEase basecalling --help`, `ONTrEase TrEase --help`, `ONTrEase basecalling-cleanreads-TrEase --help`. `ONTrEase --help-all` prints all of them, and Part 3 of this manual has the same pages with every option explained in full.

Nothing is run by `check` except version queries. To see what a real command *would* do without running it, add `--dry-run` to it (tutorial 9).

---

## 2. The whole pipeline: choose a workflow

A workflow chains modules; `-i` is the input of the **first** one. This package has two workflows:

| you want | workflow | result |
|---|---|---|
| individual reads placed on trees | `basecalling-cleanreads-TrEase` (alias `all`, or just `ONTrEase`) | `03_TrEase/<barcode>/trees/…` |
| only clean reads | `basecalling-cleanreads` (= the stand-alone package ONT2cleanDuplex) | `02_cleanreads/fastq/*.clean.fastq` |

```bash
# multiplexed run (barcoded kit): the reads of every barcode placed on trees
ONTrEase basecalling-cleanreads-TrEase -i pod5 -o results/run1 --kit SQK-NBD114-24 --blast-db /db/nt --tree fastme,raxml-ng

# one sample, no barcodes (ligation kit), a random 10 % of the reads:
ONTrEase basecalling-cleanreads-TrEase -i pod5 -o results/sample1 --kit SQK-LSK114 --blast-db /db/nt --random-percent 10

# only the clean reads:
ONTrEase basecalling-cleanreads -i pod5 -o results/run1 --kit SQK-NBD114-24
```

What happens, per barcode:

1. **basecalling** — `dorado basecaller --kit-name`, `dorado demux`, a pod5 subset per barcode, `dorado duplex`. Result: `01_basecalling/duplex/barcode01.duplex.bam`, … and a table of duplex read counts. With a kit without barcodes, `dorado duplex` runs once on the whole run.
2. **cleanreads** — simplex reads that went into a duplex read are removed, adapters and barcodes trimmed (primers never), porechop, then a filter on read quality (`--min-q`, default 20), length (`--min-len`, default 1000) and GC. Result: `02_cleanreads/fastq/*.clean.fastq` and the same reads as FASTA in `02_cleanreads/fasta/`.
3. **TrEase** — the best BLAST hit of every read, an alignment of reads and hits, trees; see tutorials 6 and 7.

At the end an HTML report is written: `results/run1/ONTrEase_report.html`.

**Notes**

* `--kit` is required for `basecalling` and `cleanreads`; it decides whether the run is barcoded. A kit that is not in the built-in list makes ONTrEase ask, or you say it yourself: `--multiplexed yes`.
* A faster, less accurate basecalling model: `--model hac` (default `sup`).
* `TrEase` uses **all reads** by default. With thousands of reads the alignment and the trees get slow: `--random-percent`, `--longest-percent` or `--bestQ-percent` (tutorial 6).
* The package name works as a workflow name: `ONTrEase -i pod5 -o out --kit … --blast-db …`.
* The command can be run again: finished steps are skipped (tutorial 9). Use `--dry-run` first on a new data set.

---

## 3. Several runs or sub-folders in one command

**Situation:** a project folder with several runs, each with its own `pod5` folder somewhere below.

```
project/
  run1/pod5/*.pod5
  run2/sub/pod5/*.pod5
```

```bash
ONTrEase basecalling-cleanreads-TrEase -i project -o results --kit SQK-NBD114-24 --blast-db /db/nt
```

Every folder (at any depth) that directly holds the input files of the first module (`.pod5` here) is analysed **on its own**. Results go to `results/run1/…` and `results/run2/sub/…`. Extra files:

| file | content |
|---|---|
| `results/unit_map.tsv` | result folder, input folder, number of input files, run name, status |
| `results/combined_read_statistics.tsv` | the read statistics of all folders in one table |
| `results/combined_report.html` | links to the report of every folder |
| `results/<unit>/input_path.txt` | where the data of this folder came from |

A failing folder does not stop the others. The exit status is 1 if any folder failed; run the same command again and only the unfinished folders are redone.

Folders called `*_fail`, `*_skip` and hidden folders are skipped. To include them: `--include-fail-skip`.

### `--flat` and `--pool` (from `cleanreads` on)

These do not exist for `basecalling` (every pod5 folder is always its own unit). From `cleanreads` on:

| option | meaning |
|---|---|
| *(none)* | every folder = its own analysis, own result folder |
| `--flat` | ONE run: a folder with sub-folders = one sample per sub-folder, all results together in the output folder |
| `--pool` | merge the reads of the files into ONE sample |
| `--flat --pool` | merge the reads of all folders into ONE sample |

```bash
# five sequencing files of the same sample, in folders lane1/ … lane5/, should give ONE sample:
ONTrEase cleanreads -i duplex_bams -o results --kit SQK-NBD114-24 --flat --pool
```


For `TrEase` as first module the same rules apply to folders of FASTA/FASTQ files; `--pool` exists for `cleanreads` only.

---

## 4. Running the modules one after the other

Every module can be run alone. A module without `-i` reads the output of the previous module in the same `-o`:

```bash
ONTrEase basecalling -i pod5 -o results/run1 --kit SQK-NBD114-24
ONTrEase cleanreads  -o results/run1 --kit SQK-NBD114-24
ONTrEase TrEase      -o results/run1 --blast-db /db/nt --random-percent 10      # the reads of every barcode on trees
```

The first two lines are the same thing as `ONTrEase basecalling-cleanreads -i pod5 -o results/run1 --kit SQK-NBD114-24`; the result of `basecalling` is `results/run1/01_basecalling/duplex/*.duplex.bam`, that of `cleanreads` is in `results/run1/02_cleanreads/`.

This is useful when you want to look at the duplex counts or the clean reads before you go on, or to change a setting between the steps. It is also how you run the tree analysis again with other settings: `TrEase` can be repeated with `--force` on the same `-o` without redoing the basecalling.

---

## 5. Clean reads from duplex BAMs you already have

**Situation:** the basecalling was done elsewhere; you have duplex BAM (or FASTQ) files.

```bash
ONTrEase cleanreads -i duplex_bams -o results/run1 --kit SQK-NBD114-24
ONTrEase TrEase -o results/run1 --blast-db /db/nt --random-percent 10        # then the trees, from the clean reads of the same -o
```

Input shapes: one BAM/FASTQ file = one sample; a folder of files = one sample per file; with `--pool` all files of a folder = one sample.

**Changing the filters**

```bash
ONTrEase cleanreads -i duplex_bams -o results/run1 --kit SQK-NBD114-24 --min-q 18 --min-len 500
ONTrEase cleanreads -i duplex_bams -o results/run1 --kit SQK-NBD114-24 --set USE_PORECHOP=0      # no porechop
ONTrEase cleanreads -i duplex_bams -o results/run1 --kit SQK-NBD114-24 --set MIN_GC=0.2 --set MAX_GC=0.8
```

The read quality is the error-probability based one: `Q = −10·log10(mean(10^(−q/10)))` over the bases of the read. A mean of Phred values is never used (a read with Q10 and Q20 bases is Q 12.6, not 15).

---

## 6. Placing reads on a tree: `TrEase`

**Situation:** you want to see where individual reads fall in a phylogeny — which known sequences they are closest to.

```bash
ONTrEase TrEase -i reads.fasta -o results --blast-db /db/nt
```

What happens, per sample (a folder of files gives one analysis per file):

1. `blastn` of the reads against `--blast-db`; the **best hit** of every read (highest bit score) is kept.
2. The hit region is cut out of the subject sequence — the unaligned ends of the read are projected onto the subject and `--flank-percent` (default 5 %) of the read length is added on each side; sequences on the minus strand are reverse-complemented.
3. Reads + hit sequences go into `intermediate_dataset.fasta` (reads `Q_…`, hits `H_<accession>_<from>-<to>_<fwd|rev>`).
4. Identical, contained and reverse-complement copies are removed (CD-HIT); the table `dedup_clusters.tsv` says what went into which representative.
5. MAFFT aligns (`--auto --adjustdirection`); the alignment is cleaned (tutorial 7).
6. The tree: **FastME** by default, with 1000 bootstrap replicates.

Result: `03_TrEase/<sample>/trees/fastme/tree.nwk` (+ `.png`, `.svg`), and a copy of the tree of the first method that worked in `03_TrEase/<sample>/tree.nwk/.png/.svg`. `hits_table.tsv` lists every read with its hit (`no_hit` and `fetch_failed` too).

**Which reads:** all reads by default. With thousands of reads the alignment and the trees get slow: use a subset.

```bash
ONTrEase TrEase -i reads.fasta -o results --blast-db /db/nt --random-percent 10
ONTrEase TrEase -i reads.fastq -o results --blast-db /db/nt --bestQ-percent 20
ONTrEase TrEase -i reads.fasta -o results --blast-db /db/nt --longest-percent 10 --blast-threads 16
```

A tree needs at least 4 distinct sequences.

---

## 7. TrEase: tree methods, support values, alignment cleaning

**Several methods in one run** — the first one gives the topology:

```bash
ONTrEase TrEase -i reads.fasta -o results --blast-db /db/nt --tree fastme,raxml-ng,mrbayes
```

| method | default settings | options |
|---|---|---|
| **FastME** | TN93, 1000 bootstrap replicates (shown as percent) | `--fastme-model T\|4\|K\|J\|p\|L`, `--bootstrap N` (0 = none) |
| **RAxML-NG** | `--all`: ML search + 1000 bootstrap replicates, model GTR+I+G | `--raxml-model M`, `--bootstrap N` |
| **MrBayes** | GTR (`nst=6`), 5 000 000 generations, 30 % burn-in, 2 runs × 4 chains, sampling every 1000 | `--mrbayes-ngen N`, `--mrbayes-burnin F` (`0.30` or `30`) |

```bash
ONTrEase TrEase -i reads.fasta -o results --blast-db /db/nt --tree raxml-ng --raxml-model GTR+G --bootstrap 500
ONTrEase TrEase -i reads.fasta -o results --blast-db /db/nt --tree mrbayes --mrbayes-ngen 1000000 --mrbayes-burnin 0.25
```

* The trees stay **as the programs wrote them** in `trees/<method>/` (`raw/` holds the programs' own files). MrBayes writes `convergence.tsv`; an average standard deviation of split frequencies above 0.01 gives a warning that the runs have not converged.
* A method that fails is reported and skipped; the others go on. If no method gives a tree the run ends with an error.
* **Merged support values:** with more than one method, the support of every clade in every method is written onto the topology of the first tree as percentages with three digits, separated by `/` — for `--tree fastme,raxml-ng,mrbayes`, `100/087/034`. `XXX` = the clade is not in that method's tree, `---` = the clade is there but has no value; MrBayes posterior probabilities are multiplied by 100. Files: `trees/merged_support/tree_merged_support.nwk/.png/.svg` and `merged_support.tsv`. Switch off with `--no-merge-support`.

**Alignment cleaning** (the trees are built from `aligned_clean.fasta`; `aligned.fasta` stays the full MAFFT alignment):

1. **Crop** — the reference is the **first query sequence**; every column left of its first and right of its last nucleotide is removed from all sequences.
2. **Remove gappy sequences** — a sequence with more than 80 % gaps in the cropped alignment is dropped (`--max-gap-percent N`; the reference is never dropped).
3. What was removed is in `cleaning_report.tsv`, `dropped_sequences.tsv` and `TrEase_summary.tsv`.

---

## 8. Getting a BLAST database

TrEase needs a local BLAST nucleotide database. NCBI `nt` is the usual choice (> 300 GB).

```bash
mkdir -p /data/blastdb && cd /data/blastdb
update_blastdb.pl --decompress nt          # the full nt (resumable: run the same command again)
update_blastdb.pl --decompress core_nt     # smaller alternative: nt without most eukaryotic chromosomes
```

`update_blastdb.pl` is part of BLAST+, which `install.sh` installs; or let the installer do it: `./install.sh --with-nt /data/blastdb`.

Tell ONTrEase where it is with the path **with the database name and without any extension** — `/data/blastdb/nt` (not the folder, not `nt.000.nhr`):

```bash
ONTrEase TrEase -i reads.fasta -o results --blast-db /data/blastdb/nt          # per run
```

or once in the config: `BLAST_DB=/data/blastdb/nt`. `ONTrEase check TrEase` runs `blastdbcmd -info` on it. Your own database made with `makeblastdb -parse_seqids -taxid_map …` also works if it carries TaxIDs.

---

## 9. Config file, `--set`, resume, `--force`, `--dry-run`

**Precedence:** built-in defaults < config file < command line.

The config file is looked for in this order: `-c FILE`, `./ONTrEase.conf`, `~/.config/ONTrEase/ONTrEase.conf`, `<package>/config/ONTrEase.conf` (written by `install.sh`). A commented example with every setting is `config/ONTrEase.conf.example`; it is a plain shell file (`KEY=value`, no spaces around `=`).

```bash
ONTrEase cleanreads -i duplex_bams -o out --kit SQK-NBD114-24 -c my_settings.conf
ONTrEase TrEase -i reads.fasta -o out --blast-db /db/nt --set PHY_FASTME_MODEL=K --set PHY_BOOTSTRAP=500
```

`--set KEY=VALUE` overrides any setting for this run only (one `--set` per setting). The list of keys: Part 2, section “Config keys”.

**Resume.** Finished work is skipped when you run the same command again: duplex BAMs, cleaned samples, finished BLAST searches. A workflow skips modules that are complete (`.done_<module>`). With nested folders only the unfinished folders are run.

**`--force`** redoes everything.

**`--dry-run`** prints the plan and every command, and changes nothing:

```bash
ONTrEase basecalling-cleanreads-TrEase -i pod5 -o results/run1 --kit SQK-NBD114-24 --blast-db /db/nt --dry-run
```

Use it to check a new command line, and to see exactly which tool is called with which options.

---

## 10. Reading the results and rebuilding the report

```
results/run1/
  01_basecalling/   duplex/<barcode>.duplex.bam    counts/duplex_counts.tsv
  02_cleanreads/    fastq/*.clean.fastq   fasta/BCnn.fasta   cleanreads_report.tsv/.html   sample_map.tsv   skipped_samples.txt
  03_TrEase/        <sample>/ (alignment, trees/)   TrEase_summary.tsv
  logs/             run_info.tsv   software_versions.tsv   <module>.log
  read_statistics.tsv   ONTrEase_report.html   report_tables/   report_plots/
```

Only the folders of the modules that ran exist. Where to look first:

| question | file |
|---|---|
| How many duplex reads per barcode? | `01_basecalling/counts/duplex_counts.tsv` |
| How many reads were lost in each cleaning step? | `02_cleanreads/cleanreads_report.tsv`, or `read_statistics.tsv` |
| Which barcode became which sample? | `02_cleanreads/sample_map.tsv` |
| Which sequences are the reads closest to? | `03_TrEase/<sample>/hits_table.tsv`, the trees in `trees/` |
| Which software and version did what? | `logs/software_versions.tsv` (also in the report) |
| What exactly was the command line? | the report, section “run summary”, and `logs/run_info.tsv` |

The report `ONTrEase_report.html` is one self-contained file with the plots embedded. To rebuild it for a finished run (for example after you edited a table):

```bash
ONTrEase report -o results/run1
```

`--no-report` on a run switches the automatic report off.

---

## 11. When something goes wrong

| symptom | what to do |
|---|---|
| a tool is not found | `ONTrEase check`; then `./install.sh` or `./install.sh --<tool>-path /path/to/tool`; a path in `config/ONTrEase.conf` beats the same tool in `PATH` |
| `dorado duplex` crashes (exit 139 = segmentation fault, 137 = killed, often out of memory) | the log is `01_basecalling/logs/dorado_duplex_<barcode>.log`. A crash is retried once with `--batchsize 64`. Set `DORADO_DUPLEX_RETRY_EXTRA` to change that, or `DORADO_DUPLEX_EXTRA="--device cuda:0"` to choose a GPU |
| the run stopped half way | run the same command again; finished work is skipped |
| a folder failed in a nested run | see its status in `unit_map.tsv` and its log; the other folders are complete; fix and rerun |
| TrEase: “not enough sequences” | a tree needs at least 4 distinct sequences; look at `hits_table.tsv` (`no_hit`, `fetch_failed`) and `dropped_sequences.tsv` |
| TrEase is very slow | too many reads: `--random-percent 10`, `--longest-percent` or `--bestQ-percent`; a MrBayes run with the default 5 000 000 generations is long: `--mrbayes-ngen 1000000` |
| the report is missing | the run was started with `--no-report`, or it failed before the end: `ONTrEase report -o OUTDIR` |

## 12. Writing the command from a sentence: `MakeSyntax`

`ONTrEase MakeSyntax "…"` turns a sentence into the complete command line (or the few command lines) that do what you describe. It **prints commands only; it
never runs anything**, and it works **offline** — there is no AI service behind it: it looks for the words people use for the options (typos are tolerated,
`organnel` is understood), reads numbers (`2000`, `2 kb`, `q10`, `10q`, `>= 10`, `10 percent`, `32 threads`) and then checks what every command needs.
**What is missing is asked for**, one question at a time, instead of printing an incomplete command. If you run it in a script (or add `--no-ask`), the open
questions are printed together with the `--answer` options that answer them, and the exit status is 2.
ONTrEase contains only some of the modules of the family. A sentence that needs a module this package does not have is answered with the question "Continue with the rest? (yes / no)"; with *yes* the commands of the modules it has are printed, with *no* nothing is printed and the message says which package has the module (ONTanalyzer has all of them).


Example — the sentence says nothing about the organism's genus, the kit, the paths or the BLAST database:

```bash
ONTrEase MakeSyntax "make a phylogenetic tree with fastme and raxml from /data/reads.fasta, 10 percent random reads" --no-ask
```
```text
I understood:
  goal                     trees   ("tree")
  input                    /data/reads.fasta
  input kind               fasta   ("/data/reads.fasta")
  tree methods             fastme, raxml-ng
  reads blasted            random 10 %   ("10 percent")

I need 2 more answer(s) before I can give you a complete command:
 1. Where is the BLAST database (e.g. /db/nt)?  (needed to find the taxa)
 2. Name of the output folder?

Rerun with the answers, e.g.:
  ONTrEase MakeSyntax 'make a phylogenetic tree with fastme and raxml from /data/reads.fasta, 10 percent random reads' --answer blast_db=<...> --answer outdir=<...>
(or run it in a terminal without --no-ask: it then asks the questions one by one)
```

Give the answers in advance (or answer the questions in the terminal when you do not use `--no-ask`):

```bash
ONTrEase MakeSyntax "make a phylogenetic tree with fastme and raxml from /data/reads.fasta, 10 percent random reads" \
    --answer blast_db=/db/nt \
    --answer outdir=trees_run7
```
```text
I understood:
  goal                     trees   ("tree")
  input                    /data/reads.fasta
  input kind               fasta   ("/data/reads.fasta")
  tree methods             fastme, raxml-ng
  reads blasted            random 10 %   ("10 percent")

Run this command:

  ONTrEase TrEase -i /data/reads.fasta -o trees_run7 --blast-db /db/nt --random-percent 10 \
        --tree fastme,raxml-ng

What the options do:
  --blast-db /db/nt                  BLAST database /db/nt
  --random-percent 10                blast a random 10 % of the reads
  --tree fastme,raxml-ng             tree method(s): fastme,raxml-ng

Before running: 'ONTrEase check <module>' tests that the needed programs are installed (ONTrEase check TrEase); add --dry-run to any command to see the plan first.
```

Things to know

* Every command is built only from the options of **this** package; words it does not use are listed under "Words not used", so nothing is silently ignored.
* When no single workflow of the package covers everything the sentence asks for, the output is **several commands for the same output folder**, run one
  after the other; the later ones have no `-i` and take the result of the earlier one.
* `--verify` runs every printed command with `--dry-run` through the real program (needs the programs of the package, nothing is analysed) and stops with status 4
  if one of them is not accepted. `--save FILE` also writes the commands to a shell script. `--quiet` prints only the commands.
* Taught phrases: when it does not know a word you use, `--teach "PHRASE" --means "WHAT"` remembers it for you (`--means` is a list of options of this package, e.g.
  `"--contam-taxa Bacteria"`, or `concept:NAME`); `--phrasebook` lists the taught phrases and the concepts; `--forget "PHRASE"` removes one. Your phrasebook is
  `~/.config/ONTrEase/makesyntax_phrases.tsv`; `config/makesyntax_phrases.tsv` in the package folder (create it, same format) is shared with the whole lab.
* Names that come from the organism (the BUSCO lineage, the taxon for the organelle references) are suggestions: check the BUSCO lineage with
  `busco --list-datasets` for the version you installed, or delete the option to let BUSCO choose.
* The explanation under "What the options do" and the notes are part of the output: read them before you run the commands, and run `ONTrEase check` for the modules
  used.

---

# Part 2 — Reference

## Modules and workflows

| module | input → output | what it does |
|---|---|---|
| `basecalling` | pod5 folder → `01_basecalling/duplex/*.duplex.bam`, `counts/duplex_counts.tsv` | multiplexing kit: `dorado basecaller --kit-name` → `dorado demux --no-classify` → per barcode: read IDs → `pod5 subset` → `dorado duplex`. Other kits: `dorado duplex` on the whole run. Simplex calls, demux BAMs and pod5 subsets are deleted afterwards (`--keep-intermediate` keeps them). |
| `cleanreads` | duplex BAM/FASTQ → `02_cleanreads/` | remove simplex reads that contributed to duplex reads (`dx:i:-1`) → trim adapters and barcodes (multiplexed: `dorado demux --kit-name` again per barcode; otherwise `dorado trim --sequencing-kit --no-trim-primers`; primers are never trimmed) → porechop → minimum average Q (`--min-q`, 20) → minimum length (`--min-len`, 1000) → GC (0.01–0.99) → rename reads → FASTQ + FASTA. |
| `TrEase` | FASTA/FASTQ → `03_TrEase/<sample>/` | best BLAST hit of every read → hit region cut out → reads + hits → redundancy removed → MAFFT → alignment cleaning → FastME / RAxML-NG / MrBayes trees → pictures; merged support values for several methods. Default: all reads. |

| workflow | starts from | stand-alone package |
|---|---|---|
| `basecalling-cleanreads-TrEase` (also `all`, or `ONTrEase`) | pod5 folder | ONTrEase |
| `basecalling-cleanreads` | pod5 folder | ONT2cleanDuplex |

`-i` of a workflow is the input of its **first** module. Other chains: run the modules one after the other with the same `-o` (a module without `-i` reads the previous module's output). The other stand-alone packages are at <https://github.com/ONT-sequence-analyses>

## Sequencing kits

`--kit NAME` (or `KIT_NAME` in the config) is required for `basecalling` and `cleanreads`. It decides whether the run is multiplexed.

* Barcoded kits (recognized by `NBD`, `RBK`, `RAB`, `16S`, `PCB`, `MAB`, `PBK`, `PBC`, `LWB`, `RLB`, `RPB`, `BCS` in the name) → basecall, demux, duplex per barcode.
* Non-barcoded kits (`LSK`, `RAD`, `ULK`, `DCS`, `PCS`, `RNA`, `APK`, `LRK`, `CS9`) → duplex on the whole run.
* Any other kit: ONTrEase asks, or you give `--multiplexed yes|no`.

## Input shapes for `cleanreads`

| input | what is cleaned |
|---|---|
| one `.bam` / `.fastq` / `.fq` (`.gz` ok) | that file, one sample |
| folder with read files | all files of the folder = one sample (e.g. `barcode01/`); loose files in `-i` itself: one sample per file (`--pool`: one sample) |
| folder with sub-folders (any depth) | one analysis per folder (`--flat`: one sample per folder in one run) |

`unclassified*`, `*_fail`, `*_skip` and hidden names are skipped. Directly after `basecalling`, each barcode is cleaned on its own (unclassified is never part of it). A label containing `barcodeNN` gives the FASTA name `BCNN`.

## Nested input folders

A **unit** is any folder, at any depth, that directly holds the input files of the first module (`.pod5`; BAM/FASTQ; FASTA/FASTQ). Every unit is analysed on its own and its results go to `OUTDIR/<path below -i>/`. `-n NAME` is the run name; with nested folders each unit is called `NAME_<path with _>`. A single folder (even deep below `-i`) gives flat output in `OUTDIR`. The folders ONTrEase itself made in an earlier run (`01_basecalling/duplex`, `02_cleanreads/fastq` …) are not repeated in the new paths, so the output of an earlier run can be used as `-i`.

## Read statistics

The quality of a read is the **error-probability based** one: `Q = −10·log10( mean( 10^(−q/10) ) )` over the bases of the read; the mean Q of a set of reads is calculated the same way over the reads. For every unit a read-statistics funnel is written (`read_statistics.tsv`): reads, bases, mean read length, N50, mean and median read Q after every step of every module that ran (all reads of the barcode → duplex reads → cleanreads steps). `ONTrEase check cleanreads` verifies with a two-read test that your NanoFilt filters by error probability, too.

## Report

At the end of every run (and with `ONTrEase report -o OUTDIR`) `ONTrEase_report.html` is written, plus `report_tables/*.tsv` and `report_plots/*.png`. Sections depend on the modules that ran: run summary (command line, version, paths, settings that differ from the defaults), read statistics, basecalling counts, cleanreads steps and histograms, TrEase (sequences used and dropped, alignment, trees, MrBayes convergence), the software used for which part of the analysis with versions, and the paths of all result files. Nested runs get one report per unit plus `combined_report.html`.

## Output of each analysis module

**TrEase** (`03_TrEase/<sample>/`):

| file | content |
|---|---|
| `blast_hits.tsv`, `best_hits.tsv` | blastn table (`-max_hsps 1`); best hit per read = highest bit score, with the region to extract |
| `hits_table.tsv` | per read: subject, title, strand, query/subject positions, bit score, extracted range and length, name of the hit sequence (`no_hit` / `fetch_failed` are listed too) |
| `intermediate_dataset.fasta` | all reads (`Q_…`) + all extracted hit sequences (`H_<accession>_<from>-<to>_<fwd\|rev>`) |
| `nonredundant.fasta`, `dedup_clusters.tsv` | identical, contained and reverse-complement copies removed, and what went into which representative |
| `aligned.fasta`, `reversed_by_mafft.txt` | the MAFFT alignment; reads that MAFFT flipped |
| `aligned_clean.fasta`, `cleaning_report.tsv`, `dropped_sequences.tsv` | the alignment after cleaning; **the trees are built from this** |
| `aligned.phy`, `phylip_names.tsv` | what the tree programs read: PHYLIP with short names and the table short → original name |
| `trees/<method>/` | `tree.nwk`, `tree.png`, `tree.svg` and `raw/` for `fastme`, `raxml-ng`, `mrbayes` (+ `convergence.tsv`) |
| `trees/merged_support/` | with more than one method: `tree_merged_support.nwk/.png/.svg`, `merged_support.tsv` |
| `tree.nwk`, `tree.png`, `tree.svg` | copy of the tree of the first method that worked |
| `TrEase_summary.tsv` (in `03_TrEase/`) | one row per sample |

## Databases

ONTrEase installs programs, not databases. `ONTrEase check` tells you whether the databases are found.

| database | needed for | how to get it |
|---|---|---|
| Dorado models | basecalling | downloaded by dorado at first use (internet) |
| BLAST database (`nt`, `core_nt` or your own) | TrEase | tutorial 8 |

## Software

The table of programs, what uses them, where `install.sh` gets them and how to point to your own copy is in the README (“Software needed”). Rule for every program: a path you give (`--<tool>-path`, or `<TOOL>_BIN=` in the config) is used and nothing is installed for it; otherwise `install.sh` installs it and writes its path into `config/ONTrEase.conf`. A path in the config always beats the same program found in `PATH`.

## Resume, `--force`, `--dry-run`

Finished work is skipped on rerun (duplex BAMs, cleaned samples, complete BLAST XML, finished tree analyses); a workflow skips completed modules (`.done_<module>`); with nested folders only the unfinished units are run. `--force` redoes everything; `--dry-run` shows the plan.

## Config keys

Every setting of `config/ONTrEase.conf` can also be given for one run with `--set KEY=VALUE`. A key that is commented out (`#`) in the example has no default value of its own (the built-in default applies; see the comment). Precedence: built-in defaults < config file < command line. The config file is looked for in this order: `-c FILE`, `$ONTANALYZER_CONFIG`, `./ONTrEase.conf`, `~/.config/ONTrEase/ONTrEase.conf`, `<package>/config/ONTrEase.conf` (written by `install.sh`).

| key | example / default | meaning |
|---|---|---|
| `THREADS` | `32` | default: all available cores |
| `INCLUDE_FAIL_SKIP` | `1` | also analyse *_fail / *_skip folders (or --include-fail-skip) |
| `FLAT` | `1` | cleanreads onwards: ONE run, one sample per sub-folder, as before (or --flat); not for basecalling |
| `POOL` | `1` | merge the reads into ONE sample (with --flat: of all folders) (or --pool) |
| `KIT_NAME` | `SQK-NBD114-24` | sequencing / barcoding kit of the run (or --kit on the command line) |
| `MULTIPLEXED` | `auto` | auto = look the kit up (unknown kit -&gt; ONTrEase asks); yes / no to force |
| `DORADO_MODEL` | `sup` | 'sup' = automatically chosen super-accuracy model (needs internet the first time, or: `dorado download --model sup`) |
| `DORADO_EXTRA` | `""` | extra options for dorado basecaller / duplex |
| `DORADO_DUPLEX_EXTRA` | `""` | extra options for dorado duplex only, e.g. "--device cuda:0" |
| `DORADO_DUPLEX_RETRY_EXTRA` | `"--batchsize 64"` | after a crash (segmentation fault ...) dorado duplex is run once more with these added; "" = no retry |
| `DORADO_DEMUX_EXTRA` | `""` | extra options for dorado demux |
| `INCLUDE_UNCLASSIFIED` | `0` | 1 = also run duplex on the reads dorado could not assign to a barcode |
| `KEEP_INTERMEDIATE` | `0` | 1 = keep simplex calls, demux BAMs and pod5 subsets (large) |
| `USE_PORECHOP` | `1` | 0 = skip the porechop adapter-cleanup step |
| `MIN_Q` | `20` | minimum mean read quality |
| `MIN_LEN` | `1000` | minimum read length |
| `MIN_GC` | `0.01` | minimum GC fraction |
| `MAX_GC` | `0.99` | maximum GC fraction |
| `CLEAN_POOL` | `1` | loose files of the input folder are ONE sample instead of one sample per file |
| `BEST_Q_PERCENT` | `50` | best X % by mean read quality (FASTQ input only; after cleanreads the FASTQ is used automatically) |
| `LONGEST_PERCENT` | `50` | longest X % of the reads (FASTA or FASTQ) |
| `RANDOM_PERCENT` | `100` | random X % of the reads (FASTA or FASTQ); 100 = all reads |
| `SUBSET_SEED` | `1` | seed of the random subset |
| `BLAST_DB` | `/path/to/blastdb/nt` | local database prefix (e.g. .../nt  -&gt; nt.00.nin ...); or --blast-db |
| `BLAST_THREADS` | `4` | blastn threads; or --blast-threads |
| `BLAST_MAX_TARGET_SEQS` | `10` |  |
| `BLAST_EVALUE` | `10e-30` |  |
| `BLAST_EXTRA` | `""` |  |
| `PHY_FLANK_PERCENT` | `5` | subject sequence kept on each side of the aligned region, % of the query length |
| `PHY_MAFFT_EXTRA` | `""` | extra mafft options (mafft --auto --adjustdirection is always used) |
| `PHY_MAX_GAP_PERCENT` | `80` | after the MSA is cropped to the first query sequence, sequences with MORE than this % gaps are removed (or --max-gap-percent N) |
| `PHY_FASTME_MODEL` | `T` | FastME DNA model, used as  fastme -d&lt;model&gt;:  T = TN93 (default), 4 = F84, K = K2P, J = JC69, p = p-distance, L = LogDet |
| `PHY_BOOTSTRAP` | `1000` | bootstrap replicates (fastme -b); shown as percent on the inner nodes; 0 = no bootstrap; or --bootstrap N |
| `PHY_FASTME_SEED` | `1` | seed of the bootstrap (fastme -z) |
| `PHY_FASTME_EXTRA` | `""` | extra FastME options |
| `PHY_TREE_METHODS` | `fastme` | one or more, in priority order: fastme,raxml-ng,mrbayes (or --tree fastme,raxml-ng). The FIRST tree gives the topology |
| `PHY_MERGE_SUPPORT` | `1` | more than one method: write the support values of all methods onto the first tree as percentages, |
| `RAXML_MODEL` | `GTR+I+G` | raxml-ng --model ; bootstrap replicates: RAXML_BOOTSTRAP (default PHY_BOOTSTRAP = 1000) |
| `MRBAYES_NST` | `6` | GTR = nst=6 |
| `MRBAYES_RATES` | `equal` | equal (plain GTR) / gamma / invgamma / propinv |
| `MRBAYES_NGEN` | `5000000` | generations (--mrbayes-ngen) |
| `MRBAYES_BURNIN` | `0.30` | burn-in fraction, 0.30 or 30 (--mrbayes-burnin) |
| `PHY_MAX_SEQS_WARN` | `3000` | warn when more sequences than this go into the alignment |
| `MRBAYES_NRUNS`, `MRBAYES_NCHAINS`, `MRBAYES_SAMPLEFREQ`, `MRBAYES_EXTRA` | `2`, `4`, `1000`, `""` | MrBayes runs, chains, sampling frequency, extra options (ASDSF > 0.01 gives a convergence warning) |

Program locations (`DORADO_BIN`, `POD5_BIN`, `SAMTOOLS_BIN`, `NANOFILT_BIN`, `PORECHOP_BIN`, `BLASTN_BIN`, `BLASTDBCMD_BIN`, `UPDATE_BLASTDB_BIN`, `MAFFT_BIN`, `FASTME_BIN`, `CDHIT_BIN`, `RAXMLNG_BIN`, `MRBAYES_BIN`, `ENV_BIN`) are written into the config by `install.sh`; set them by hand to use your own copy.


# Part 3 — Complete option reference (the full text of every help page)

This is the complete, detailed text of every help page of ONTrEase, page by page. It names the aliases the short pages leave out (`--pod5`, `--bam`, `--fastq`, `--fasta`, `--tree-methods`) and explains every option in full. The main page is the output of `ONTrEase --help`; the other pages are the long form of the built-in short pages (`ONTrEase <part> --help`).

## Main page — `ONTrEase --help`

```text
ONTrEase 1.0.3 - nanopore pod5 -> duplex reads -> clean reads -> reads placed on trees

USAGE
  ONTrEase <module|workflow> -i INPUT -o OUTDIR [options]
  ONTrEase <module|workflow> --help        options of that part only

MODULES (each can be run alone)
  basecalling   pod5 folder -> duplex BAM per barcode
  cleanreads    duplex BAM/FASTQ -> clean FASTQ + FASTA
  TrEase        reads -> best BLAST hit -> alignment -> trees (FastME, RAxML-NG, MrBayes)

WORKFLOWS (modules chained; -i = input of the first module)
  basecalling-cleanreads-TrEase     pod5 -> alignment + trees  (alias: all)
  basecalling-cleanreads            pod5 -> clean reads        
  Other chains: run the modules one after the other with the same -o.

OTHER COMMANDS
  check [module|workflow]   verify tools, GPU, databases
  report -o OUTDIR          rebuild the HTML report of a finished run
  workflows | version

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
  ONTrEase basecalling-cleanreads-TrEase -i pod5 -o results --kit SQK-NBD114-24 --blast-db /db/nt

More: ONTrEase <part> --help | --help-all | docs/ONTrEase_Manual.md
Other analyses (assembly, BLAST + MEGAN, trees): ONTanalyzer, https://github.com/ONT-sequence-analyses
```

## `ONTrEase basecalling --help`

```text
ONTrEase 1.0.3 - basecalling

USAGE
  ONTrEase basecalling -i INPUT -o OUTDIR [options]
  ONTrEase basecalling --help

WHAT IT DOES
  pod5 folder -> duplex BAM per barcode (or for the whole run) + duplex count table
    multiplexing kit : dorado basecaller --kit-name -> dorado demux -> pod5 subset per barcode -> dorado duplex
    other kits       : dorado duplex on the whole run

GENERAL OPTIONS (every module and workflow understands them)
  -i, --input PATH      input of the first module (basecalling)   (also: --pod5)
                          a pod5 folder, or a parent folder: every folder (any depth) that holds .pod5 files is analysed on its own
  -o, --outdir DIR      output folder; creates in it: 01_basecalling logs
  -n, --name NAME       run name used in file names (default: name of the output folder; nested folders: NAME_<folder path>)
  -c, --config FILE     config file (default: ./ONTrEase.conf, ~/.config/ONTrEase/ONTrEase.conf, <bundle>/config/ONTrEase.conf)
  -t, --threads N       threads (default: all cores)
  --set KEY=VALUE       override any config setting for this run (one KEY=VALUE per --set), e.g. --set PHY_FASTME_MODEL=K
  --no-report           do not write the HTML report at the end
  --force               redo work even if outputs already exist
  --dry-run             show what would be run, change nothing
  -h, --help            this page            (--option=value is accepted everywhere)

NESTED INPUT FOLDERS
  Give a folder with sub-folders and EVERY folder (any depth) that directly holds .pod5 files is analysed on its own. Its results
  go to OUTDIR/<path below -i>/; every result folder holds input_path.txt and OUTDIR/unit_map.tsv lists input folder -> result
  folder -> status. A failing folder does not stop the others (exit status 1); rerun to resume. OUTDIR also gets
  combined_read_statistics.tsv and combined_report.html over all folders.
  --include-fail-skip   also analyse folders called *_fail / *_skip (left out by default, like hidden folders)
  (--flat and --pool are not available when the run starts with basecalling: every folder that holds .pod5 files is analysed
   on its own. They work from cleanreads on, e.g. ONTrEase cleanreads --help)

BASECALLING OPTIONS
  --kit NAME            sequencing kit, e.g. SQK-NBD114-24 (or KIT_NAME in the config). Required: it decides whether the run is
                        multiplexed (barcoded)
  --multiplexed yes|no  override the kit lookup. A kit that is not in the built-in list makes ONTrEase ask.
  --model NAME          dorado model: sup (default), hac, fast, or a path to a model
  --keep-intermediate   keep the simplex calls, demux BAMs and pod5 subsets
  --include-unclassified  also run duplex on the unclassified reads
  More (config file or --set KEY=VALUE): DORADO_EXTRA, DORADO_DUPLEX_EXTRA, DORADO_DEMUX_EXTRA = extra dorado options

EXAMPLES
  ONTrEase basecalling -i /data/run1/pod5 -o /data/results/run1 --kit SQK-NBD114-24
  ONTrEase basecalling -i /data/run1/pod5 -o /data/results/run1 --kit SQK-LSK114 --model hac
```

## `ONTrEase cleanreads --help`

```text
ONTrEase 1.0.3 - cleanreads

USAGE
  ONTrEase cleanreads -i INPUT -o OUTDIR [options]
  ONTrEase cleanreads --help

WHAT IT DOES
  duplex BAM/FASTQ -> clean FASTQ + FASTA + a report of the reads left after every step
    remove simplex reads that contributed to duplex reads -> dorado demux again (multiplexed) or dorado trim --no-trim-primers
    (not multiplexed) -> porechop -> NanoFilt (average Q, length, GC) -> rename the reads

GENERAL OPTIONS (every module and workflow understands them)
  -i, --input PATH      input of the first module (cleanreads)   (also: --bam --fastq)
                          one BAM/FASTQ file (= 1 sample); or a folder with BAM/FASTQ files (1 sample per file; a nested folder
                          with files = 1 sample). unclassified*, *_fail and *_skip are left out
                        Without -i a module takes the output of the previous module from -o OUTDIR (see: ONTrEase --help).
  -o, --outdir DIR      output folder; creates in it: 02_cleanreads logs
  -n, --name NAME       run name used in file names (default: name of the output folder; nested folders: NAME_<folder path>)
  -c, --config FILE     config file (default: ./ONTrEase.conf, ~/.config/ONTrEase/ONTrEase.conf, <bundle>/config/ONTrEase.conf)
  -t, --threads N       threads (default: all cores)
  --set KEY=VALUE       override any config setting for this run (one KEY=VALUE per --set), e.g. --set PHY_FASTME_MODEL=K
  --no-report           do not write the HTML report at the end
  --force               redo work even if outputs already exist
  --dry-run             show what would be run, change nothing
  -h, --help            this page            (--option=value is accepted everywhere)

NESTED INPUT FOLDERS
  Give a folder with sub-folders and EVERY folder (any depth) that directly holds the input files is analysed on its own. Its
  results go to OUTDIR/<path below -i>/; every result folder holds input_path.txt and OUTDIR/unit_map.tsv lists input folder ->
  result folder -> status. A failing folder does not stop the others (exit status 1); rerun to resume. OUTDIR also gets
  combined_read_statistics.tsv and combined_report.html over all folders. --flat gives the old behaviour (one run).
  --flat                no splitting of a nested input folder: ONE run, results together in OUTDIR (a folder with sub-folders =
                        one sample per sub-folder)
  --pool                merge the reads of the files into ONE sample (with --flat: the reads of all folders)
  --include-fail-skip   also analyse folders called *_fail / *_skip (left out by default, like hidden folders)

CLEANREADS OPTIONS
  --kit NAME            sequencing kit, e.g. SQK-NBD114-24 (or KIT_NAME in the config). Required: it decides whether the run is
                        multiplexed (barcoded)
  --multiplexed yes|no  override the kit lookup. A kit that is not in the built-in list makes ONTrEase ask.
  --min-q N             minimum average read Q (default 20)       Q of a read = error-probability based, never an arithmetic mean
  --min-len N           minimum read length (default 1000)
  More (config file or --set KEY=VALUE): USE_PORECHOP=0 (skip porechop), MIN_GC, MAX_GC (default 0.01 / 0.99)

EXAMPLES
  ONTrEase cleanreads -i /data/run1/duplex_bams -o /data/results/run1 --kit SQK-NBD114-24
  ONTrEase cleanreads -i /data/run1/duplex_bams -o /data/results/run1 --kit SQK-NBD114-24 --min-q 18 --min-len 500
```

## `ONTrEase TrEase --help`

```text
ONTrEase 1.0.3 - TrEase

USAGE
  ONTrEase TrEase -i INPUT -o OUTDIR [options]
  ONTrEase TrEase --help

WHAT IT DOES
  FASTA/FASTQ -> best BLAST hit of every read -> hit regions extracted (oriented, +5 % flanks) -> all queries + hits ->
  redundancy removed -> MAFFT alignment -> tree(s): FastME (default), RAxML-NG, MrBayes. With more than one method the support
  values of all trees are written onto the first tree.

GENERAL OPTIONS (every module and workflow understands them)
  -i, --input PATH      input of the first module (TrEase)   (also: --fasta --fastq)
                          one FASTA/FASTQ file, or a folder of them (one tree per file)
                        Without -i a module takes the output of the previous module from -o OUTDIR (see: ONTrEase --help).
  -o, --outdir DIR      output folder; creates in it: 03_TrEase logs
  -n, --name NAME       run name used in file names (default: name of the output folder; nested folders: NAME_<folder path>)
  -c, --config FILE     config file (default: ./ONTrEase.conf, ~/.config/ONTrEase/ONTrEase.conf, <bundle>/config/ONTrEase.conf)
  -t, --threads N       threads (default: all cores)
  --set KEY=VALUE       override any config setting for this run (one KEY=VALUE per --set), e.g. --set PHY_FASTME_MODEL=K
  --no-report           do not write the HTML report at the end
  --force               redo work even if outputs already exist
  --dry-run             show what would be run, change nothing
  -h, --help            this page            (--option=value is accepted everywhere)

NESTED INPUT FOLDERS
  Give a folder with sub-folders and EVERY folder (any depth) that directly holds the input files is analysed on its own. Its
  results go to OUTDIR/<path below -i>/; every result folder holds input_path.txt and OUTDIR/unit_map.tsv lists input folder ->
  result folder -> status. A failing folder does not stop the others (exit status 1); rerun to resume. OUTDIR also gets
  combined_read_statistics.tsv and combined_report.html over all folders. --flat gives the old behaviour (one run).
  --flat                no splitting of a nested input folder: ONE run, results together in OUTDIR (a folder with sub-folders =
                        one sample per sub-folder)
  --include-fail-skip   also analyse folders called *_fail / *_skip (left out by default, like hidden folders)

TREASE OPTIONS
  --blast-db PATH       BLAST database, e.g. /db/nt                      (required)
  --blast-threads N     blastn threads (default 4)
  Which reads are blasted. Use at most ONE of:
    --bestQ-percent N     the best N % by mean read quality   (FASTQ input only)
    --longest-percent N   the longest N % of the reads        (FASTA or FASTQ)
    --random-percent N    a random N % of the reads           (FASTA or FASTQ)       --seed N  (default 1)
    Default without any of them: all reads.
  --tree LIST           (alias --tree-methods) fastme (default), raxml-ng, mrbayes - comma list, e.g. fastme,raxml-ng,mrbayes. The FIRST gives the topology
                        of the merged-support tree; the trees stay as the programs wrote them
  --no-merge-support    do not write the merged-support tree (default: written when more than one method is used)
  --bootstrap N         FastME / RAxML-NG bootstrap replicates (default 1000; 0 = none)
  --fastme-model T|4|K|J|p|L   FastME distance model (default T = TN93)
  --raxml-model M       RAxML-NG model (default GTR+I+G)
  --mrbayes-ngen N      MrBayes generations (default 5000000)          --mrbayes-burnin F   (default 0.30; 30 = percent also works)
  --max-gap-percent N   after cropping the MSA to the first query, remove sequences with more than N % gaps (default 80)
  --flank-percent N     subject sequence kept on each side of the hit, % of query length (default 5)

EXAMPLES
  ONTrEase TrEase -i /data/fasta -o /data/results/run1 --blast-db /db/nt --random-percent 10 --tree fastme,raxml-ng,mrbayes
```

## `ONTrEase basecalling-cleanreads-TrEase --help`

```text
ONTrEase 1.0.3 - workflow basecalling-cleanreads-TrEase

USAGE
  ONTrEase basecalling-cleanreads-TrEase -i INPUT -o OUTDIR [options]
  ONTrEase basecalling-cleanreads-TrEase --help

WHAT IT DOES
  the modules run one after the other, the output of one is the input of the next:  basecalling -> cleanreads -> TrEase
  [basecalling]
  pod5 folder -> duplex BAM per barcode (or for the whole run) + duplex count table
    multiplexing kit : dorado basecaller --kit-name -> dorado demux -> pod5 subset per barcode -> dorado duplex
    other kits       : dorado duplex on the whole run
  [cleanreads]
  duplex BAM/FASTQ -> clean FASTQ + FASTA + a report of the reads left after every step
    remove simplex reads that contributed to duplex reads -> dorado demux again (multiplexed) or dorado trim --no-trim-primers
    (not multiplexed) -> porechop -> NanoFilt (average Q, length, GC) -> rename the reads
  [TrEase]
  FASTA/FASTQ -> best BLAST hit of every read -> hit regions extracted (oriented, +5 % flanks) -> all queries + hits ->
  redundancy removed -> MAFFT alignment -> tree(s): FastME (default), RAxML-NG, MrBayes. With more than one method the support
  values of all trees are written onto the first tree.

GENERAL OPTIONS (every module and workflow understands them)
  -i, --input PATH      input of the first module (basecalling)   (also: --pod5)
                          a pod5 folder, or a parent folder: every folder (any depth) that holds .pod5 files is analysed on its own
  -o, --outdir DIR      output folder; creates in it: 01_basecalling 02_cleanreads 03_TrEase logs
  -n, --name NAME       run name used in file names (default: name of the output folder; nested folders: NAME_<folder path>)
  -c, --config FILE     config file (default: ./ONTrEase.conf, ~/.config/ONTrEase/ONTrEase.conf, <bundle>/config/ONTrEase.conf)
  -t, --threads N       threads (default: all cores)
  --set KEY=VALUE       override any config setting for this run (one KEY=VALUE per --set), e.g. --set PHY_FASTME_MODEL=K
  --no-report           do not write the HTML report at the end
  --force               redo work even if outputs already exist
  --dry-run             show what would be run, change nothing
  -h, --help            this page            (--option=value is accepted everywhere)

NESTED INPUT FOLDERS
  Give a folder with sub-folders and EVERY folder (any depth) that directly holds .pod5 files is analysed on its own. Its results
  go to OUTDIR/<path below -i>/; every result folder holds input_path.txt and OUTDIR/unit_map.tsv lists input folder -> result
  folder -> status. A failing folder does not stop the others (exit status 1); rerun to resume. OUTDIR also gets
  combined_read_statistics.tsv and combined_report.html over all folders.
  --include-fail-skip   also analyse folders called *_fail / *_skip (left out by default, like hidden folders)
  (--flat and --pool are not available when the run starts with basecalling: every folder that holds .pod5 files is analysed
   on its own. They work from cleanreads on, e.g. ONTrEase cleanreads --help)

BASECALLING OPTIONS
  --kit NAME            sequencing kit, e.g. SQK-NBD114-24 (or KIT_NAME in the config). Required: it decides whether the run is
                        multiplexed (barcoded)
  --multiplexed yes|no  override the kit lookup. A kit that is not in the built-in list makes ONTrEase ask.
  --model NAME          dorado model: sup (default), hac, fast, or a path to a model
  --keep-intermediate   keep the simplex calls, demux BAMs and pod5 subsets
  --include-unclassified  also run duplex on the unclassified reads
  More (config file or --set KEY=VALUE): DORADO_EXTRA, DORADO_DUPLEX_EXTRA, DORADO_DEMUX_EXTRA = extra dorado options

CLEANREADS OPTIONS (the kit options above apply here as well)
  --min-q N             minimum average read Q (default 20)       Q of a read = error-probability based, never an arithmetic mean
  --min-len N           minimum read length (default 1000)
  More (config file or --set KEY=VALUE): USE_PORECHOP=0 (skip porechop), MIN_GC, MAX_GC (default 0.01 / 0.99)

TREASE OPTIONS
  --blast-db PATH       BLAST database, e.g. /db/nt                      (required)
  --blast-threads N     blastn threads (default 4)
  Which reads are blasted. Use at most ONE of:
    --bestQ-percent N     the best N % by mean read quality   (FASTQ input only)
    --longest-percent N   the longest N % of the reads        (FASTA or FASTQ)
    --random-percent N    a random N % of the reads           (FASTA or FASTQ)       --seed N  (default 1)
    Default without any of them: all reads.
  --tree LIST           (alias --tree-methods) fastme (default), raxml-ng, mrbayes - comma list, e.g. fastme,raxml-ng,mrbayes. The FIRST gives the topology
                        of the merged-support tree; the trees stay as the programs wrote them
  --no-merge-support    do not write the merged-support tree (default: written when more than one method is used)
  --bootstrap N         FastME / RAxML-NG bootstrap replicates (default 1000; 0 = none)
  --fastme-model T|4|K|J|p|L   FastME distance model (default T = TN93)
  --raxml-model M       RAxML-NG model (default GTR+I+G)
  --mrbayes-ngen N      MrBayes generations (default 5000000)          --mrbayes-burnin F   (default 0.30; 30 = percent also works)
  --max-gap-percent N   after cropping the MSA to the first query, remove sequences with more than N % gaps (default 80)
  --flank-percent N     subject sequence kept on each side of the hit, % of query length (default 5)

EXAMPLES
  ONTrEase basecalling-cleanreads-TrEase -i /data/run1/pod5 -o /data/results/run1 --kit SQK-NBD114-24 --blast-db /db/nt --tree fastme,raxml-ng
```

## `ONTrEase basecalling-cleanreads --help`

```text
ONTrEase 1.0.3 - workflow basecalling-cleanreads

USAGE
  ONTrEase basecalling-cleanreads -i INPUT -o OUTDIR [options]
  ONTrEase basecalling-cleanreads --help

WHAT IT DOES
  the modules run one after the other, the output of one is the input of the next:  basecalling -> cleanreads
  [basecalling]
  pod5 folder -> duplex BAM per barcode (or for the whole run) + duplex count table
    multiplexing kit : dorado basecaller --kit-name -> dorado demux -> pod5 subset per barcode -> dorado duplex
    other kits       : dorado duplex on the whole run
  [cleanreads]
  duplex BAM/FASTQ -> clean FASTQ + FASTA + a report of the reads left after every step
    remove simplex reads that contributed to duplex reads -> dorado demux again (multiplexed) or dorado trim --no-trim-primers
    (not multiplexed) -> porechop -> NanoFilt (average Q, length, GC) -> rename the reads

GENERAL OPTIONS (every module and workflow understands them)
  -i, --input PATH      input of the first module (basecalling)   (also: --pod5)
                          a pod5 folder, or a parent folder: every folder (any depth) that holds .pod5 files is analysed on its own
  -o, --outdir DIR      output folder; creates in it: 01_basecalling 02_cleanreads logs
  -n, --name NAME       run name used in file names (default: name of the output folder; nested folders: NAME_<folder path>)
  -c, --config FILE     config file (default: ./ONTrEase.conf, ~/.config/ONTrEase/ONTrEase.conf, <bundle>/config/ONTrEase.conf)
  -t, --threads N       threads (default: all cores)
  --set KEY=VALUE       override any config setting for this run (one KEY=VALUE per --set), e.g. --set PHY_FASTME_MODEL=K
  --no-report           do not write the HTML report at the end
  --force               redo work even if outputs already exist
  --dry-run             show what would be run, change nothing
  -h, --help            this page            (--option=value is accepted everywhere)

NESTED INPUT FOLDERS
  Give a folder with sub-folders and EVERY folder (any depth) that directly holds .pod5 files is analysed on its own. Its results
  go to OUTDIR/<path below -i>/; every result folder holds input_path.txt and OUTDIR/unit_map.tsv lists input folder -> result
  folder -> status. A failing folder does not stop the others (exit status 1); rerun to resume. OUTDIR also gets
  combined_read_statistics.tsv and combined_report.html over all folders.
  --include-fail-skip   also analyse folders called *_fail / *_skip (left out by default, like hidden folders)
  (--flat and --pool are not available when the run starts with basecalling: every folder that holds .pod5 files is analysed
   on its own. They work from cleanreads on, e.g. ONTrEase cleanreads --help)

BASECALLING OPTIONS
  --kit NAME            sequencing kit, e.g. SQK-NBD114-24 (or KIT_NAME in the config). Required: it decides whether the run is
                        multiplexed (barcoded)
  --multiplexed yes|no  override the kit lookup. A kit that is not in the built-in list makes ONTrEase ask.
  --model NAME          dorado model: sup (default), hac, fast, or a path to a model
  --keep-intermediate   keep the simplex calls, demux BAMs and pod5 subsets
  --include-unclassified  also run duplex on the unclassified reads
  More (config file or --set KEY=VALUE): DORADO_EXTRA, DORADO_DUPLEX_EXTRA, DORADO_DEMUX_EXTRA = extra dorado options

CLEANREADS OPTIONS (the kit options above apply here as well)
  --min-q N             minimum average read Q (default 20)       Q of a read = error-probability based, never an arithmetic mean
  --min-len N           minimum read length (default 1000)
  More (config file or --set KEY=VALUE): USE_PORECHOP=0 (skip porechop), MIN_GC, MAX_GC (default 0.01 / 0.99)

EXAMPLES
  ONTrEase basecalling-cleanreads -i /data/run1/pod5 -o /data/results/run1 --kit SQK-NBD114-24
```

## `ONTrEase MakeSyntax --help`

```text
ONTrEase MakeSyntax - write the complete command line(s) from a sentence

USAGE
  ONTrEase MakeSyntax "what you want to do" [options]

EXAMPLES
  ONTrEase MakeSyntax "make a phylogenetic tree with fastme and raxml from /data/reads.fasta, 10 percent random reads"

What is missing is ASKED (one question at a time in a terminal); in a script the open questions are printed instead.
Only commands are printed - nothing is run.

OPTIONS
  --answer KEY=VALUE   answer a question in advance (the key is printed with every question); repeatable
  --ask                always ask on standard input (for pipes and tests)
  --no-ask             never ask: print the open questions and exit with status 2
  --quiet              print only the command(s)
  --save FILE          also write the command(s) to a shell script
  --verify             test every command with --dry-run (needs the tools of the package; nothing is run)
  --teach "PHRASE" --means "WHAT"   teach a phrase: WHAT = options of this package (e.g. "--contam-taxa Bacteria")
                                     or concept:NAME (a synonym of a built-in concept, e.g. concept:contam_cue)
  --forget "PHRASE"    remove a taught phrase
  --phrasebook         list the taught phrases and the concepts that can be taught
  -h, --help           this page

Exit status: 0 = commands printed | 2 = questions are open | 3 = not possible / nothing understood

Phrasebook: /tmp/msdoc6r3gdqba/.config/ONTrEase/makesyntax_phrases.tsv  (yours)   and  config/makesyntax_phrases.tsv in the package (shared with the lab).
Words it did not use are listed, and written to makesyntax_unrecognised.log next to your phrasebook - teach them with --teach.
```
