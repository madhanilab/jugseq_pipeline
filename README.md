# jugseq_pipeline

<!-- TODO: rewrite these bullets into prose -->

## What it is
- Counts sgRNA-directed insertions from jugseq (formerly "KOSeq") amplicon sequencing in *Cryptococcus neoformans* H99.
- One script, `scripts/KOSeq_CRISPR_analysis.py`; it runs these stages on every sample in `run/reads/`:
  1. `add_umi`: copies the UMI read into the read names of R1 and R3/R2, via `paste` + `scripts/umi_handle.awk`.
  2. `cutadapt`: trims the M13 adapter `GCGGATAACAATTTCACACAGG` from the 3' end of R2, trims R1 at quality 25, drops pairs where either read is under 20 bp, drops reads containing N.
  3. `add_read2`: copies the R1 (sgRNA) sequence into the R2 read name.
  4. `bowtie2 --local -N 1`: aligns R2 to the `CNA3` index (genome + cassettes).
  5. `pysam.sort` + `umi_tools dedup`: removes PCR duplicates by UMI.
  6. `count_hits`: reads the 20 bp sgRNA back out of each read name, looks it up in the library, and sorts each read into a category (see Output).
- Paths are hardcoded literals at the top of the script (class `set`). They are anchored to the repo root, so a fresh clone runs without editing them.

## Setup
- Conda env (Linux, exact builds): `conda env create -f environment/KOseq_environment.yml`, then `conda activate KOseq`.
  - If the exact builds won't install, these are the key versions: python 3.8.10, cutadapt 3.7, bowtie2 2.4.5, pysam 0.18.0, umi_tools 1.1.2, tqdm 4.65.0.
- `awk` and `paste` come from the system, not the env. Tested with mawk 1.3.4 (Ubuntu `/usr/bin/awk`) and GNU coreutils `paste`.
- Build the bowtie2 index (the index name must be `CNA3`):
  ```
  mkdir -p run/cna3
  bowtie2-build data/GCF_000149245.1_CNA3_genomic.fna run/cna3/CNA3
  ```
- Put the raw fastqs in `run/reads/`. Create this folder yourself; the script does not. Expected names (Illumina defaults, uncompressed):
  - `i5_is_r2 = True` (the default in the script): `<sample>_S<n>_R1_001.fastq` (sgRNA), `_R2_001.fastq` (UMI/index), `_R3_001.fastq` (genomic)
  - `i5_is_r2 = False`: `_R1_001.fastq` (sgRNA), `_R2_001.fastq` (genomic), `_I1_001.fastq` (UMI)
- Run it: `python scripts/KOSeq_CRISPR_analysis.py`

## Data
- `data/GCF_000149245.1_CNA3_genomic.fna`: the custom reference.
  - Chromosomes 1–14 + mitochondrion of the *C. neoformans* var. *grubii* H99 assembly GCF_000149245.1 (RefSeq names NC_026745.1–NC_026758.1, NC_018792.1)
  - plus two extra contigs: `sgRNA_cassette` (270 bp) and `NAT_cassette` (300 bp). The script uses these names to recognize short-fragment and tandem-insertion reads.
  - TODO: describe what the cassette sequences are / plasmid of origin
- `data/Cneo_sglibrary.csv`: the sgRNA library ("v1"), 68,927 guides. No header. Columns:
  1. guide sequence (20 bp)
  2. `chr:pos` with GenBank chromosome names (CP003820.1…). The script maps these to RefSeq names.
  3. strand
  4. target transcript (CNAG_xxxxxT0)
- Cut site used for distances: `pos + 16` for + strand, `pos + 5` for − strand (0-based).

## Output (`run/output/`)
- `<sample>.csv`, one per sample. No header. Columns:
  1. target transcript
  2. sgRNA
  3. total reads with that sgRNA
  4. on-target reads (aligned within 2 kb of the cut site on the right chromosome)
  5. short-fragment reads (aligned reverse to `sgRNA_cassette`)
  6. tandem-insertion reads (forward to `sgRNA_cassette`, or to `NAT_cassette`)
  7. wrong-location reads (elsewhere in the genome, or >2 kb from the cut site)
- There is also one extra row, `blank,unmapped,...`, for reads whose sgRNA isn't in the library.
- `run/output/sam_files/`: raw, sorted (`_clean`) and deduplicated (`_dedup`) SAMs.
- `run/output/logs/`: tool logs (see Known issues: these overwrite each other).
- Intermediate fastqs (`_umi_`, `_trim_umi_`, `_prebowtie_`) are written into `run/reads/`, next to the inputs.

## Provenance
- Copied from `~/scripts/koseq_pipeline` on sif (Oct 2026). That folder had a 3-commit git history (May 2022, remote `madhanicode/koseq_manning`) and uncommitted edits. This repo starts fresh and does not carry that history.
- The script here is the latest saved version of the working copy, last modified 2026-08-23.
- The only edits are path changes so it runs from a clone:
  - `REPO` root added
  - `basepath`/`path`/`bowtiepath`/`umihandlepath` point into the repo
  - new `datapath`; the sgRNA library is now read from `data/` instead of the bowtie index folder
- The MH4515 run (Jan 2024) used a slightly different working copy that also passed `-P 2` to bowtie2. bowtie2 rejected it as an unknown preset (`Unknown preset: 2` in the log) and aligned with the default preset, so removing it should not change results.
- That run used this same v1 library: its output CSVs have 68,922 rows, which is 68,921 unique guides plus the `unmapped` row.
- `environment/KOseq_environment.yml` is the env as exported in Oct 2026, not necessarily as it was at run time. tqdm in particular is newer than the 2022 runs.
- The env also contains pip packages added later that the pipeline doesn't use (scikit-learn, mpl-scatter-density, fast-histogram, joblib, threadpoolctl). They were left in so the export stays true.

## Known issues (not fixed)
The code is kept as it ran. These are documented here rather than fixed.
- **bowtie2 logs overwrite each other.** `call_arg` names the log after the last argument, which for bowtie2 is `1` (from `-N 1`), so every sample writes `logs/1.log` and only the last one survives.
  - cutadapt logs are named `<sample>_umi_R1.fastq.log`.
  - umi_tools logs are named `<sample>.log`.
- **umi_tools gets an extra argument.** `umi_tools()` appends the bare sample name to the command so `call_arg` can name the log. An earlier version removed it with `arg_[:-1]`, but that is now commented out, so umi_tools receives it as an extra argument.
- **The "weird read" branch would crash.** In `count_hits`, `outfile.write(read.reference_name, read.query_name)` passes two arguments and would raise a TypeError if that branch were ever reached.
- **Thread count contradicts its comment.** `ThreadPool(8)` sits next to the comment "sif can't handle more than 1 thread".
- **Missing reads folder fails silently.** If `run/reads/` doesn't exist or is empty, the script prints `processing # files: 0` and finishes without doing anything.
- **Reruns can pick up intermediate files.** They are written into the reads folder, and `get_fastq_and_sanitize` lists every file there, so on a second run names like `<sample>_trim_umi` can be treated as new samples. Clear the intermediates before rerunning.
- **One guide is hardcoded to be skipped.** `CTAGATGCGAGATATCCTCA` is silently skipped in `count_hits`. TODO: say what this guide is.
- **Fastq naming is fragile.** Sample roots come from splitting filenames on `_`, so renamed fastqs or files without lane splitting can break grouping. Files with `S0` in the second field (e.g. `Undetermined_S0_...`) are skipped.
- **Progress bar counts are approximate.**

## TODO
- [ ] citation / paper link
- [ ] license
- [ ] author / contact
- [ ] GEO/SRA accession for the raw reads
- [ ] cassette sequence descriptions
- [ ] what `CTAGATGCGAGATATCCTCA` is
- [ ] note on the "KOSeq" → "jugseq" rename (script/env names kept as they ran)
