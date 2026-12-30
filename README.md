# RmAdapt

Version 1.0.0

Removes read pairs that contain adapter from paired-end FASTQ files. A pair
is dropped when chelae finds adapter in either mate. Kept reads are not
modified.

chelae has no discard option. `rmAdapt.sh` trims adapters with the minimum
length set to the full read length and all other trimming turned off, so
every pair that loses at least one base is dropped. After the run the script
checks chelae's base counts to confirm that no kept read was shortened.

| Script | Use |
|--------|-----|
| `rmAdapt.sh` | Process one R1/R2 pair, directly or as a SLURM job |
| `checkSlurmRuns.sh` | Check that all `rmAdapt.sh` runs worked |
| `qcReport.sh` | Write a QC report on all runs (HTML and Excel) |
| `install_chelae.sh` | Install chelae |

Typical use, from the project directory:

    sbatch /path/to/RmAdapt/rmAdapt.sh -k truseq /path/to/A_S1_L001_R1_001.fastq.gz
    /path/to/RmAdapt/checkSlurmRuns.sh
    /path/to/RmAdapt/qcReport.sh

## Requirements

- Paired-end, untrimmed FASTQ with one read length, the same in R1 and R2.
  File names must end in `.fastq.gz` or `.fq.gz`, and R1 and R2 must have
  different file names.
- chelae 0.3.0. The script refuses any other version.
- Bash and `/localscratch` on the node.
- Only for `qcReport.sh`: R (tested with 4.5.1) with tidyverse, fs, glue,
  ggiraph, patchwork, htmltools and openxlsx.

## Install chelae

    ./install_chelae.sh

This builds chelae 0.3.0 with cargo (no conda) and installs it in
`/usersoftware/core001/common/RHEL_8/chelae/0.3.0`. It stops and changes
nothing if that directory already exists. This version is already installed
there, so the step is needed only for a new version or location.

## Usage

    rmAdapt.sh [-k KIT] [-t THREADS] [-c LEVEL] [-o OUTDIR] R1.fastq.gz [R2.fastq.gz]

| Option | Meaning | Default |
|--------|---------|---------|
| `R2.fastq.gz` | Second mate | R1 file name with `_R1_` replaced by `_R2_`, in the same directory |
| `-o OUTDIR` | Output directory | `$PWD/FASTQ/<R1 path after its FASTQ directory>` |
| `-k KIT` | Skip detection and use this kit: `truseq`, `nextera`, `small-rna`, `aviti`, `mgi` | detect |
| `-t THREADS` | chelae worker threads | `SLURM_CPUS_PER_TASK` if set, else 8 |
| `-c LEVEL` | Output compression level, 1 to 12 | 1 |
| `CHELAE` (environment) | Path to the chelae binary | `/usersoftware/core001/common/RHEL_8/chelae/0.3.0/bin/chelae` |

Put all options before R1. Only the short options above exist: `--kit` is a
usage error. `-h` prints the version and the usage text. Every other call
first prints its arguments to stderr, so the log of a failed job names its R1
file. The exit status is 0 on success, 2 for a usage error and 1 for most other
failures. A run stopped by a signal exits with 128 plus the signal number.

Each call handles one R1/R2 pair. Run lanes of one sample as separate calls;
they can share an output directory.

### Finding R2

If R2 is omitted, the last `_R1_` in the R1 file name (not in the directory
part) is replaced by `_R2_`: `A_S1_L001_R1_001.fastq.gz` gives
`A_S1_L001_R2_001.fastq.gz`. The script stops if the name has no `_R1_` or
the R2 file does not exist.

### Default output directory

The part of the R1 path below its `FASTQ` directory is rebuilt under
`$PWD/FASTQ`:

    R1      /some/where/FASTQ/RUN_123/Project_1/Sample_A/A_S1_L001_R1_001.fastq.gz
    PWD     /scratch/core001/bic/socci/WORK/proj
    OUTDIR  /scratch/core001/bic/socci/WORK/proj/FASTQ/RUN_123/Project_1/Sample_A

- The path is used as typed, made absolute. Symlinks are not resolved.
- If the path has more than one `FASTQ` component, the last one is used.
- If it has none, the script stops and asks for `-o`.
- The script stops if an output file would be the same file as an input.

## Output

| File | Content |
|------|---------|
| `<R1 name>`, `<R2 name>` | Kept pairs, same file names as the inputs |
| `STEM.rmAdapt.summary.tsv` | Header and one row: stem, R1 and R2 paths, read length, adapter option and how it was chosen, pairs in, kept and discarded, percent discarded, chelae version |
| `STEM.rmAdapt.metrics.tsv` | chelae's own metrics |
| `STEM.rmAdapt.json` | fastp-format report, readable by MultiQC |
| `STEM.rmAdapt.DONE` | Written last, only if the run worked: starts with `SUCCESS`, then date, job, inputs and counts |
| `STEM.rmAdapt.log` | rmAdapt.sh and chelae versions, detection report, command, chelae log. Ends with a `SUCCESS` line if the run worked |

`STEM` is the R1 file name without `_R1` and without the extension:
`A_S1_L001_R1_001.fastq.gz` gives `A_S1_L001_001`.

The FASTQ files get their final names only when every check passes. Until
then they are named `.partial.<name>` in OUTDIR. If the run fails, they are
removed. The DONE file is written after both FASTQ files have their final
names, so a run without one did not finish. The log is kept if the run got as far as starting `chelae trim`;
earlier failures are reported only on stderr.

The script stops if a final FASTQ file, a partial file, the summary file or
the DONE file already exists. A log, metrics or JSON file left by a failed
run does not block a rerun: the log is appended to, and the other two are
replaced. A job killed by SLURM, for example at its time limit, may leave
partial files. Remove them before the rerun.

A warning is printed if more than 20% of pairs are discarded, or if the free
space for OUTDIR is less than the combined size of the inputs.

## Adapter kit

Without `-k`, the script runs `chelae detect` on up to the first 1 million
pairs:

- R1 and R2 match the same kit: that kit is used.
- Adapter found, but no single kit matches: the detected sequences are used
  and a warning is printed.
- Kit cannot be identified: the script stops with exit status 1 before it
  writes any FASTQ output.

The last case happens when too few pairs contain adapter:

    ERROR: could not identify the adapter kit from the first 1,000,000 pairs of
      /path/to/A_S1_L001_R1_001.fastq.gz

Rerun with the library's kit:

    rmAdapt.sh -k truseq /path/to/A_S1_L001_R1_001.fastq.gz

## SLURM

The script has `#SBATCH` directives in its header, so the same file runs
directly or as a job:

    sbatch rmAdapt.sh /path/to/A_S1_L001_R1_001.fastq.gz

- Defaults: partitions `cpushort,cmobic_short`, 8 CPUs, 2 GB per CPU (16 GB),
  2 hours.
- Memory: chelae itself peaked at 0.16 GB on an 88 GB + 87 GB pair (1.18
  billion pairs). The rest of the limit is file cache. SLURM's `MaxRSS`
  counts that cache and always reads at the limit, so it does not show
  what the job needs.
- For more threads, raise the CPU count: `sbatch --cpus-per-task=16 rmAdapt.sh
  R1`. The thread count and the memory follow it.
- The default output directory is built from the directory you submit from.
- The job's output goes to `SLM/rmAdapt_<job id>.out` in that directory.
  SLURM creates `SLM/` if it does not exist.
- Temporary files go in `/localscratch/soccin/rmAdapt/$SLURM_JOB_ID` (the
  process ID replaces the job ID outside SLURM) and are removed at exit.
- Submit real samples with `sbatch`. Do not run them on isca006.

## Did all runs finish?

In the directory you submitted from, run:

    /path/to/RmAdapt/checkSlurmRuns.sh

It prints one line for each R1 file that is not done, then a total:

    FAILED      /path/to/B_S2_L001_R1_001.fastq.gz  (log: ./SLM/rmAdapt_1234.out)
    NOT DONE: 9 of 10 worked, 1 did not

| Line | Meaning |
|------|---------|
| `ALL DONE` | Every R1 worked |
| `FAILED` | The run reported an error, which is in the log named on the line |
| `UNFINISHED` | The run is still going, or was killed |
| `MISSING` | The R1 is in the list given (see below), but has no output and no log |

An R1 is done if `rmAdapt.sh` wrote its DONE file. The script does not use
`sacct` or `squeue`, so it also works after SLURM has dropped its job
records. The exit status is 0 if all are done, 1 if any is not and 2 for a
usage error.

Without arguments it knows only the runs that left output or a log in `SLM/`.
It cannot see jobs still in the queue, or failed runs whose log was deleted.
To check that every file is done, give it a file that contains the R1 paths,
such as a sample sheet:

    /path/to/RmAdapt/checkSlurmRuns.sh inputs/sample_sheet.csv

The list can be any text file. Every `*_R1_*.fastq.gz` or `*_R1_*.fq.gz` path
in it is checked, and the path must be the one given to `rmAdapt.sh`.

The script looks for output below the current directory only, so it does not
find runs whose `-o` directory is elsewhere. It checks `rmAdapt.sh` runs, not
other SLURM jobs. Runs made before the DONE file existed count as done if their
`STEM.rmAdapt.log` ends with the final report.

## QC report

In the directory you submitted from, run:

    /path/to/RmAdapt/qcReport.sh

It writes two files there. About 250 runs take 10 seconds, so it does not need
a job.

| File | Content |
|------|---------|
| `rmAdapt_QC.html` | Checks, totals and a plot of all samples. One file that can be copied or mailed; point at a bar or dot for its numbers |
| `rmAdapt_QC.xlsx` | Sheets `Samples`, `Flowcells` (one row per sample and flowcell), `Lanes` (one row per run, with job, node, run time and paths), `Not_done` (only if a run is not done) and `Columns`, which explains every column |

| Option | Meaning | Default |
|--------|---------|---------|
| `-o PREFIX` | Output path without extension | `rmAdapt_QC` |
| `-f` | Replace an existing report | stop if one exists |
| `LIST` | File that contains the R1 paths, as for `checkSlurmRuns.sh` | none |

The report makes five checks:

| Check | Marked CHECK if |
|-------|-----------------|
| Runs finished | `checkSlurmRuns.sh` finds a run that is not done |
| Pairs discarded | A sample lost more than 20% of its pairs |
| Adapter kit | Less than 95% of the adapter chelae found in the first pairs is from the kit used, or a run used detected sequences instead of a kit |
| Lanes agree | A lane is more than 2 percentage points from its sample |
| Same settings | Runs differ in kit, read length or version |

- Runs that are not done are named in the report but not counted in it.
- The sample is the `Sample_` directory of R1, or the file name without lane if
  there is none. The flowcell is the first directory below `FASTQ`.
- The script stops if the same R1 was processed into two output directories,
  because its pairs would be counted twice.
- chelae's insert size estimate is left out. In a project of 254 runs it was 106
  to 128 bp in every run, also in those that lost only 0.1% of pairs, so it does
  not describe the library.

## Tests

    test/run_tests.sh DATA_DIR [WORK_DIR]

The suite tests `rmAdapt.sh`, `checkSlurmRuns.sh` and `qcReport.sh`. `DATA_DIR`
holds the simulated data. It is not in the repository, so build it first, in a
directory outside the repository:

    test/make_test_data.sh DATA_DIR

The build uses 16 processes. Run it as a job with 16 CPUs, not on isca006.

`WORK_DIR` defaults to a new directory under
`/localscratch/soccin/rmAdapt/tests/`.

## Known limits

- Every pair whose insert is shorter than the read length is removed. That
  was 5.3% of pairs in the simulation; the real figure depends on the
  library.
- R1 and R2 must have the same length. chelae has one minimum length for
  both mates, so runs such as 151 + 101 do not work.
- Single-end and interleaved input are not handled.
- The kit is detected from the first pairs in the file (up to 1 million).
- chelae is new: first release May 2026, version 0.3.0 from November 2026.
  Open issue #48: an adapter dimer is not trimmed when read 1 starts at the
  second adapter base.
- The accuracy figures come from simulated TruSeq data with substitution
  errors only: 3 of 52,951 adapter pairs were kept and 5 of 947,049 clean
  pairs were lost.
- Discarded pairs are not saved.
