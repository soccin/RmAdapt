# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

Current version: 1.0.0 (tag `v1.0.0` on `master`). The DONE file,
`checkSlurmRuns.sh` and the `SLM/` log directory were added after that tag
and are not released yet.

`rmAdapt.sh` removes every read pair that contains adapter from paired-end
FASTQ files. It does not trim: kept reads are byte-for-byte unchanged.
`checkSlurmRuns.sh` reports whether all `rmAdapt.sh` runs of a directory
worked. `README.md` is the user documentation (options, outputs, kit detection,
known limits); read it before changing behavior.

## Commands

    # Lint (required after any script change)
    shellcheck rmAdapt.sh checkSlurmRuns.sh install_chelae.sh test/*.sh
    bash -n rmAdapt.sh
    bash -n checkSlurmRuns.sh

    # Full test suite on simulated data (30 checks, light enough for isca006)
    test/run_tests.sh DATA_DIR

    # Build the simulated data (only missing files are made). Uses 16
    # processes: always as a job with 16 CPUs, never on isca006
    test/make_test_data.sh DATA_DIR

    # Real samples: always as a job, never on isca006
    sbatch --parsable --chdir=RUN_DIR rmAdapt.sh /path/to/X_R1_001.fastq.gz

    # Did all runs work? Run in RUN_DIR; LIST is a file with the R1 paths
    checkSlurmRuns.sh [LIST]

- `run_tests.sh` has no option to run one test. Each test's run directory
  and log are `WORK_DIR/<name>/` and `WORK_DIR/<name>.out` (default
  `WORK_DIR` is under `/localscratch/soccin/rmAdapt/tests/`), so inspect
  those, or call `rmAdapt.sh` directly on one variant from the data
  directory.
- Test 10 of the suite runs `shellcheck` and `bash -n` on every `*.sh` in
  the repository, so a new script must pass both.
- The expected counts in `run_tests.sh` (947,047 kept of 1,000,000; 3
  missed; 5 clean pairs lost) hold only for data made with `PROCS=16` in
  `make_test_data.sh`. The simulation seeds depend on the shard count.
- The test data is not in the repository and has no permanent copy. Build it
  in a directory outside the repository. If that is `/localscratch`, run the
  suite on the same node.
- Test 11 covers `checkSlurmRuns.sh`: a good run, a failed run, and a list
  with a file never run.

## How the discard works

chelae 0.3.0 has no discard option. The script gets one from trimming:

    chelae trim --kit KIT --trim-polyg 0 --filter-length READ_LEN ...

Any pair that loses a base to adapter trimming falls below the exact read
length and is filtered. Everything else in the script exists to make that
equivalence safe:

- `--trim-polyg 0` is required. Poly-G trimming is on by default and would
  discard clean pairs. No other trim or filter may be enabled.
- One `--filter-length` applies to both mates, so R1 and R2 must have one
  shared read length. The script reads it from the first 10,000 records of
  each file and stops if they disagree.
- The early length check sees only the start of the file. The check after
  the run uses chelae's metrics TSV on the whole file: input bases must
  equal pairs in x L, output bases pairs kept x L, every discard must be a
  length filter, and all other filter and trim counts must be 0. This is
  what catches short reads deeper in the file.
- Output is written as `.partial.<name>` in OUTDIR and renamed only after
  every check passes. Failure paths and signal traps remove the partial
  files. Existing final, partial, summary or DONE files are never
  overwritten.

## How success is recorded

- `STEM.rmAdapt.DONE` is written last, after both FASTQ files have their
  final names. The summary is written before the renames, so a summary
  without a DONE file does not mean success.
- `checkSlurmRuns.sh` must not use `sacct`. That is a decision by the user:
  the script itself has to state that it worked.
- `checkSlurmRuns.sh` depends on these parts of `rmAdapt.sh`. Change both
  scripts together:
  - the `Arguments:` line, printed first on stderr, which names the R1 file
    of a failed run
  - `SUCCESS: ` at the start of the last line of the output
  - `ERROR:` in the output of a failed run
  - the R1 path in column 2 of the summary
  - the log name `SLM/rmAdapt_<job id>.out`
- Runs of v1.0.0 have no DONE file. They count as done if the last line of
  `STEM.rmAdapt.log` starts with `Output directory: `.

## Adapter kit rules

Measured on 1M simulated pairs; do not change without rerunning the
comparison:

- A single named kit (`--kit truseq`) is the most accurate option.
- Never use `--kit all`, and never combine `--kit` with `--adapter-fasta`.
  Both miss more adapter pairs.
- Without `-k`, `chelae detect` picks the kit. If it finds too little
  adapter it exits 1, and the script stops with a usage message that tells
  the user to pass `-k`. That is a decision by the user, not a gap: the
  script does not guess a kit.

## Conventions specific to this repository

- chelae is pinned to 0.3.0 and installed with cargo, not conda, in
  `/usersoftware/core001/common/RHEL_8/chelae/<version>/bin`. `rmAdapt.sh`
  refuses any other version. A version change means updating
  `install_chelae.sh`, the `CHELAE` default and version check in
  `rmAdapt.sh`, and the README in the install directory, then rerunning the
  suite, because the default trim settings may differ between versions.
- The version of `rmAdapt.sh` itself is separate from the chelae version.
  It is written in `rmAdapt.sh` (header comment and `RMADAPT_VERSION`),
  `README.md` and this file. Change all of them together, then tag
  `master` with `vX.Y.Z`.
- The script runs both directly and under `sbatch` from the same file.
  Under SLURM `$0` is a spool copy, so it finds its directory with
  `SDIR=${SBATCH_SCRIPT_DIR:-$(dirname "$(readlink -f "$0")")}`. A wrapper
  job script that calls `rmAdapt.sh` must set `SBATCH_SCRIPT_DIR` to the
  repository directory.
- Temporary files go in `/localscratch/soccin/rmAdapt/${SLURM_JOB_ID:-$$}`,
  never in `/tmp`.
- Memory: the header requests 2 GB per CPU. chelae's own peak is about
  0.16 GB even on an 88 GB + 87 GB pair. SLURM's `MaxRSS` includes file
  cache and reads at whatever the limit is, so do not size memory from it;
  sample `VmHWM` of the chelae process instead.
- Speed is about 1.2 million pairs per second at 8 threads on shared
  storage; 16 threads were no faster than 8 in the simulated test.
- Exit status: 2 for usage errors, 1 for other failures. The tests check
  these values.
- Work on branches made from `devs`.
