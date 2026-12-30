#!/bin/bash
#
# qcReport.sh
#
# Write a QC report (HTML and Excel) on all rmAdapt.sh runs in the current
# directory. See usage() below and README.md.
#
# This script checks the arguments, runs checkSlurmRuns.sh and gives R a
# temporary directory on /localscratch. qcReport.R makes the report.
#

set -euo pipefail

usage() {
    cat <<'EOF'
Usage: qcReport.sh [-f] [-o PREFIX] [LIST]

Run it in the directory the rmAdapt.sh jobs were submitted from. It writes

  PREFIX.html  Checks, headline numbers and plots
  PREFIX.xlsx  The numbers for each sample, flowcell and lane

  -o PREFIX  Output path without extension. Default: rmAdapt_QC.
  -f         Replace an existing report.
  -h         Print this text and exit.
  LIST       Optional file that contains the R1 paths, such as a sample
             sheet. Passed to checkSlurmRuns.sh, so that files that were
             never run are reported too.

Runs that did not finish are named in the report but not counted in it.

Exit status: 0 if the report was written, 1 if not, 2 for a usage error.
EOF
}

die() {
    printf 'ERROR: %s\n' "$1" >&2
    exit 1
}

usage_error() {
    printf 'ERROR: %s\n\n' "$1" >&2
    usage >&2
    exit 2
}

# Under SLURM $0 is a spool copy; ~/bin/sbatch exports SBATCH_SCRIPT_DIR. Inside
# a job of another script that variable names the wrong directory, so it is second.
SDIR=$(dirname "$(readlink -f "$0")")
[[ -f $SDIR/qcReport.R ]] || SDIR=${SBATCH_SCRIPT_DIR:-$SDIR}
[[ -f $SDIR/qcReport.R && -x $SDIR/checkSlurmRuns.sh ]] ||
    die "qcReport.R or checkSlurmRuns.sh not found in $SDIR. Run qcReport.sh from its repository."

PREFIX=rmAdapt_QC
FORCE=
while getopts ':o:fh' opt; do
    case $opt in
        o)  PREFIX=$OPTARG
            [[ -n $PREFIX && $PREFIX != */ ]] ||
                usage_error "-o needs a file name without extension, not '$PREFIX'." ;;
        f)  FORCE=1 ;;
        h)  usage
            exit 0 ;;
        :)  usage_error "option -$OPTARG needs a value. Add it and rerun." ;;
        *)  usage_error "unknown option -$OPTARG. Use the options listed below." ;;
    esac
done
shift $((OPTIND - 1))
[[ $# -le 1 ]] ||
    usage_error "too many arguments. Give at most one LIST, after all options."

PREFIX=${PREFIX%.html}
[[ -d $(dirname "$PREFIX") ]] ||
    die "no directory $(dirname "$PREFIX"). Create it or give another path with -o."
if [[ -z $FORCE ]]; then
    for out in "$PREFIX.html" "$PREFIX.xlsx"; do
        [[ ! -e $out ]] ||
            die "$out already exists. Use -f to replace it or -o to write another file."
    done
fi
command -v Rscript >/dev/null ||
    die "Rscript not found. Load R and rerun."

# R puts its own temporary directory in TMPDIR and removes it at exit.
SCRATCH=/localscratch/soccin/rmAdapt/qc_${SLURM_JOB_ID:-0}_$$
STATUS=$SCRATCH/status.txt
# shellcheck disable=SC2317  # called by the EXIT trap
cleanup() {
    rm -f -- "$STATUS"
    rmdir -- "$SCRATCH" 2>/dev/null || true
}
trap cleanup EXIT
mkdir -p -- "$SCRATCH" ||
    die "cannot write to $SCRATCH. Check that /localscratch is mounted and not full on $(hostname)."
export TMPDIR=$SCRATCH

# Status 1 means that some runs are not done, which the report states.
rc=0
"$SDIR/checkSlurmRuns.sh" "$@" >"$STATUS" || rc=$?
[[ $rc -le 1 ]] || exit "$rc"

Rscript "$SDIR/qcReport.R" "$STATUS" "$PREFIX"
