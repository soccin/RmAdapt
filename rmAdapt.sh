#!/bin/bash
#SBATCH --job-name=rmAdapt
#SBATCH --output=SLM/rmAdapt_%j.out
#SBATCH --partition=cpushort,cmobic_short
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=2G
#SBATCH --time=02:00:00

#
# rmAdapt.sh v1.0.0
#
# Remove read pairs that contain adapter from paired-end FASTQ files.
# Kept reads are not modified. See usage() below and README.md.
# A run that worked writes STEM.rmAdapt.DONE as its last step.
# checkSlurmRuns.sh uses that file to check all runs of a directory.
#
# chelae has no discard option. The script sets its minimum length to the
# full read length and turns off all other trimming, so any pair in which
# chelae trims an adapter base is dropped.
#

set -euo pipefail

RMADAPT_VERSION=1.0.0
CHELAE=${CHELAE:-/usersoftware/core001/common/RHEL_8/chelae/0.3.0/bin/chelae}
CHELAE_VERSION=0.3.0
KITS=(truseq nextera small-rna aviti mgi)
CHECK_RECORDS=10000     # records per file read by the early length check
WARN_PCT=20             # warn when more than this percent is discarded

# Under SLURM $0 is a spool copy; ~/bin/sbatch exports SBATCH_SCRIPT_DIR.
SDIR=${SBATCH_SCRIPT_DIR:-$(dirname "$(readlink -f "$0")")}

usage() {
    printf 'rmAdapt.sh v%s\n\n' "$RMADAPT_VERSION"
    cat <<'EOF'
Usage: rmAdapt.sh [-k KIT] [-t THREADS] [-c LEVEL] [-o OUTDIR] R1.fastq.gz [R2.fastq.gz]

Remove read pairs in which either mate contains adapter. Kept reads are not
modified. All reads must have the same length.

  R2.fastq.gz  Second mate. Default: the R1 file name with the last _R1_
               replaced by _R2_, in the same directory.
  -o OUTDIR    Output directory. Default: $PWD/FASTQ/<R1 path after its last
               FASTQ directory>.
  -k KIT       Skip adapter detection and use this kit:
               truseq, nextera, small-rna, aviti, mgi
  -t THREADS   chelae worker threads. Default: SLURM_CPUS_PER_TASK, else 8.
  -c LEVEL     Output compression level, 1 to 12. Default: 1.
  -h           Print this text and exit.

A run that worked writes STEM.rmAdapt.DONE in OUTDIR as its last step. To
check all runs, run checkSlurmRuns.sh in the directory you submitted from.

Environment:
  CHELAE       Path to the chelae 0.3.0 binary.
EOF
}

LOG=                    # set once the log file in OUTDIR is open
REPORTED=               # set once an error message has been printed
CREATED=()              # files to remove if the run does not finish
SCRATCH=
SCRATCH_FILES=()
FINISHED=

# Print a message to stderr, and to the log if it is open.
message() {
    printf '%s\n' "$1" >&2
    if [[ -n $LOG ]]; then
        printf '%s\n' "$1" >>"$LOG" || true
    fi
}

warn() {
    message "WARNING: $1"
}

# Print an error and exit 1. The EXIT trap does the cleanup.
die() {
    REPORTED=1
    message "ERROR: $1"
    exit 1
}

usage_error() {
    REPORTED=1
    printf 'ERROR: %s\n\n' "$1" >&2
    usage >&2
    exit 2
}

# shellcheck disable=SC2317  # called by the EXIT trap
cleanup() {
    local rc=$?
    set +e
    trap '' TERM INT HUP
    if [[ -z $FINISHED && ${#CREATED[@]} -gt 0 ]]; then
        rm -f -- "${CREATED[@]}"
    fi
    if [[ $rc -ne 0 && -z $REPORTED ]]; then
        message "ERROR: rmAdapt.sh stopped unexpectedly (status $rc). Read the messages above, fix the cause and rerun."
    fi
    if [[ $rc -ne 0 && -n $LOG ]]; then
        printf 'Log: %s\n' "$LOG" >&2
    fi
    if [[ -n $SCRATCH ]]; then
        rm -f -- "${SCRATCH_FILES[@]}"
        # Another run in the same SLURM allocation may still use the directory.
        rmdir -- "$SCRATCH" 2>/dev/null
    fi
    exit "$rc"
}

# shellcheck disable=SC2317  # called by the signal traps
on_signal() {
    local name=$1 status=$2 pids
    trap '' TERM INT HUP
    pids=$(jobs -p)
    if [[ -n $pids ]]; then
        # shellcheck disable=SC2086  # one word per process id
        kill -TERM $pids 2>/dev/null || true
        wait || true
    fi
    REPORTED=1
    message "ERROR: stopped by SIG$name. No FASTQ output was kept. Rerun the same command to start again."
    exit "$status"
}

# Run a command with its output appended to a file. It runs in the background
# because bash delays traps until a foreground command ends.
run_logged() {
    local file=$1 rc=0
    shift
    "$@" >>"$file" 2>&1 &
    wait "$!" || rc=$?
    return "$rc"
}

# Set READ_LEN from the first records of a FASTQ file, or stop.
READ_LEN=
read_length() {
    local file=$1 gzip_rc=0 records shortest longest state
    # gzip ends with SIGPIPE (status 141) when awk stops early. Any other
    # failure counts unless awk already had all the records it wanted.
    gzip -dc -- "$file" 2>"$GZIP_ERR" |
        awk -v want="$CHECK_RECORDS" '
            NR % 4 == 1 && !/^@/  { bad = 1; exit }
            NR % 4 == 2 {
                n = length($0)
                if (min == "" || n < min) min = n
                if (n > max) max = n
            }
            NR % 4 == 3 && !/^\+/ { bad = 1; exit }
            NR % 4 == 0 && ++records == want { exit }
            END {
                if (NR % 4) bad = 1
                print records + 0, min + 0, max + 0, (bad ? "bad" : "ok")
            }' >"$LENGTHS" || gzip_rc=${PIPESTATUS[0]}
    read -r records shortest longest state <"$LENGTHS" ||
        die "could not read $file. Check the file and rerun."

    if [[ $records -lt $CHECK_RECORDS && $gzip_rc -ne 0 && $gzip_rc -ne 141 ]]; then
        cat "$GZIP_ERR" >&2
        die "could not decompress $file. Check that it is a complete gzip file, copy it again if needed, and rerun."
    fi
    [[ $state == ok ]] ||
        die "$file is not valid FASTQ near record $((records + 1)). Check the file and rerun."
    [[ $records -gt 0 ]] ||
        die "$file contains no reads. Check that this is the right file."
    [[ $shortest -eq $longest ]] ||
        die "reads in $file have different lengths ($shortest to $longest in the first $records records). Use the untrimmed FASTQ files from the sequencer."
    [[ $longest -gt 0 ]] ||
        die "reads in $file are empty. Check the file and rerun."
    READ_LEN=$longest
}

# ---------------------------------------------------------------------------
# Arguments
# ---------------------------------------------------------------------------

# checkSlurmRuns.sh reads this line to find the R1 file of a failed run, so it
# comes before any check that can stop the script.
if [[ " $* " != *" -h "* ]]; then
    printf 'Arguments:' >&2
    [[ $# -eq 0 ]] || printf ' %q' "$@" >&2
    printf '\n' >&2
fi

KIT=
THREADS=${SLURM_CPUS_PER_TASK:-8}
LEVEL=1
OUTDIR=
OUTDIR_GIVEN=

while getopts ':k:t:c:o:h' opt; do
    case $opt in
        k)  KIT=$OPTARG
            [[ " ${KITS[*]} " == *" $KIT "* && $KIT != *' '* && -n $KIT ]] ||
                usage_error "unknown kit '$KIT'. Use one of: ${KITS[*]}." ;;
        t)  THREADS=$OPTARG ;;
        c)  LEVEL=$OPTARG ;;
        o)  OUTDIR=$OPTARG
            OUTDIR_GIVEN=1
            [[ -n $OUTDIR ]] ||
                usage_error "-o is empty. Give an output directory." ;;
        h)  usage
            exit 0 ;;
        :)  usage_error "option -$OPTARG needs a value. Add it and rerun." ;;
        *)  usage_error "unknown option -$OPTARG. Use the options listed below." ;;
    esac
done
shift $((OPTIND - 1))

[[ $THREADS =~ ^[1-9][0-9]{0,3}$ ]] ||
    usage_error "threads must be a whole number from 1 to 9999, not '$THREADS'. Set it with -t."
[[ $LEVEL =~ ^([1-9]|1[0-2])$ ]] ||
    usage_error "compression level must be 1 to 12, not '$LEVEL'. Set it with -c."
[[ $# -ge 1 ]] ||
    usage_error "no R1 file given. Add the path of the R1 FASTQ file."
[[ $# -le 2 ]] ||
    usage_error "too many arguments. Give R1 and optionally R2, after all options."
for arg in "$@"; do
    [[ -n $arg ]] ||
        usage_error "empty file name. Give the path of the FASTQ file."
    [[ $arg != -* ]] ||
        usage_error "'$arg' comes after a file name. Put all options before R1."
done

# ---------------------------------------------------------------------------
# Input files
# ---------------------------------------------------------------------------

# Make paths absolute by prefix only, so that symlinks are not resolved.
R1=$1
[[ $R1 == /* ]] || R1=$PWD/$R1
R1_NAME=${R1##*/}

if [[ $# -eq 2 ]]; then
    R2=$2
    [[ $R2 == /* ]] || R2=$PWD/$R2
else
    [[ $R1_NAME == *_R1_* ]] ||
        die "cannot infer R2: no _R1_ in the file name $R1_NAME. Give the R2 file as the second argument."
    R2=${R1%/*}/${R1_NAME%_R1_*}_R2_${R1_NAME##*_R1_}
    [[ -e $R2 ]] ||
        die "inferred R2 file not found: $R2. Give the R2 file as the second argument."
fi
R2_NAME=${R2##*/}

for file in "$R1" "$R2"; do
    [[ -e $file ]] || die "file not found: $file. Check the path."
    [[ -f $file ]] || die "not a regular file: $file. Give a FASTQ file."
    [[ -r $file ]] || die "cannot read $file. Check its permissions."
    [[ $file == *.fastq.gz || $file == *.fq.gz ]] ||
        die "file name does not end in .fastq.gz or .fq.gz: $file. Give a gzip-compressed FASTQ file."
done
[[ ! $R1 -ef $R2 ]] ||
    die "R1 and R2 are the same file: $R1. Give two different files."
[[ $R1_NAME != "$R2_NAME" ]] ||
    die "R1 and R2 have the same file name, $R1_NAME, so their outputs would collide. Rename or link one of them."

# ---------------------------------------------------------------------------
# Output files
# ---------------------------------------------------------------------------

if [[ -z $OUTDIR_GIVEN ]]; then
    # -s removes . and .. from the path without resolving symlinks.
    r1_dir=$(dirname "$(realpath -s -- "$R1")")
    [[ $r1_dir/ == */FASTQ/* ]] ||
        die "no directory named FASTQ in the path $r1_dir, so there is no default output directory. Give one with -o OUTDIR."
    below=$r1_dir/
    below=${below##*/FASTQ/}
    OUTDIR=$PWD/FASTQ/$below
fi
[[ $OUTDIR == /* ]] || OUTDIR=$PWD/$OUTDIR
while [[ $OUTDIR == */ && $OUTDIR != / ]]; do
    OUTDIR=${OUTDIR%/}
done

STEM=${R1_NAME%.gz}
STEM=${STEM%.fastq}
STEM=${STEM%.fq}
# Remove the last _R1, but not the start of a longer number such as _R10.
if [[ $STEM =~ ^(.*)_R1([^0-9].*)?$ ]]; then
    STEM=${BASH_REMATCH[1]}${BASH_REMATCH[2]}
fi

OUT_R1=$OUTDIR/$R1_NAME
OUT_R2=$OUTDIR/$R2_NAME
TMP_R1=$OUTDIR/.partial.$R1_NAME
TMP_R2=$OUTDIR/.partial.$R2_NAME
REPORT=$OUTDIR/$STEM.rmAdapt
SUMMARY=$REPORT.summary.tsv
METRICS=$REPORT.metrics.tsv
JSON=$REPORT.json
DONE=$REPORT.DONE
TMP_DONE=$OUTDIR/.partial.$STEM.rmAdapt.DONE

for out in "$OUT_R1" "$OUT_R2"; do
    if [[ $out -ef $R1 || $out -ef $R2 ]]; then
        die "the output file would be the input file: $out. Give another directory with -o OUTDIR."
    fi
done
# A failed run leaves its log, metrics and JSON. Those do not block a rerun.
# The summary is written only after every check passes, and the DONE file only
# after a successful run, so both do.
for out in "$OUT_R1" "$OUT_R2" "$SUMMARY" "$DONE"; do
    if [[ -e $out || -L $out ]]; then
        die "output file already exists: $out. Nothing was changed. Move it away or give another directory with -o OUTDIR."
    fi
done
for out in "$TMP_R1" "$TMP_R2" "$TMP_DONE"; do
    if [[ -e $out || -L $out ]]; then
        die "partial output file already exists: $out. Another run may be writing it. If none is, remove that file and rerun."
    fi
done

# ---------------------------------------------------------------------------
# chelae binary, scratch directory, free space
# ---------------------------------------------------------------------------

[[ -f $CHELAE && -x $CHELAE ]] ||
    die "chelae not found or not executable: $CHELAE. Run install_chelae.sh or set CHELAE to the binary."
version=$("$CHELAE" --version 2>&1) ||
    die "'$CHELAE --version' failed: $version. Run install_chelae.sh or set CHELAE to a working binary."
[[ $version == "chelae $CHELAE_VERSION" ]] ||
    die "chelae $CHELAE_VERSION is required, but $CHELAE reports '$version'. Set CHELAE to the $CHELAE_VERSION binary."

trap cleanup EXIT
trap 'on_signal TERM 143' TERM
trap 'on_signal INT 130' INT
trap 'on_signal HUP 129' HUP

# The process id in the file names keeps apart runs that share a SLURM job.
SCRATCH=/localscratch/soccin/rmAdapt/${SLURM_JOB_ID:-$$}
ADAPTERS=$SCRATCH/adapters.$$.fa
DETECT_LOG=$SCRATCH/detect.$$.log
GZIP_ERR=$SCRATCH/gzip.$$.err
LENGTHS=$SCRATCH/lengths.$$.txt
SCRATCH_FILES=("$ADAPTERS" "$DETECT_LOG" "$GZIP_ERR" "$LENGTHS")
# Retry: a run that is ending can remove the directory before the touch.
for _ in 1 2 3 4 5; do
    mkdir -p -- "$SCRATCH" || break
    if touch -- "$DETECT_LOG" 2>/dev/null; then
        break
    fi
done
[[ -f $DETECT_LOG ]] ||
    die "cannot write to the scratch directory $SCRATCH. Check that /localscratch is mounted and not full on $(hostname)."
export TMPDIR=$SCRATCH

# OUTDIR may not exist yet, so ask about its nearest existing parent.
parent=$OUTDIR
while [[ ! -d $parent ]]; do
    parent=$(dirname "$parent")
done
input_bytes=$(($(stat -L -c %s -- "$R1") + $(stat -L -c %s -- "$R2")))
free_bytes=$(df -B1 --output=avail -- "$parent" | tail -n 1 | tr -d ' ') || free_bytes=
if [[ $free_bytes =~ ^[0-9]+$ && $free_bytes -lt $input_bytes ]]; then
    warn "free space for $OUTDIR is $free_bytes bytes, less than the $input_bytes bytes of input. The run may fail."
fi

# ---------------------------------------------------------------------------
# Read length
# ---------------------------------------------------------------------------

read_length "$R1"
r1_len=$READ_LEN
read_length "$R2"
[[ $r1_len -eq $READ_LEN ]] ||
    die "R1 reads are $r1_len bp and R2 reads are $READ_LEN bp. This method needs the same length in both files. Check that the files are a pair."

# ---------------------------------------------------------------------------
# Adapter option
# ---------------------------------------------------------------------------

adapter_warning=
if [[ -n $KIT ]]; then
    ADAPTER_SOURCE=user
else
    if ! run_logged "$DETECT_LOG" "$CHELAE" detect -i "$R1" "$R2" -o "$ADAPTERS"; then
        cat "$DETECT_LOG" >&2
        # These are the three messages chelae 0.3.0 has for too little adapter.
        # Any other error, such as a damaged file, is not about the kit.
        grep -qE 'No usable PE adapter detections|usable detections after scanning|No adapter reached' "$DETECT_LOG" ||
            die "chelae detect failed on $R1 and $R2. Read its message above, fix the input files and rerun."
        REPORTED=1
        {
            printf '\nERROR: could not identify the adapter kit from the first 1,000,000 pairs of\n'
            printf '  %s\n' "$R1"
            printf 'Too few pairs contain adapter for chelae detect to name a kit.\n'
            printf 'Rerun with the kit given, for example:\n'
            printf '  rmAdapt.sh -k truseq'
            [[ -z $OUTDIR_GIVEN ]] || printf ' -o %q' "$OUTDIR"
            printf ' %q' "$R1"
            [[ $# -eq 1 ]] || printf ' %q' "$R2"
            printf '\nKits: truseq, nextera, small-rna, aviti, mgi\n\n'
            usage
        } >&2
        exit 1
    fi

    # Kit lines look like "R1: truseq (exact) ...". Print the kit of each mate.
    kit_of() {
        sed -nE "s/^.*[[:space:]]$1: ([a-z0-9-]+) \((exact|fuzzy)\).*$/\1/p" "$DETECT_LOG"
    }
    # Several kits for one mate become "a,b", which is not a kit name.
    kit_r1=$(kit_of R1 | paste -sd ,)
    kit_r2=$(kit_of R2 | paste -sd ,)
    if [[ -n $kit_r1 && $kit_r1 == "$kit_r2" && " ${KITS[*]} " == *" $kit_r1 "* ]]; then
        KIT=$kit_r1
        ADAPTER_SOURCE=detected_kit
    else
        ADAPTER_SOURCE=detected_fasta
        [[ -s $ADAPTERS ]] ||
            die "chelae detect wrote no adapter sequences. Rerun with the kit given by -k."
        adapter_warning="the detected adapters do not match one kit (R1: ${kit_r1:-none}, R2: ${kit_r2:-none}). Using the detected sequences, which miss more pairs than a kit. If you know the kit, use -k."
    fi
fi

if [[ -n $KIT ]]; then
    adapter_args=(--kit "$KIT")
    ADAPTER_OPTION="--kit $KIT"
else
    adapter_args=(--adapter-fasta "$ADAPTERS")
    # The FASTA is temporary, so record the sequences.
    ADAPTER_OPTION="--adapter-fasta $(awk '
        /^>/ { printf "%s%s:", (NR > 1 ? "," : ""), substr($1, 2); next }
        { printf "%s", $1 }' "$ADAPTERS")"
fi

# ---------------------------------------------------------------------------
# Run chelae
# ---------------------------------------------------------------------------

mkdir -p -- "$OUTDIR" ||
    die "cannot create the output directory $OUTDIR. Check its permissions or give another with -o."

# Create the partial files without overwriting, so two runs cannot share them.
for out in "$TMP_R1" "$TMP_R2"; do
    (set -o noclobber; : >"$out") ||
        die "cannot create $out. Check the permissions of $OUTDIR and that no other run uses it."
    CREATED+=("$out")
done

command=(
    "$CHELAE" trim
    --threads "$THREADS"
    --inputs "$R1" "$R2"
    --outputs "$TMP_R1" "$TMP_R2"
    "${adapter_args[@]}"
    --trim-polyg 0
    --filter-length "$READ_LEN"
    --compression-level "$LEVEL"
    --metrics "$METRICS"
    --json "$JSON"
)

{
    printf '=== rmAdapt.sh v%s %s on %s, job %s\n' "$RMADAPT_VERSION" "$(date '+%Y-%m-%d %H:%M:%S')" "$(hostname)" "${SLURM_JOB_ID:-none}"
    printf 'script: %s/rmAdapt.sh\n' "$SDIR"
    printf 'chelae: %s (%s)\n' "$CHELAE" "$version"
    printf 'read length: %s\n' "$READ_LEN"
    printf 'adapter option: %s (%s)\n' "$ADAPTER_OPTION" "$ADAPTER_SOURCE"
    if [[ $ADAPTER_SOURCE != user ]]; then
        printf '%s\n' '--- chelae detect'
        cat "$DETECT_LOG"
    fi
    printf '%s\n' '--- chelae trim'
    printf 'command:'
    printf ' %q' "${command[@]}"
    printf '\n'
} >>"$REPORT.log" ||
    die "cannot write $REPORT.log. Check the permissions and free space of $OUTDIR."
LOG=$REPORT.log
[[ -z $adapter_warning ]] || warn "$adapter_warning"

trim_rc=0
run_logged "$LOG" "${command[@]}" || trim_rc=$?
if [[ $trim_rc -ne 0 ]]; then
    tail -n 5 "$LOG" >&2
    die "chelae trim failed with status $trim_rc. The input may be damaged or the mates out of step. Read the log, fix the cause and rerun."
fi

# ---------------------------------------------------------------------------
# Verify
# ---------------------------------------------------------------------------

[[ -s $METRICS ]] ||
    die "chelae wrote no metrics file, so the result cannot be checked. Read the log and rerun."

# Read the metrics by column name.
declare -A metric=()
while IFS=$'\t' read -r name value; do
    metric[$name]=$value
done < <(awk -F '\t' '
    NR == 1 { n = split($0, name, FS) }
    NR == 2 { for (i = 1; i <= n; i++) print name[i] "\t" $i }' "$METRICS")

must_be_zero=(
    reads_filtered_quality reads_filtered_n reads_filtered_low_qual
    bases_trimmed_read_structure bases_trimmed_quality
    bases_trimmed_polyg bases_trimmed_polyx
)
for name in reads_in reads_out reads_filtered_length \
    total_bases_before_r1 total_bases_before_r2 \
    total_bases_after_r1 total_bases_after_r2 "${must_be_zero[@]}"; do
    [[ ${metric[$name]:-} =~ ^(0|[1-9][0-9]*)$ ]] ||
        die "no valid value for '$name' in $METRICS, so the result cannot be checked. Check the chelae version."
done

PAIRS_IN=${metric[reads_in]}
PAIRS_KEPT=${metric[reads_out]}
PAIRS_DISCARDED=$((PAIRS_IN - PAIRS_KEPT))

failed=0
# Compare a metric with its expected value and report a difference.
check() {
    local name=$1 expected=$2 meaning=$3
    if [[ ${metric[$name]} -ne $expected ]]; then
        message "Check failed: $name is ${metric[$name]}, expected $expected. $meaning"
        failed=1
    fi
}
for mate in 1 2; do
    check "total_bases_before_r$mate" $((PAIRS_IN * READ_LEN)) \
        "Not all R$mate input reads are $READ_LEN bp."
    check "total_bases_after_r$mate" $((PAIRS_KEPT * READ_LEN)) \
        "Not all kept R$mate reads are $READ_LEN bp."
done
check reads_filtered_length "$PAIRS_DISCARDED" \
    "Pairs were lost for a reason other than length."
for name in "${must_be_zero[@]}"; do
    check "$name" 0 "chelae applied a filter or trim other than the adapter step."
done
[[ $failed -eq 0 ]] ||
    die "the result failed the checks listed above. No FASTQ output was kept. Use untrimmed FASTQ files with one read length and rerun."
[[ $PAIRS_IN -gt 0 ]] ||
    die "chelae read no pairs. Check the input files."

# ---------------------------------------------------------------------------
# Publish
# ---------------------------------------------------------------------------

PCT=$(awk -v d="$PAIRS_DISCARDED" -v n="$PAIRS_IN" 'BEGIN { printf "%.4f", 100 * d / n }')

# Signals are ignored here so that both files appear, or neither.
trap '' TERM INT HUP

(set -o noclobber; : >"$SUMMARY") ||
    die "cannot create $SUMMARY. Check the free space of $OUTDIR and whether another run created the file, then rerun."
CREATED+=("$SUMMARY")
{
    printf 'stem\tr1\tr2\tread_length\tadapter_option\tadapter_source\tpairs_in\tpairs_kept\tpairs_discarded\tpct_discarded\tchelae_version\n'
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$STEM" "$R1" "$R2" "$READ_LEN" "$ADAPTER_OPTION" "$ADAPTER_SOURCE" \
        "$PAIRS_IN" "$PAIRS_KEPT" "$PAIRS_DISCARDED" "$PCT" "$CHELAE_VERSION"
} >"$SUMMARY" ||
    die "cannot write $SUMMARY. Check the free space of $OUTDIR and rerun."

# mv -n does not overwrite, but may exit 0 when it skips a file.
publish() {
    local from=$1 to=$2
    if ! mv -n -- "$from" "$to" || [[ -e $from ]]; then
        die "cannot rename $from to $to. Check whether another run created the output, then rerun."
    fi
    CREATED+=("$to")
}
publish "$TMP_R1" "$OUT_R1"
publish "$TMP_R2" "$OUT_R2"

# The DONE file is the statement that the run worked, so it comes last.
(set -o noclobber; : >"$TMP_DONE") ||
    die "cannot create $TMP_DONE. Check the free space of $OUTDIR and rerun."
CREATED+=("$TMP_DONE")
{
    printf 'SUCCESS: rmAdapt.sh v%s finished and all checks passed\n' "$RMADAPT_VERSION"
    printf 'Date: %s\n' "$(date '+%Y-%m-%d %H:%M:%S')"
    printf 'Job: %s\n' "${SLURM_JOB_ID:-none}"
    printf 'R1: %s\n' "$R1"
    printf 'R2: %s\n' "$R2"
    printf 'Pairs in: %s\n' "$PAIRS_IN"
    printf 'Pairs kept: %s\n' "$PAIRS_KEPT"
} >"$TMP_DONE" ||
    die "cannot write $TMP_DONE. Check the free space of $OUTDIR and rerun."
publish "$TMP_DONE" "$DONE"
FINISHED=1

if [[ $((PAIRS_DISCARDED * 100)) -gt $((WARN_PCT * PAIRS_IN)) ]]; then
    warn "$PCT percent of pairs were discarded, more than $WARN_PCT. Check that the kit is right for this library."
fi

{
    printf 'Adapter option:   %s (%s)\n' "$ADAPTER_OPTION" "$ADAPTER_SOURCE"
    printf 'Pairs in:         %s\n' "$PAIRS_IN"
    printf 'Pairs kept:       %s\n' "$PAIRS_KEPT"
    printf 'Pairs discarded:  %s (%s%%)\n' "$PAIRS_DISCARDED" "$PCT"
    printf 'Output directory: %s\n' "$OUTDIR"
    printf 'SUCCESS: %s\n' "$DONE"
} | tee -a "$LOG"
