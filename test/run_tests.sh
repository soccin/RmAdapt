#!/bin/bash
# Run rmAdapt.sh on the simulated data and check the results.
# Test numbers are those of the plan, section 9 (tests 1 to 10d).
# Test 11 checks checkSlurmRuns.sh, test 12 qcReport.sh.
#
# Usage: run_tests.sh DATA_DIR [WORK_DIR]
#   DATA_DIR  made by make_test_data.sh; only read
#   WORK_DIR  default: a new directory in /localscratch/soccin/rmAdapt/tests/
#
# Each run has its own directory and log (<name>/, <name>.out) in WORK_DIR.
# Exit status is 0 if every test passed, 1 if any failed.

set -euo pipefail

THREADS=4
JOB_SCRATCH=/localscratch/soccin/rmAdapt

if [[ $# -lt 1 || $# -gt 2 ]]; then
    echo "Usage: $(basename "$0") DATA_DIR [WORK_DIR]" >&2
    exit 2
fi

SDIR=$(dirname "$(readlink -f "$0")")
REPO=$(dirname "$SDIR")
SCRIPT=$REPO/rmAdapt.sh
DATA=$(realpath -s "$1")
WORK=$(realpath -ms "${2:-$JOB_SCRATCH/tests/$(date +%Y%m%d_%H%M%S)_$$}")

PROJECT=$DATA/FASTQ/SIM_RUN/Project_SIM
WGS1=$PROJECT/Sample_wgs/wgs_S1_L001_R1_001.fastq.gz
WGS2=$PROJECT/Sample_wgs/wgs_S1_L001_R2_001.fastq.gz
OUTSIDE1=$DATA/no_fastq_dir/outside_S1_L001_R1_001.fastq.gz
OUTSIDE2=$DATA/no_fastq_dir/outside_S1_L001_R2_001.fastq.gz

for dir in "$REPO" "$DATA"; do
    if [[ $(realpath -m "$WORK")/ == "$(realpath "$dir")"/* ]]; then
        echo "ERROR: WORK_DIR must not be inside $dir" >&2
        exit 2
    fi
done
if [[ ! -x $SCRIPT ]]; then
    echo "ERROR: $SCRIPT is missing or not executable" >&2
    exit 1
fi
for file in "$WGS1" "$WGS2" "$OUTSIDE1" "$OUTSIDE2"; do
    if [[ ! -r $file ]]; then
        echo "ERROR: $file is missing; run make_test_data.sh first" >&2
        exit 1
    fi
done

mkdir -p "$WORK"
mkdir "$WORK/tmp"
export TMPDIR=$WORK/tmp

N_PASS=0
N_FAIL=0
REASONS=()

# ---- helpers ---------------------------------------------------------------

# Record a failed check of the current test.
bad() {
    REASONS+=("$1")
}

# Print PASS or FAIL for the current test and start the next one.
report() {
    local id=$1 text=$2 reasons
    if [[ ${#REASONS[@]} -eq 0 ]]; then
        echo "PASS  $id  $text"
        N_PASS=$((N_PASS + 1))
    else
        reasons=$(printf '; %s' "${REASONS[@]}")
        echo "FAIL  $id  $text: ${reasons:2}"
        N_FAIL=$((N_FAIL + 1))
    fi
    REASONS=()
}

# Run rmAdapt.sh in WORK/<name>. Sets RC, RUN (directory) and OUT (log file).
# The inherited SLURM_JOB_ID is removed, so the job scratch directory is named
# after the process and is not shared with another run in the same allocation.
run() {
    local name=$1 pid
    shift
    RUN=$WORK/$name
    OUT=$WORK/$name.out
    mkdir -p "$RUN"
    (
        cd "$RUN"
        exec env -u SLURM_JOB_ID -u CHELAE "$SCRIPT" -t "$THREADS" "$@"
    ) >"$OUT" 2>&1 &
    pid=$!
    RC=0
    wait "$pid" || RC=$?
    if [[ -e $JOB_SCRATCH/$pid ]]; then
        bad "$name left its scratch directory $JOB_SCRATCH/$pid"
    fi
}

# Print one column of a one-row TSV, chosen by its header name.
column() {
    awk -F '\t' -v name="$2" '
        NR == 1 { for (i = 1; i <= NF; i++) if ($i == name) col = i }
        NR == 2 && col { print $col }' "$1"
}

# Count the records of a gzipped FASTQ.
count_reads() {
    zcat "$1" | awk 'END { print NR / 4 }'
}

# List FASTQ and partial files below a directory.
fastq_files() {
    find "$1" -name '*.fastq.gz' -o -name '.partial.*'
}

# Checksums of all files below a directory.
checksums() {
    find "$1" -type f -print0 | sort -z | xargs -0 -r sha256sum
}

# Check that the log contains a fixed string.
expect_text() {
    grep -qF -- "$1" "$OUT" || bad "output does not contain '$1'"
}

# Check a successful run: exit status, files and counts.
# Arguments: output directory, R1 name, R2 name, stem, pairs in, pairs kept.
expect_ok() {
    local dir=$1 r1=$2 r2=$3 stem=$4 want_in=$5 want_kept=$6
    local summary=$1/$4.rmAdapt.summary.tsv file mate got want
    if [[ $RC -ne 0 ]]; then
        bad "exit status $RC, expected 0: $(grep -m 1 'ERROR' "$OUT" || true)"
        return
    fi
    for file in "$r1" "$r2" "$stem".rmAdapt.{summary.tsv,metrics.tsv,json,log,DONE}; do
        if [[ ! -s $dir/$file ]]; then
            bad "missing or empty output $file"
            return
        fi
    done
    if [[ -n $(find "$dir" -name '.partial.*') ]]; then
        bad "partial files left in $dir"
    fi
    while read -r name want; do
        got=$(column "$summary" "$name")
        [[ $got == "$want" ]] || bad "$name is '$got', expected $want"
    done <<EOF
read_length 150
pairs_in $want_in
pairs_kept $want_kept
pairs_discarded $((want_in - want_kept))
chelae_version 0.3.0
EOF
    for mate in "$r1" "$r2"; do
        got=$(count_reads "$dir/$mate")
        [[ $got == "$want_kept" ]] || bad "$mate has $got reads, expected $want_kept"
    done
}

# Check a failed run: exit status, ERROR message, no FASTQ in the directory.
# Argument: expected status, or "any" for any non-zero status.
expect_fail() {
    local want=$1 left
    if [[ $RC -eq 0 ]]; then
        bad "exit status 0, expected a failure"
    elif [[ $want != any && $RC -ne $want ]]; then
        bad "exit status $RC, expected $want"
    fi
    expect_text "ERROR:"
    left=$(fastq_files "$RUN")
    [[ -z $left ]] || bad "FASTQ files left: ${left//$'\n'/ }"
}

# Check the kit columns of a summary file.
expect_kit() {
    local got
    got=$(column "$1" adapter_option)
    [[ $got == *truseq* ]] || bad "adapter_option is '$got', expected truseq"
    got=$(column "$1" adapter_source)
    [[ $got == "$2" ]] || bad "adapter_source is '$got', expected $2"
}

# Check that two output directories hold the same reads.
expect_same_reads() {
    local name
    for name in "${WGS1##*/}" "${WGS2##*/}"; do
        cmp -s <(zcat "$1/$name") <(zcat "$2/$name") ||
            bad "$name differs from test 1"
    done
}

# Path of one mate of a variant.
variant() {
    echo "$PROJECT/Sample_$1/$1_S1_L001_R$2_001.fastq.gz"
}

# ---- tests -----------------------------------------------------------------

echo "Script: $SCRIPT"
echo "Data:   $DATA"
echo "Work:   $WORK"
data_state=$(find "$DATA" -printf '%p %s %T@\n' | sort)

WGS_NAMES=("${WGS1##*/}" "${WGS2##*/}" wgs_S1_L001_001)

# 1: detection on, compared with the simulated truth.
run t01 -o "$WORK/t01/out" "$WGS1" "$WGS2"
expect_ok "$RUN/out" "${WGS_NAMES[@]}" 1000000 947047
if [[ ${#REASONS[@]} -eq 0 ]]; then
    expect_kit "$RUN/out/wgs_S1_L001_001.rmAdapt.summary.tsv" detected_kit
    score=$(python3 "$SDIR/score.py" t01 "$WGS1" "$WGS2" \
        "$RUN/out/${WGS1##*/}" "$RUN/out/${WGS2##*/}")
    echo "$score" >"$WORK/t01.score"
    for want in missed=3/52951 clean_lost=5/947049 altered=0 unmatched_tail=False; do
        [[ " $score " == *" $want "* ]] || bad "score is not $want: $score"
    done
fi
report 1 "1M pairs, kit detected"

# 2: kit given.
run t02 -k truseq -o "$WORK/t02/out" "$WGS1" "$WGS2"
expect_ok "$RUN/out" "${WGS_NAMES[@]}" 1000000 947047
if [[ ${#REASONS[@]} -eq 0 ]]; then
    expect_kit "$RUN/out/wgs_S1_L001_001.rmAdapt.summary.tsv" user
    expect_same_reads "$WORK/t01/out" "$RUN/out"
fi
report 2 "1M pairs, -k truseq"

# 3: no adapter pairs, so the kit cannot be identified; then with -k.
clean1=$(variant clean 1)
clean2=$(variant clean 2)
run t03_detect "$clean1" "$clean2"
expect_fail 1
expect_text "ERROR: could not identify the adapter kit"
expect_text "rmAdapt.sh [-k KIT]"
report 3 "no adapter pairs, detection stops"

n_clean=$(count_reads "$clean1")
run t03_kit -k truseq -o "$WORK/t03_kit/out" "$clean1" "$clean2"
expect_ok "$RUN/out" "${clean1##*/}" "${clean2##*/}" clean_S1_L001_001 \
    "$n_clean" "$n_clean"
report 3 "no adapter pairs, -k truseq keeps all $n_clean"

# 4: short R1 reads after the early length check. The metrics file shows that
# chelae trim ran, so the failure is the check after the run.
run t04 -k truseq -o "$WORK/t04/out" "$(variant mixed 1)" "$(variant mixed 2)"
expect_fail 1
[[ -s $RUN/out/mixed_S1_L001_001.rmAdapt.metrics.tsv ]] ||
    bad "no metrics file, so the run stopped before the base check"
report 4 "some R1 reads 140 bp, input-base check"

# 5: R1 and R2 lengths differ; must stop before chelae trim.
run t05 -k truseq -o "$WORK/t05/out" "$(variant r2short 1)" "$(variant r2short 2)"
expect_fail 1
grep -qi 'length' "$OUT" || bad "message does not mention length"
[[ ! -e $RUN/out/r2short_S1_L001_001.rmAdapt.metrics.tsv ]] ||
    bad "chelae trim was run"
report 5 "R1 150 bp, R2 100 bp"

# 6 and 7: damaged R2, with the kit given and with detection.
for spec in "6 trunc" "7 desync"; do
    read -r id name <<<"$spec"
    for mode in kit detect; do
        options=()
        [[ $mode == detect ]] || options=(-k truseq)
        run "t0${id}_$mode" "${options[@]}" -o "$WORK/t0${id}_$mode/out" \
            "$(variant "$name" 1)" "$(variant "$name" 2)"
        expect_fail 1
        report "$id" "$name R2, $mode"
    done
done

# 8: existing files are not overwritten or removed.
run t08 -k truseq -o "$WORK/t08/out" "$OUTSIDE1" "$OUTSIDE2"
[[ $RC -eq 0 ]] || bad "first run failed with exit status $RC"
before=$(checksums "$WORK/t08")
run t08 -k truseq -o "$WORK/t08/out" "$OUTSIDE1" "$OUTSIDE2"
[[ $RC -ne 0 ]] || bad "second run did not stop"
expect_text "ERROR:"
[[ $(checksums "$WORK/t08") == "$before" ]] || bad "existing files changed"
report 8 "rerun into the same directory"

for name in "${OUTSIDE1##*/}" "${OUTSIDE2##*/}" \
    ".partial.${OUTSIDE1##*/}" ".partial.${OUTSIDE2##*/}"; do
    dir=t08_$(tr '.' '_' <<<"$name")
    mkdir -p "$WORK/$dir/out"
    echo "do not touch" >"$WORK/$dir/out/$name"
    run "$dir" -k truseq -o "$WORK/$dir/out" "$OUTSIDE1" "$OUTSIDE2"
    [[ $RC -ne 0 ]] || bad "did not stop"
    expect_text "ERROR:"
    [[ $(cat "$WORK/$dir/out/$name" 2>&1) == "do not touch" ]] ||
        bad "$name was changed or removed"
    [[ $(fastq_files "$WORK/$dir" | wc -l) -eq 1 ]] || bad "other FASTQ files written"
    report 8 "only $name exists"
done

# 9: N bases, poly-G ends and all-G reads must not cause a discard.
poly1=$(variant npolyg 1)
run t09 -k truseq -o "$WORK/t09/out" "$poly1" "$(variant npolyg 2)"
n_marked=0
if [[ $RC -ne 0 ]]; then
    bad "exit status $RC, expected 0: $(grep -m 1 'ERROR' "$OUT" || true)"
else
    zcat "$poly1" | awk 'NR % 4 == 1 && / (POLYG|NBASE|ALLG)$/ { print $1 }' |
        sort >"$WORK/t09.marked"
    zcat "$RUN/out/${poly1##*/}" | awk 'NR % 4 == 1 { print $1 }' |
        sort >"$WORK/t09.kept"
    n_marked=$(wc -l <"$WORK/t09.marked")
    n_lost=$(comm -23 "$WORK/t09.marked" "$WORK/t09.kept" | wc -l)
    [[ $n_marked -eq 5674 ]] || bad "$n_marked marked pairs in the input, expected 5674"
    [[ $n_lost -eq 0 ]] || bad "$n_lost of $n_marked marked pairs were discarded"
fi
report 9 "N bases and poly-G, $n_marked marked pairs"

# 10: lint every bash script in the repository.
shellcheck=$(command -v shellcheck || echo "$HOME/.local/bin/shellcheck")
n_sh=0
while IFS= read -r -d '' file; do
    n_sh=$((n_sh + 1))
    bash -n "$file" >>"$WORK/t10.out" 2>&1 || bad "bash -n: ${file#"$REPO"/}"
    "$shellcheck" "$file" >>"$WORK/t10.out" 2>&1 || bad "shellcheck: ${file#"$REPO"/}"
done < <(find "$REPO" -name '*.sh' -not -path '*/.git/*' -print0)
report 10 "shellcheck and bash -n on $n_sh scripts"

# 10a: R2 inferred from the R1 name.
run t10a -o "$WORK/t10a/out" "$WGS1"
expect_ok "$RUN/out" "${WGS_NAMES[@]}" 1000000 947047
[[ ${#REASONS[@]} -gt 0 ]] || expect_same_reads "$WORK/t01/out" "$RUN/out"
report 10a "R2 omitted"

# Only the last _R1_ of the file name is replaced, and none in the directory.
links=$WORK/inputs/Sample_R1_x
mkdir -p "$links"
ln -s "$OUTSIDE1" "$links/a_R1_b_R1_001.fastq.gz"
ln -s "$OUTSIDE2" "$links/a_R1_b_R2_001.fastq.gz"
run t10a_last -k truseq -o "$WORK/t10a_last/out" "$links/a_R1_b_R1_001.fastq.gz"
[[ $RC -eq 0 ]] || bad "exit status $RC, expected 0: $(grep -m 1 'ERROR' "$OUT" || true)"
[[ -s $RUN/out/a_R1_b_R2_001.fastq.gz ]] || bad "no output for a_R1_b_R2_001.fastq.gz"
report 10a "R2 omitted, several _R1_ in the path"

# 10b: R2 cannot be inferred.
reads=$PROJECT/Sample_noR1name
run t10b_name -k truseq -o "$WORK/t10b_name/out" "$reads/reads_1.fastq.gz"
expect_fail any
expect_text "reads_1.fastq.gz"
report 10b "R2 omitted, no _R1_ in the name"

run t10b_explicit -k truseq "$reads/reads_1.fastq.gz" "$reads/reads_2.fastq.gz"
if [[ $RC -eq 0 ]]; then
    out=$RUN/FASTQ/SIM_RUN/Project_SIM/Sample_noR1name
    n_kept=$(column "$out/reads_1.rmAdapt.summary.tsv" pairs_kept || true)
    expect_ok "$out" reads_1.fastq.gz reads_2.fastq.gz reads_1 200000 "${n_kept:-0}"
else
    bad "exit status $RC, expected 0: $(grep -m 1 'ERROR' "$OUT" || true)"
fi
report 10b "no _R1_ in the name, R2 given"

ln -s "$OUTSIDE1" "$links/alone_R1_001.fastq.gz"
run t10b_missing -k truseq -o "$WORK/t10b_missing/out" "$links/alone_R1_001.fastq.gz"
expect_fail any
expect_text "alone_R2_001.fastq.gz"
report 10b "R2 omitted, file missing"

# 10c: default output directory.
run t10c "$WGS1"
expect_ok "$RUN/FASTQ/SIM_RUN/Project_SIM/Sample_wgs" "${WGS_NAMES[@]}" 1000000 947047
report 10c "default OUTDIR"

# The last FASTQ component counts, and a linked directory keeps its name.
mkdir -p "$WORK/inputs/FASTQ/old/FASTQ/run"
ln -s "$DATA/no_fastq_dir" "$WORK/inputs/FASTQ/old/FASTQ/run/linked"
run t10c_last -k truseq "$WORK/inputs/FASTQ/old/FASTQ/run/linked/${OUTSIDE1##*/}"
[[ $RC -eq 0 ]] || bad "exit status $RC, expected 0: $(grep -m 1 'ERROR' "$OUT" || true)"
[[ -s $RUN/FASTQ/run/linked/${OUTSIDE1##*/} ]] || bad "no output in FASTQ/run/linked"
report 10c "default OUTDIR, two FASTQ components and a link"

# 10d: no usable default output directory.
run t10d_nofastq -k truseq "$OUTSIDE1" "$OUTSIDE2"
expect_fail any
expect_text "-o"
report 10d "no FASTQ component"

same=$WORK/t10d_same/FASTQ/a/b
mkdir -p "$same"
cp "$OUTSIDE1" "$OUTSIDE2" "$same/"
before=$(checksums "$WORK/t10d_same")
run t10d_same -k truseq "$same/${OUTSIDE1##*/}"
[[ $RC -ne 0 ]] || bad "exit status 0, expected a failure"
expect_text "ERROR:"
[[ $(checksums "$WORK/t10d_same") == "$before" ]] || bad "files in the input directory changed"
report 10d "output would be the input"

# 11: checkSlurmRuns.sh, with the run logs copied to where SLURM puts them.
# Arguments: script, name of the check, expected status, then script arguments.
# SBATCH_SCRIPT_DIR is wrong on purpose, as in a job of another script.
in_run_dir() {
    local script=$1 want=$3
    OUT=$WORK/$2.out
    shift 3
    RC=0
    (cd "$RUN" && exec env SBATCH_SCRIPT_DIR="$WORK" "$REPO/$script" "$@") \
        >"$OUT" 2>&1 || RC=$?
    [[ $RC -eq $want ]] || bad "exit status $RC, expected $want"
}
mkdir -p "$WORK/t11/SLM"
run t11 -k truseq -o out "$OUTSIDE1" "$OUTSIDE2"
cp "$OUT" "$RUN/SLM/rmAdapt_1.out"
in_run_dir checkSlurmRuns.sh t11_done 0
expect_text "ALL DONE: 1 of 1"
report 11 "checkSlurmRuns.sh, one good run"

run t11 --kit truseq "$WGS1"
cp "$OUT" "$RUN/SLM/rmAdapt_2.out"
in_run_dir checkSlurmRuns.sh t11_failed 1
expect_text "FAILED      $WGS1"
expect_text "NOT DONE: 1 of 2"
report 11 "checkSlurmRuns.sh, one good and one failed run"

printf 'a,%s;%s\nb,%s;%s\n' "$OUTSIDE1" "$OUTSIDE2" "$clean1" "$clean2" >"$RUN/list.csv"
in_run_dir checkSlurmRuns.sh t11_list 1 list.csv
expect_text "MISSING     $clean1"
expect_text "NOT DONE: 1 of 2"
report 11 "checkSlurmRuns.sh, list with a file never run"

# 12: qcReport.sh on the runs of test 11.
# Check that both report files exist, that no table in the HTML has more than
# 6 rows plus header, and that every part named in the Excel file is in it.
expect_report() {
    local rows links
    if [[ ! -s $RUN/rmAdapt_QC.html || ! -s $RUN/rmAdapt_QC.xlsx ]]; then
        bad "missing or empty report"
        return
    fi
    rows=$(awk '/<table/ { n = 0 } /<tr>/ { if (++n > max) max = n }
        END { print max + 0 }' "$RUN/rmAdapt_QC.html")
    [[ $rows -ge 2 && $rows -le 7 ]] || bad "a table in the HTML has $rows rows"
    links=$(python3 - "$RUN/rmAdapt_QC.xlsx" <<'EOF'
import posixpath, re, sys, zipfile
book = zipfile.ZipFile(sys.argv[1])
names = set(book.namelist())
for rels in (n for n in names if n.endswith(".rels")):
    folder = posixpath.dirname(posixpath.dirname(rels))
    for target in re.findall(r'Target="([^"]+)"', book.read(rels).decode()):
        part = posixpath.normpath(posixpath.join(folder, target)).lstrip("/")
        if part not in names:
            print(part)
EOF
    ) || bad "cannot read rmAdapt_QC.xlsx"
    [[ -z $links ]] || bad "parts missing from rmAdapt_QC.xlsx: ${links//$'\n'/ }"
}

in_run_dir qcReport.sh t12_report 0
expect_text "Runs finished:  1 of 2"
expect_report
report 12 "qcReport.sh, one good and one failed run"

before=$(checksums "$RUN")
in_run_dir qcReport.sh t12_again 1
expect_text "already exists"
[[ $(checksums "$RUN") == "$before" ]] || bad "existing files changed"
in_run_dir qcReport.sh t12_force 0 -f
expect_report
report 12 "qcReport.sh, existing report kept, replaced with -f"

# Copies of the good run under eight names; one log names another kit.
good=$RUN/out/outside_S1_L001_001.rmAdapt
RUN=$WORK/t12_many
mkdir -p "$RUN/out"
for i in {1..8}; do
    for ext in summary.tsv metrics.tsv log DONE; do
        sed "s/outside_S1/copy${i}_S1/g" "$good.$ext" \
            >"$RUN/out/copy${i}_S1_L001_001.rmAdapt.$ext"
    done
done
sed -i -E 's/(read-throughs among the first [0-9,]+ pairs:) [^;]+;/\1 truseq 1, nextera 99;/' \
    "$RUN/out/copy8_S1_L001_001.rmAdapt.log"
in_run_dir qcReport.sh t12_many 0
expect_text "Runs finished:  8 of 8"
expect_text "To check:       Adapter kit"
expect_report
report 12 "qcReport.sh, eight samples, one with another kit"

[[ $(find "$DATA" -printf '%p %s %T@\n' | sort) == "$data_state" ]] ||
    bad "files in $DATA changed"
report data "DATA_DIR unchanged"

echo "Total: $((N_PASS + N_FAIL)) checks, $N_PASS passed, $N_FAIL failed"
[[ $N_FAIL -eq 0 ]]
