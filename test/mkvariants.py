"""Make small FASTQ variants of the simulated pairs for the failure tests.

Usage: mkvariants.py IN_R1 IN_R2 PROJECT_DIR OUTSIDE_DIR

Variants that already exist are skipped. Existing files are never overwritten.
"""

import gzip
import os
import sys
from collections.abc import Callable, Iterator

READ_LEN = 150
N_PAIRS = 200_000
N_OUTSIDE = 10_000
DESYNC_AT = 100_000
Record = tuple[str, str, str]
Pair = tuple[Record | None, Record | None]


def records(path: str, limit: int) -> Iterator[Record]:
    """Yield the first records of a gzipped FASTQ.

    Args:
        path: Gzipped FASTQ path.
        limit: Maximum number of records to yield.

    Yields:
        Header, sequence and quality lines without newlines.
    """
    with gzip.open(path, "rt") as handle:
        for count, head in enumerate(handle):
            if count >= limit:
                return
            seq = next(handle).rstrip("\n")
            next(handle)
            yield head.rstrip("\n"), seq, next(handle).rstrip("\n")


def fastq(record: Record) -> str:
    """Format one record.

    Args:
        record: Header, sequence and quality.

    Returns:
        Four FASTQ lines.
    """
    return f"{record[0]}\n{record[1]}\n+\n{record[2]}\n"


def is_clean(record: Record) -> bool:
    """Tell whether a pair has no adapter.

    Args:
        record: Either mate; the insert size is the last field of its id.

    Returns:
        True if the insert is at least as long as the read.
    """
    return int(record[0].split()[0].rsplit(":", 1)[1]) >= READ_LEN


def same(index: int, r1: Record, r2: Record) -> Pair:
    """Return the pair unchanged."""
    return r1, r2


def clean(index: int, r1: Record, r2: Record) -> Pair:
    """Return the pair only if it has no adapter."""
    return (r1, r2) if is_clean(r1) else (None, None)


def mixed(index: int, r1: Record, r2: Record) -> Pair:
    """Cut every 500th R1 to 140 bp after the first 50,000 pairs."""
    if index >= 50_000 and index % 500 == 0:
        return (r1[0], r1[1][:140], r1[2][:140]), r2
    return r1, r2


def npolyg(index: int, r1: Record, r2: Record) -> Pair:
    """Give some clean pairs a poly-G end, N bases or all-G reads.

    The R1 header of each changed pair ends in POLYG, NBASE or ALLG.
    """
    kind = index % 100
    if kind > 2 or not is_clean(r1):
        return r1, r2
    if kind == 0:
        return ((r1[0] + " POLYG", r1[1], r1[2]),
                (r2[0], r2[1][:110] + "G" * 40, r2[2]))
    if kind == 1:
        seq = list(r1[1])
        for pos in (0, 37, 74, 111, 149):
            seq[pos] = "N"
        return (r1[0] + " NBASE", "".join(seq), r1[2]), r2
    return ((r1[0] + " ALLG", "G" * READ_LEN, r1[2]),
            (r2[0], "G" * READ_LEN, r2[2]))


def r2short(index: int, r1: Record, r2: Record) -> Pair:
    """Cut every R2 to 100 bp."""
    return r1, (r2[0], r2[1][:100], r2[2][:100])


def desync(index: int, r1: Record, r2: Record) -> Pair:
    """Leave out one R2 record in the middle of the file."""
    return r1, None if index == DESYNC_AT else r2


def make(
    inputs: tuple[str, str],
    outputs: tuple[str, str],
    limit: int,
    change: Callable[[int, Record, Record], Pair],
    r2_fraction: float = 1.0,
) -> None:
    """Write one variant, unless it already exists.

    Args:
        inputs: Simulated R1 and R2.
        outputs: R1 and R2 of the variant.
        limit: Number of input pairs to read.
        change: Function that returns the records to write for a pair.
        r2_fraction: Fraction of the R2 gzip bytes to keep.

    Raises:
        FileExistsError: If only one mate, or a partial file, exists.
    """
    present = [os.path.lexists(path) for path in outputs]
    if all(present):
        print(f"exists, skipped: {outputs[0]}")
        return
    if any(present):
        raise FileExistsError(f"only one mate exists: {outputs}")
    os.makedirs(os.path.dirname(outputs[0]), exist_ok=True)
    partial = [f"{path}.partial" for path in outputs]
    written = [0, 0]
    with (gzip.open(partial[0], "xt", compresslevel=1) as out1,
          gzip.open(partial[1], "xt", compresslevel=1) as out2):
        pairs = zip(records(inputs[0], limit), records(inputs[1], limit))
        for index, (r1, r2) in enumerate(pairs):
            for mate, record in enumerate(change(index, r1, r2)):
                if record:
                    (out1, out2)[mate].write(fastq(record))
                    written[mate] += 1
    if r2_fraction < 1:
        os.truncate(partial[1], int(os.path.getsize(partial[1]) * r2_fraction))
    for source, path in zip(partial, outputs):
        os.rename(source, path)
    print(f"made: {outputs[0]} (R1 {written[0]}, R2 {written[1]} records)")


def main() -> None:
    """Write every variant that is missing."""
    inputs = (sys.argv[1], sys.argv[2])
    project, outside = sys.argv[3], sys.argv[4]
    variants = {
        "clean": clean,
        "mixed": mixed,
        "npolyg": npolyg,
        "r2short": r2short,
        "trunc": same,
        "desync": desync,
    }
    for name, change in variants.items():
        stem = f"{project}/Sample_{name}/{name}_S1_L001"
        make(inputs, (f"{stem}_R1_001.fastq.gz", f"{stem}_R2_001.fastq.gz"),
             N_PAIRS, change, 0.6 if name == "trunc" else 1.0)
    stem = f"{project}/Sample_noR1name/reads"
    make(inputs, (f"{stem}_1.fastq.gz", f"{stem}_2.fastq.gz"), N_PAIRS, same)
    stem = f"{outside}/outside_S1_L001"
    make(inputs, (f"{stem}_R1_001.fastq.gz", f"{stem}_R2_001.fastq.gz"),
         N_OUTSIDE, same)


if __name__ == "__main__":
    main()
