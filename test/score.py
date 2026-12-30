"""Score discard-mode output against the simulated truth.

Usage: score.py LABEL IN_R1 IN_R2 OUT_R1 OUT_R2
"""

import gzip
import sys
from collections import Counter
from collections.abc import Iterator

READ_LEN = 150
BINS = [(1, 2), (3, 5), (6, 10), (11, 22), (23, 144), (145, 150)]


def records(path: str) -> Iterator[tuple[str, str, str]]:
    """Yield the records of a gzipped FASTQ.

    Args:
        path: Gzipped FASTQ path.

    Yields:
        Read id, sequence line and quality line.
    """
    with gzip.open(path, "rt") as fh:
        for head in fh:
            seq = next(fh)
            next(fh)
            yield head.split(None, 1)[0], seq, next(fh)


def tail_bin(name: str) -> str:
    """Find the adapter-length bin of a pair.

    Args:
        name: Read id written by sim.py; its last field is the insert size.

    Returns:
        Bin label, or "clean" if the pair has no adapter.
    """
    tail = max(0, READ_LEN - int(name.rsplit(":", 1)[1]))
    for low, high in BINS:
        if low <= tail <= high:
            return f"{low}-{high}"
    return "clean"


def main() -> None:
    """Print kept and discarded pair counts per adapter-length bin."""
    label, in1, in2, out1, out2 = sys.argv[1:6]
    total, kept = Counter(), Counter()
    changed = 0
    kept_pairs = zip(records(out1), records(out2))
    current = next(kept_pairs, None)
    for r1, r2 in zip(records(in1), records(in2)):
        group = tail_bin(r1[0])
        total[group] += 1
        if current and current[0][0] == r1[0]:
            kept[group] += 1
            changed += current != (r1, r2)
            current = next(kept_pairs, None)
    order = [f"{a}-{b}" for a, b in BINS]
    adapter = sum(total[g] for g in order)
    missed = sum(kept[g] for g in order)
    lost = total["clean"] - kept["clean"]
    cells = " ".join(f"{g}:{kept[g]}/{total[g]}" for g in order)
    # unmatched_tail is True if the output has a pair that is not in the
    # input or is out of order.
    print(f"{label:<18} missed={missed}/{adapter} ({100 * missed / adapter:.3f}%)"
          f" clean_lost={lost}/{total['clean']}"
          f" ({100 * lost / total['clean']:.3f}%)"
          f" altered={changed} unmatched_tail={current is not None}"
          f" | missed by tail bp: {cells}")


if __name__ == "__main__":
    main()
