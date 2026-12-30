"""Simulate paired-end WGS reads with known adapter content.

Usage: sim.py FASTA OUT_R1 OUT_R2 N_PAIRS N_PROC

The insert size is the last field of each read id, so score.py can tell which
pairs contain adapter. The seeds depend on the shard number, so the same
N_PAIRS and N_PROC always give the same reads. Existing files are never
overwritten.
"""

import gzip
import os
import random
import shutil
import sys
from multiprocessing import get_context

READ_LEN = 150
R1_TAIL = ("AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC" "ATCACGAT"
           "ATCTCGTATGCCGTCTTCTGCTTG" + "G" * READ_LEN)
R2_TAIL = ("AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT" "AGCGCTAG"
           "GTGTAGATCTCGGTGGTCGCCGTATCATT" + "G" * READ_LEN)
COMP = str.maketrans("ACGT", "TGCA")
OTHER = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
GENOME = ""


def load_contigs(fasta: str, names: list[str]) -> str:
    """Load contigs from an indexed FASTA as one uppercase string.

    Args:
        fasta: Path to a FASTA with a .fai index beside it.
        names: Contig names to load.

    Returns:
        The concatenated sequence.
    """
    index = {}
    with open(fasta + ".fai") as fh:
        for line in fh:
            name, length, offset, bases, width = line.split("\t")
            index[name] = tuple(map(int, (length, offset, bases, width)))
    parts = []
    with open(fasta, "rb") as fh:
        for name in names:
            length, offset, bases, width = index[name]
            fh.seek(offset)
            raw = fh.read(length + (length // bases + 1) * (width - bases))
            parts.append(raw.replace(b"\n", b"")[:length].upper().decode())
    return "".join(parts)


def draw_insert(rng: random.Random) -> int:
    """Draw an insert size: mostly 350 bp, some short, a few dimers.

    Args:
        rng: Random number generator.

    Returns:
        Insert size in bases.
    """
    u = rng.random()
    if u < 0.005:
        return rng.randint(0, 5)
    if u < 0.10:
        return max(20, int(rng.gauss(150, 35)))
    return max(20, int(rng.gauss(350, 60)))


def add_errors(seq: str, rng: random.Random, mean: float) -> str:
    """Add substitutions, weighted toward the 3' end.

    Args:
        seq: Read sequence of READ_LEN bases.
        rng: Random number generator.
        mean: Mean number of substitutions per read.

    Returns:
        The sequence with substitutions.
    """
    count = 0
    t = rng.expovariate(1.0)
    while t < mean:
        count += 1
        t += rng.expovariate(1.0)
    if not count:
        return seq
    bases = list(seq)
    for _ in range(count):
        pos = int(READ_LEN * max(rng.random(), rng.random()))
        bases[pos] = rng.choice(OTHER[bases[pos]])
    return "".join(bases)


def simulate(job: tuple[int, int, str]) -> tuple[str, str]:
    """Write one shard of read pairs.

    Args:
        job: Shard number, number of pairs, output prefix.

    Returns:
        Paths of the R1 and R2 shards.

    Raises:
        FileExistsError: If a shard file already exists.
    """
    shard, count, prefix = job
    rng = random.Random(1000 + shard)
    paths = (f"{prefix}.{shard}.R1.fq.gz", f"{prefix}.{shard}.R2.fq.gz")
    qual = "F" * READ_LEN
    done = 0
    buf1, buf2 = [], []
    while done < count:
        insert = draw_insert(rng)
        span = max(insert, 1)
        pos = rng.randrange(len(GENOME) - span)
        frag = GENOME[pos:pos + insert]
        if "N" in frag or len(frag.strip("ACGT")) > 0:
            continue
        rev = frag.translate(COMP)[::-1]
        if rng.random() < 0.5:
            frag, rev = rev, frag
        r1 = add_errors((frag + R1_TAIL)[:READ_LEN], rng, 0.6)
        r2 = add_errors((rev + R2_TAIL)[:READ_LEN], rng, 1.0)
        name = f"@sim:{shard}:{done}:{insert}"
        buf1.append(f"{name} 1:N:0:ATCACGAT\n{r1}\n+\n{qual}\n")
        buf2.append(f"{name} 2:N:0:ATCACGAT\n{r2}\n+\n{qual}\n")
        done += 1
    for path, buf in zip(paths, (buf1, buf2)):
        with gzip.open(path, "xt", compresslevel=1) as fh:
            fh.write("".join(buf))
    return paths


def main() -> None:
    """Simulate shards in parallel, join them per mate and remove the shards."""
    global GENOME
    fasta, outputs = sys.argv[1], (sys.argv[2], sys.argv[3])
    pairs, procs = int(sys.argv[4]), int(sys.argv[5])
    for path in outputs:
        if os.path.lexists(path):
            sys.exit(f"ERROR: {path} already exists; nothing was written")
    GENOME = load_contigs(fasta, ["chr1", "chr9", "chr21"])
    prefix = f"{outputs[0]}.shard"
    jobs = [(i, pairs // procs, prefix) for i in range(procs)]
    with get_context("fork").Pool(procs) as pool:
        shards = pool.map(simulate, jobs)
    for mate, path in enumerate(outputs):
        with open(f"{path}.partial", "xb") as out:
            for shard in shards:
                with open(shard[mate], "rb") as fh:
                    shutil.copyfileobj(fh, out)
    for path in outputs:
        os.rename(f"{path}.partial", path)
    for shard in shards:
        for path in shard:
            os.remove(path)


if __name__ == "__main__":
    main()
