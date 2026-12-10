import pickle
import pyBigWig
from functools import lru_cache
from collections.abc import Callable

def reverse_complement(seq):
    table = str.maketrans("ACGT", "TGCA")
    return seq.translate(table)[::-1]


def canonical_kmer(kmer):
    rc = reverse_complement(kmer)
    return min(kmer, rc)


def chromosome_arm(chromosome, position, centromeres):
    """Return p/q/centromere arm label for a 0-based reference position."""
    interval = centromeres.get(chromosome)
    if interval is None:
        return "NA"
    centromere_start, centromere_end = interval
    if position < centromere_start:
        return f"{chromosome}p"
    if position >= centromere_end:
        return f"{chromosome}q"
    return f"{chromosome}_centromere"


def write_counts(counts, output_path, save_as):
    if save_as == "csv":
        with open(output_path, "w") as out:
            out.write("kmer,count\n")

            for kmer, count in counts.items():
                # CSV coordinates are inclusive and 1-based for readability.
                out.write(f"{kmer},{count}\n")
    elif save_as == "pickle":
        import pickle
        with open(output_path, "wb") as out:
            pickle.dump(counts, out)


def log_record(output_path, exc_time, size, file_path="../data/logs/kmer_build_time.txt"):
    with open(file_path, "a") as f:
        f.write(
            f"{output_path} : time={exc_time:.2f}, size={size:.2f}\n"
        )


def _is_contiguous_reference_kmer(
    reference_positions: Sequence[int | None]
) -> bool:
    """
        True when all k query bases map contiguously on the reference, 
        i.e. no gaps or indels.
    """
    if any(pos is None for pos in reference_positions):
        return False
    return all(
        abs(b - a) == 1
        for a, b in zip(reference_positions, reference_positions[1:])
    )