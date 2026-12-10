import unittest
from collections import Counter
from itertools import product

from utils import reverse_complement, canonical_kmer


def read(seq, positions=None):
    if positions is None:
        positions = list(range(len(seq)))
    return seq, "chr1", positions


def expected_batch(records, k, s):
    """Scan each complete window directly, without a deque."""
    counts = Counter()
    for seq, _, positions in records:
        for left in range(len(seq) - k + 1):
            kmer = seq[left : left + k]
            coords = positions[left : left + k]
            if "N" in kmer or None in coords:
                continue
            if any(abs(a - b) != 1 for a, b in zip(coords, coords[1:])):
                continue

            smers = [canonical(kmer[i : i + s]) for i in range(k - s + 1)]
            minimum = min(smers)
            if minimum in (smers[0], smers[-1]):
                counts[canonical(kmer)] += 1

    return counts, len(records), sum(counts.values())


class TestSyncMers(unittest.TestCase):
    def test_interior_minimum_is_skipped(self):
        self.assertEqual(
            SyncMers(k=5, s=2)._count_kmer_batch([read("GACGC")]),
            (Counter(), 1, 0),
        )

    def test_right_edge_ties_an_interior_minimum(self):
        # CA, AC, CG, GT canonicalize to CA, AC, CG, AC.
        self.assertEqual(
            SyncMers(k=5, s=2)._count_kmer_batch([read("CACGT")]),
            (Counter({"ACGTG": 1}), 1, 1),
        )

    def test_invalid_windows_and_recovery(self):
        records = [
            read("AACNAAC"),
            read("AACAAC", [0, 1, 2, None, 4, 5]),
            read("AACAAC", [0, 1, 2, 5, 6, 7]),
            read("AACAAC", [7, 6, 5, 4, 3, 2]),
            read("AA"),
        ]
        for record in records:
            with self.subTest(record=record):
                self.assertEqual(
                    SyncMers(k=3, s=2)._count_kmer_batch([record]),
                    expected_batch([record], 3, 2),
                )

    def test_deque_matches_direct_scan(self):
        counter = SyncMers(k=5, s=2)
        for bases in product("ACGT", repeat=6):
            seq = "".join(bases)
            # Two reads per batch also exercise resetting the deque.
            records = [read(seq), read(reverse_complement(seq))]
            with self.subTest(seq=seq):
                self.assertEqual(
                    counter._count_kmer_batch(records),
                    expected_batch(records, 5, 2),
                )

    def test_s_equal_to_k_selects_every_valid_window(self):
        records = [read("ACGT")]
        self.assertEqual(
            SyncMers(k=3, s=3)._count_kmer_batch(records),
            (Counter({"ACG": 2}), 1, 2),
        )


if __name__ == "__main__":
    unittest.main()