import pysam

from collections import Counter, deque
from constants import GRCH38_CENTROMERES
from utils import chromosome_arm, canonical_kmer
from joblib import Parallel, delayed
from functools import lru_cache


class CanonicalKMer:
    def __init__(self, k, centromeres=None):
        self.k = k
        self.accepted_reads = 0
        if centromeres is not None:
            self.centromeres = centromeres
        else:
            self.centromeres = GRCH38_CENTROMERES

    def _count_kmer_batch(self, read_records):
        """Count k-mers by sequence and genomic locus in a worker process."""
        counts = Counter()
        total_kmers = 0

        for seq, chromosome, reference_positions in read_records:
            for i in range(len(seq) - self.k + 1):
                kmer = seq[i : i + self.k]
                if "N" in kmer:
                    continue

                positions = reference_positions[i : i + self.k]
                # Exclude soft clips, insertions, deletions, and splice junctions:
                # a reported k-mer must map contiguously to the reference.
                if any(position is None for position in positions):
                    continue
                if any(abs(b - a) != 1 for a, b in zip(positions, positions[1:])):
                    continue

                start = min(positions)
                end = max(positions) + 1
                arm = chromosome_arm(chromosome, start, self.centromeres)
                # start/end are stored internally as 0-based half-open coordinates.
                counts[canonical_kmer(kmer)] += 1
                total_kmers += 1
        
        return counts, len(read_records), total_kmers

    def _is_contiguous_reference_kmer(
        self,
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

    def _is_encode_blacklisted(
        self,
        reference_positions: Sequence[int | None],
        reference_name: str | None = None,
    ) -> bool:
        """True when any k query bases map to the ENCODE blacklist regions.
        ENCODE blacklist regions may be provided as a BED or BigWig file.
        """
        if reference_name is None or not reference_positions:
            return False

        starts, ends = _encode_blacklist_intervals(reference_name)
        for position in reference_positions:
            if position is None:
                continue
            interval_index = bisect_right(starts, position) - 1
            if interval_index >= 0 and position < ends[interval_index]:
                return True
        return False

    def sequence_batches(
            self,
            bam_path,
            min_mapq,
            skip_duplicates,
            batch_size,
            require_contiguous_mapping,
            remove_encode_blacklist,
            remove_grc_excluded,
    ):
        """Yield sequence, chromosome, and query-to-reference mapping batches."""
        batch = []

        with pysam.AlignmentFile(bam_path, "rb") as bam:
            for read in bam.fetch(until_eof=True):
                if read.is_unmapped:
                    continue
                if read.is_secondary or read.is_supplementary:
                    continue
                if skip_duplicates and read.is_duplicate:
                    continue
                if read.mapping_quality < min_mapq:
                    continue

                seq = read.query_sequence
                if seq is None or len(seq) < self.k:
                    continue

                seq = seq.upper()
                self.accepted_reads += 1

                if require_contiguous_mapping:
                    reference_positions = read.get_reference_positions(full_length=True)
                    if remove_encode_blacklist and _is_encode_blacklisted(
                        reference_positions, read.reference_name
                    ):
                        continue
                    if remove_grc_excluded:
                        continue
                
                batch.append((seq.upper(), read.reference_name, reference_positions))
                if len(batch) >= batch_size:
                    yield batch
                    batch = []
        
        if batch:
            yield batch

    def count_kmers_from_bam(
        self,
        bam_path, 
        min_mapq=0,
        skip_duplicates=False,
        n_jobs=32,
        batch_size=20_000,
        log_path=None,
    ):
        """Count canonical k-mers with process-parallel sequence batches.

        Keys are (kmer, chromosome, arm, start, end), with 0-based half-open
        coordinates. Set n_jobs=1 for serial execution or -1 for all CPUs.
        """
        if self.k < 1:
            raise ValueError("k must be at least 1")
        if batch_size < 1:
            raise ValueError("batch_size must be at least 1")

        batches = self.sequence_batches(
            bam_path,
            min_mapq,
            skip_duplicates,
            batch_size,
        )
        results = Parallel(
            n_jobs=n_jobs,
            backend="loky",
            return_as="generator",
            pre_dispatch="2*n_jobs"
        )(delayed(self._count_kmer_batch)(batch) for batch in batches)
        
        counts = Counter()
        total_reads = 0
        total_kmers = 0
        next_report = 100_000
        for batch_counts, batch_reads, batch_kmers in results:
            counts.update(batch_counts)
            total_reads += batch_reads
            total_kmers += batch_kmers
            if total_reads >= next_report:
                message = (
                    f"{bam_path}: processed {total_reads:,} reads, "
                    f"{total_kmers:,} k-mers"
                )
                print(message, flush=True)

                if log_path is not None:
                    with open(log_path, "a", encoding="utf-8") as log_file:
                        log_file.write(f"{message}\n")

                next_report = ((total_reads // 100_000) + 1) * 100_000

        return counts


class SyncMers(CanonicalKMer):
    def __init__(self, k, s, centromeres=None):
        super().__init__(k, centromeres)
        if not (1 <= s <= k):
            raise ValueError("Require 1 <= s <= k")
        self.s = s

    def _count_kmer_batch(self, read_records):
        """Count canonical closed syncmers from contiguous reference alignments."""
        counts = Counter()
        total_kmers = 0

        for seq, chromosome, reference_positions in read_records:
            dq = deque()
            for i in range(len(seq) - self.s + 1):
                # Syncmer here
                smer = seq[i : i + self.s]
                canon_smer = canonical_kmer(smer) if "N" not in smer else "N"
                left = i - (self.k - self.s)

                while dq and dq[0][0] < left:
                    dq.popleft()
                while dq and dq[-1][1] > canon_smer:
                    dq.pop()
                dq.append((i, canon_smer))

                if left < 0:
                    continue
                min_position, min_smer = dq[0]
                
                if min_position == left or canon_smer == min_smer:
                    k_mer = seq[left : left + self.k]
                    positions = reference_positions[left : left + self.k]
                    if "N" in k_mer or any(p is None for p in positions):
                        continue
                    if any(abs(b - a) != 1 for a, b in zip(positions, positions[1:])):
                        continue

                    counts[canonical_kmer(k_mer)] += 1
                    total_kmers += 1
        
        return counts, len(read_records), total_kmers