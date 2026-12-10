import sys
from pathlib import Path
from time import perf_counter

import pandas as pd

from kmers import SyncMers
from utils import log_record, write_counts


def main():
    script_dir = Path(__file__).resolve().parent
    project_dir = script_dir.parent

    bam_dir = project_dir / "bams"
    manifest = project_dir / "data" / "subset_bam_files.csv"
    output_dir = script_dir / "artifacts" / "syncmers"
    log_path = project_dir / "radigun1" / "logs" / "syncmer_build_time.txt"

    pkl_dir = Path(output_dir)
    records = [
        {
            'file': p.name,
            'size_mb': p.stat().st_size / (1024 ** 2)
        }
        for p in sorted(pkl_dir.glob('*.pkl'))
    ]
    artifact_df = pd.DataFrame(records)
    processed_files = artifact_df["file"].str.removesuffix(".pkl")

    filenames = pd.read_csv(manifest, header=None, usecols=[1], dtype=str)[1]
    filenames = filenames[~filenames.str.removesuffix(".bam").isin(processed_files)]

    output_dir.mkdir(parents=True, exist_ok=True)
    log_path.parent.mkdir(parents=True, exist_ok=True)
    syncmers = SyncMers(k=21, s=7)

    for filename in filenames.dropna().unique() + 'S0515.530.hg38.RG.bam​':
        bam_path = bam_dir / filename
        output_path = output_dir / bam_path.with_suffix(".pkl").name
        print(output_path)

        print(f"Counting syncmers in {bam_path.name}", flush=True)
        start_time = perf_counter()
        counts = syncmers.count_kmers_from_bam(str(bam_path), log_path=log_path)
        write_counts(counts, str(output_path), save_as="pickle")
        elapsed = perf_counter() - start_time
        minutes, seconds = divmod(elapsed, 60)
        shallow_gib = sys.getsizeof(counts) / 1024**3

        log_record(str(output_path), elapsed, shallow_gib, file_path=str(log_path))
        print(
            f"Saved {output_path} in {int(minutes)} min {seconds:.2f} sec "
            f"(shallow count size {shallow_gib:.2f} GiB)",
            flush=True,
        )
        break


if __name__ == "__main__":
    main()
