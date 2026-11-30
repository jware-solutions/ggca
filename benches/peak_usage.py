"""Measure GGCA on TSV prefixes using GNU time and scratch-size sampling."""

import argparse
import csv
import itertools
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time


def worker(gene: str, gem: str, buffer: int, mode: str, scratch_dir: str) -> None:
    import ggca

    args = (gene, gem, ggca.CorrelationMethod.Pearson, 0.7, buffer,
            ggca.AdjustmentMethod.BenjaminiHochberg, True, False)
    if mode == "top":
        _, passing, valid = ggca.correlate(
            *args, collect_gem_dataset=False, keep_top_n=300, scratch_dir=scratch_dir
        )
    else:
        passing, valid = ggca.correlate_stream(
            *args, lambda _: None, collect_gem_dataset=False, scratch_dir=scratch_dir
        )
    print(json.dumps([passing, valid]))


def prefix(input_path: Path, output_path: Path, rows: int) -> None:
    with input_path.open(newline="", encoding="utf-8") as source:
        with output_path.open("w", newline="", encoding="utf-8") as target:
            reader = csv.reader(source, delimiter="\t")
            writer = csv.writer(target, delimiter="\t", lineterminator="\n")
            writer.writerow(next(reader))
            read = 0
            for row in itertools.islice(reader, rows):
                writer.writerow(row)
                read += 1
    if read != rows:
        raise ValueError(f"{input_path} contains only {read} of the requested {rows} rows")


def usage_bytes(scratch: Path) -> int:
    size = 0
    for path in scratch.glob("*/*"):
        try:
            size += path.stat().st_size
        except FileNotFoundError:
            pass
    return size


def measure(
    gene: Path, gem: Path, work: Path, buffer: int, threads: int, mode: str,
) -> tuple[int, float, int, int, int]:
    time_file = work / "time.txt"
    with tempfile.TemporaryDirectory(dir=work) as scratch_dir:
        scratch = Path(scratch_dir)
        env = dict(os.environ, RAYON_NUM_THREADS=str(threads))
        command = [
            "/usr/bin/time", "-f", "%M %e", "-o", str(time_file), sys.executable, __file__,
            "--worker", str(gene), str(gem), str(buffer), mode, scratch_dir,
        ]
        peak_scratch = 0
        with subprocess.Popen(command, env=env, text=True, stdout=subprocess.PIPE) as process:
            try:
                while process.poll() is None:
                    peak_scratch = max(peak_scratch, usage_bytes(scratch))
                    time.sleep(0.005)
                stdout, _ = process.communicate()
            finally:
                if process.poll() is None:
                    process.terminate()
                    process.wait()
            if process.returncode:
                raise subprocess.CalledProcessError(process.returncode, command)
        if any(scratch.iterdir()):
            raise RuntimeError(f"Spill files remain in {scratch}")
        rss, seconds = time_file.read_text().split()
        passing, valid = json.loads(stdout)
        return int(rss), float(seconds), peak_scratch, passing, valid


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="Preprocessed TSV.")
    parser.add_argument("--rows", type=int, nargs="+", default=[250, 500, 1000, 4000])
    parser.add_argument("--buffers", type=int, nargs="+", default=[4096, 65536])
    parser.add_argument("--threads", type=int, nargs="+", default=[1, 4])
    parser.add_argument("--mode", choices=["top", "stream"], default="top")
    parser.add_argument("--layout", choices=["same", "separate"], nargs="+", default=["same"])
    parser.add_argument("--scratch-dir", type=Path)
    args = parser.parse_args()
    if min(*args.rows, *args.buffers, *args.threads) < 1:
        parser.error("row counts, buffer sizes, and thread counts must be positive")

    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(("rows", "layout", "mode", "buffer", "threads", "valid_pairs", "passing",
                     "rss_kib", "seconds", "pairs_per_second", "sampled_scratch_bytes"))
    with tempfile.TemporaryDirectory(dir=args.scratch_dir) as temp:
        work = Path(temp)
        gene, copy = work / "gene.tsv", work / "gem.tsv"
        for rows in args.rows:
            prefix(args.input, gene, rows)
            if "separate" in args.layout:
                shutil.copyfile(gene, copy)
            for layout, buffer, threads in itertools.product(
                args.layout, args.buffers, args.threads
            ):
                gem = gene if layout == "same" else copy
                rss, seconds, scratch, passing, valid = measure(
                    gene, gem, work, buffer, threads, args.mode
                )
                writer.writerow((rows, layout, args.mode, buffer, threads, valid, passing,
                                 rss, seconds, round(valid / seconds) if seconds else "", scratch))
                sys.stdout.flush()


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--worker":
        gene, gem, buffer, mode, scratch_dir = sys.argv[2:]
        worker(gene, gem, int(buffer), mode, scratch_dir)
    else:
        main()
