# GGCA benchmarks

## Criterion

The Criterion suite measures correlation on the bundled mRNA/miRNA and CpG fixtures. It varies the correlation method, p-value adjustment, threshold, top-N limit, and GEM loading mode. The `Forced spills` group measures throughput with 4,096- and 16,384-record sort buffers.

Run from the repository root. Use `--test` to run each case once, a case-name filter to run a subset, and `RAYON_NUM_THREADS` to set the worker count.

```bash
cargo bench --bench benchmarks
cargo bench --bench benchmarks -- --test
RAYON_NUM_THREADS=4 cargo bench --bench benchmarks -- 'Forced spills'
```

## Memory and scratch usage

`peak_usage.py` runs GGCA on prefixes of a tab-separated input file with a header. It reports peak RSS, wall time, valid pairs per second, and sampled scratch bytes. It requires GNU `/usr/bin/time` and a Python environment with the local GGCA package installed.

- `--rows`, `--buffers`, and `--threads` take one or more prefix sizes, sort-buffer sizes in records, and Rayon worker counts.
- `--mode top` keeps up to 300 pairs. `--mode stream` sends all passing pairs to a callback without accumulating a result list. Both use Pearson correlation, a threshold of 0.7, and Benjamini–Hochberg adjustment.
- `--layout same` uses one file path for self-correlation. `--layout separate` uses two identical files to measure both pair directions independently. Pass both values to compare them.
- `--scratch-dir` sets the parent directory for benchmark inputs and spill files. It defaults to the system temporary directory.

```bash
python -m pip install .
python benches/peak_usage.py tests/small_files/mRNA.csv \
  --rows 100 300 600 --buffers 4096 65536 --threads 1 4
python benches/peak_usage.py tests/small_files/mRNA.csv \
  --rows 600 --buffers 4096 --threads 4 --mode stream --layout same separate \
  --scratch-dir /path/to/scratch
```
