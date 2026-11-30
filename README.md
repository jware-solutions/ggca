# Gene GEM Correlation Analysis (GGCA)

[![CI](https://github.com/jware-solutions/ggca/actions/workflows/ci.yml/badge.svg)](https://github.com/jware-solutions/ggca/actions/workflows/ci.yml)

Computes efficiently the correlation (Pearson, Spearman or Kendall) and the p-value (two-sided) between all the pairs from two datasets. It also supports [CpG Site IDs][cpg-site].

**IMPORTANT**: GGCA is the heart of a platform called Multiomix. On the official website you will be able to use this library in a fast and agile way through a friendly graphical interface (along with many extra features!). Go to https://multiomix.org/ to get started now!

[Python PyPi][pypi-site] | [Rust Crate][crate-site]


## Index

- [Usage](#usage)
	- [Python](#python)
	- [Rust](#rust)
- [Development and contributions](#development-and-contributions)
- [CI and release](#ci-and-release)
- [Considerations](#considerations)


## Usage

There are a few examples in `examples` folder for both languages.


### Python

GGCA supports CPython 3.9 through 3.15 with the GIL enabled. There are no Python runtime dependencies.

1. Install: `pip install ggca`
1. Configure and call the `correlate` method:

```python
import ggca


mrna_file_path = "mrna.csv"
gem_file_path = "mirna.csv"

try:
	(result_combinations, reported_count, evaluated) = ggca.correlate(
		mrna_file_path,
		gem_file_path,
		correlation_method=ggca.CorrelationMethod.Pearson,
		correlation_threshold=0.5,
		sort_buf_size=2_000_000,
		adjustment_method=ggca.AdjustmentMethod.BenjaminiHochberg,
		is_all_vs_all=True,
		gem_contains_cpg=False,
		collect_gem_dataset=None,
		keep_top_n=2  # Keeps only top 2 elements
	)

	print(f'Returned {len(result_combinations)} of {reported_count} threshold-passing pairs from {evaluated} valid pairs')
	for combination in result_combinations:
		print(
			combination.gene,
			combination.gem,
			combination.correlation,
			combination.p_value,
			combination.adjusted_p_value
		)
except ggca.GGCADiffSamplesLength as ex:
	print('Raised GGCADiffSamplesLength:', ex)
except ggca.GGCADiffSamples as ex:
	print('Raised GGCADiffSamples:', ex)
except ggca.InvalidCorrelationMethod as ex:
	print('Raised InvalidCorrelationMethod:', ex)
except ggca.InvalidAdjustmentMethod as ex:
	print('Raised InvalidAdjustmentMethod:', ex)
except ggca.GGCAError as ex:
	print('Raised GGCAError:', ex)
```


### Return values

`threshold_passing` is the number of valid gene–GEM pairs whose absolute correlation is greater than or equal to `correlation_threshold`, before applying `keep_top_n`. For example, a correlation of −0.8 passes a threshold of 0.7.

`evaluated` is the number of pairs with defined correlations and p-values. It includes pairs below the threshold. Matching-only analysis counts matching IDs, and pairs with undefined values are excluded.

- Python `correlate` and Rust `Analysis::compute` return `(results, reported_count, evaluated)`. With `keep_top_n` set, `reported_count` is `threshold_passing`. With `keep_top_n` omitted, it equals `evaluated` for compatibility. The results list or vector contains the rows selected by the threshold and any top-N limit.
- Python `correlate_stream` and Rust `Analysis::visit_results` return `(threshold_passing, evaluated)` with or without a top-N limit. Python's `on_result` callback or Rust's closure receives each selected row. A callback error stops emission and propagates to the caller.

If 12 of 100 valid pairs pass the threshold and `keep_top_n` is 5, the collecting API returns 5 rows with counts of 12 and 100. The streaming API emits the same 5 rows and returns `(12, 100)`.

### Memory and scratch space

- Set `collect_gem_dataset=False` (Rust `Some(false)`) to read gene and GEM samples in blocks. GGCA retains row identifiers for result lookup. With the default automatic setting, GEM inputs up to 100 MiB are loaded into memory.
- Set `sort_buf_size` to a positive record count. A smaller buffer reduces RAM use and can result in more merge passes. A top-N request keeps a heap of at most N pairs. Equal absolute correlations are ordered by the gene row and then the GEM row, both in input order.
- Set `scratch_dir` to an existing directory for external-sort files. Use the keyword argument in Python or the `Analysis` field in Rust. The system temporary directory is used by default.
- Plan for up to 24 bytes per valid pair for a BH or BY run without top-N, or 8 bytes per valid pair in the top-N worst case. An intermediate merge can temporarily use up to another copy. For 716 million valid pairs, one full spill is about 16 GiB without top-N or 5.3 GiB for the worst-case top-N adjustment. Bonferroni with top-N and BH/BY with only zero raw p-values in the top N require no spills.

The BH and BY adjustments use the full valid test population, including pairs below the correlation threshold. A top-N run can reread the inputs to resolve selected adjusted p-values, so keep the inputs unchanged until it finishes.

### Rust

1. Add crate to `Cargo.toml`: `ggca = "2.0.0"`
1. Create and run an analysis.

```rust
use ggca::adjustment::AdjustmentMethod;
use ggca::analysis::Analysis;
use ggca::correlation::CorrelationMethod;

let analysis = Analysis {
    gene_file_path: "mrna.csv".into(),
    gem_file_path: "mirna.csv".into(),
    gem_contains_cpg: false,
    correlation_method: CorrelationMethod::Pearson,
    correlation_threshold: 0.7,
    sort_buf_size: 65_536,
    adjustment_method: AdjustmentMethod::BenjaminiHochberg,
    is_all_vs_all: true,
    collect_gem_dataset: Some(false),
    keep_top_n: Some(10),
    scratch_dir: None,
};
let (result, _, number_of_elements_evaluated) = analysis.compute()?;

println!("Number of elements -> {} of {} combinations evaluated", result.len(), number_of_elements_evaluated);

for cor_p_value in result.iter() {
	println!("{}", cor_p_value);
}
```

Note that [env_logger][env-logger] crate is used to provide some warning in case some mRNA/GEM combinations produce NaN values (for instance, because the input array has 0 std). In that case, you can add RUST_LOG=warn to your command to produce warnings in the stderr. E.g:

`RUST_LOG=warn cargo test --tests`

or 

`RUST_LOG=warn cargo run --example basic`


### Development and contributions

Issues and pull requests are welcome. Cargo builds and tests require stable Rust and a supported CPython installation with a linkable `libpython`.

- Run Rust checks with `cargo fmt --all --check`, `cargo clippy --locked --all-targets --all-features -- -D warnings`, and `cargo test --locked`.
- Build and install the Python package with `python -m pip install .` from an active virtual environment. Run `python tests/python_smoke.py` to check the installed extension. Run `maturin build --release --locked` to build a wheel with Maturin 1.16 or newer.
- Set `PYO3_PYTHON` to the full path to the interpreter you want Cargo to use if you have multiple Python installations. On Debian or Ubuntu, install `python3-dev` if the system interpreter lacks a linkable `libpython`. If you use a standalone CPython build on Linux, include its `lib` directory in `LD_LIBRARY_PATH` so the Rust tests can load `libpython`.

### CI and release

Pull requests run Rust tests and Clippy on Linux, macOS, and Windows, and smoke-test the Linux wheel on CPython 3.9 through 3.15. Every push to `main` runs those checks before publishing new versions. Release-plz publishes to crates.io and creates a `ggca-v<version>` tag and GitHub Release with generated notes. The workflow also publishes wheels and a source distribution to PyPI. [Release-plz][release-plz]

Add a `CARGO_REGISTRY_TOKEN` repository secret under **Settings → Secrets and variables → Actions** with permission to publish `ggca` to crates.io. Tags and GitHub Releases use the automatic `GITHUB_TOKEN` with `contents: write` permission.

Create the `release` environment in GitHub. In the PyPI project's **Publishing** settings, add a GitHub Actions Trusted Publisher with owner `jware-solutions`, repository `ggca`, workflow `release.yml`, and environment `release`. [PyPI Trusted Publishing setup][pypi-trusted-publisher]

Both packages take their version from `Cargo.toml`. Already published versions are skipped. For a release to both registries, choose a version newer than the published versions, run `cargo update --workspace`, and commit `Cargo.lock` with the manifest.

Manual runs default to `dry_run = true`. They run CI, verify the crate with `cargo +stable package --locked`, and build the Python distributions without publishing. To publish manually, run the workflow on `main` with `dry_run` turned off. If a PyPI upload is interrupted, rerun the failed job from the original workflow run to reuse its artifacts.


### Tests

All the correlation, p-values and adjusted p-values were taken from [cor.test][r-cor-test] and [p.adjust][r-p-adjust] functions from the R programming language and [statsmodels][statsmodels] package for Python language.

Data in `small_files` folder was retrieved with random sampling from the *Colorectal Adenocarcinoma (TCGA, Nature 2012)* dataset. This dataset can be downloaded from [cBioPortal datasets page][cbioportal-datasets-page] or [this direct link][colorectal-dataset].

All the correlations results were compared directly with R-Multiomics output (old version of [multiomix.org][multiomix] only available for R lang).


### Performance

Run `cargo bench --bench benchmarks` for the existing case matrix and forced-spill benchmarks. The [benchmark instructions](benches/README.md) cover peak RSS, throughput, and sampled scratch usage on larger datasets.


## Considerations

If you use any part of our code, or the tool itself is useful for your research, please consider citing:

```
@article{camele2022multiomix,
  title={Multiomix: a cloud-based platform to infer cancer genomic and epigenomic events associated with gene expression modulation},
  author={Camele, Genaro and Menazzi, Sebastian and Chanfreau, Hern{\'a}n and Marraco, Agustin and Hasperu{\'e}, Waldo and Butti, Matias D and Abba, Martin C},
  journal={Bioinformatics},
  volume={38},
  number={3},
  pages={866--868},
  year={2022},
  publisher={Oxford University Press}
}
```


[pypi-site]: https://pypi.org/project/ggca/
[crate-site]: https://crates.io/crates/ggca
[cpg-site]: https://en.wikipedia.org/wiki/CpG_site
[r-cor-test]: https://www.rdocumentation.org/packages/stats/versions/3.6.2/topics/cor.test
[r-p-adjust]: https://www.rdocumentation.org/packages/stats/versions/3.6.2/topics/p.adjust
[statsmodels]: https://www.statsmodels.org/dev/generated/statsmodels.stats.multitest.multipletests.html
[cbioportal-datasets-page]: https://www.cbioportal.org/datasets
[colorectal-dataset]: https://cbioportal-datahub.s3.amazonaws.com/coadread_tcga_pub.tar.gz
[multiomix]: https://www.multiomix.org
[env-logger]: https://docs.rs/env_logger/latest/env_logger/
[release-plz]: https://release-plz.dev/
[pypi-trusted-publisher]: https://docs.pypi.org/trusted-publishers/adding-a-publisher/
