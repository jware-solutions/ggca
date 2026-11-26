# Gene GEM Correlation Analysis (GGCA)

[![CI](https://github.com/jware-solutions/ggca/actions/workflows/ci.yml/badge.svg)](https://github.com/jware-solutions/ggca/actions/workflows/ci.yml)

Computes efficiently the correlation (Pearson, Spearman or Kendall) and the p-value (two-sided) between all the pairs from two datasets. It also supports [CpG Site IDs][cpg-site].

**IMPORTANT**: GGCA is the heart of a platform called Multiomix. On the official website you will be able to use this library in a fast and agile way through a friendly graphical interface (along with many extra features!). Go to https://multiomix.org/ to get started now!

[Python PyPi][pypi-site] | [Rust Crate][crate-site]


## Index

- [Requirements](#requirements)
- [Usage](#usage)
	- [Python](#python)
	- [Rust](#rust)
- [Contributing](#contributing)
- [Considerations](#considerations)


## Usage

There are a few examples in `examples` folder for both languages.


### Python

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

1. Add crate to `Cargo.toml`: `ggca = { version = "1.0.1", default-features = false  }`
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

All kind of help is welcome! Feel free o submit an issue or a PR.

- Build for rust: `cargo build [--release]` or run an example in the `examples` folder with `cargo run --example [name of the example]`
- Build and run in Python: run `cargo build [--release]` and follow [the official instructions][pyo3-python-import] to import the compiled library in your Python script.
- Build for Python (uses Maturin) and it's generated by CI [maturin-actions][maturin-actions]


### Tests

All the correlation, p-values and adjusted p-values were taken from [cor.test][r-cor-test] and [p.adjust][r-p-adjust] functions from the R programming language and [statsmodels][statsmodels] package for Python language.

Data in `small_files` folder was retrieved with random sampling from the *Colorectal Adenocarcinoma (TCGA, Nature 2012)* dataset. This dataset can be downloaded from [cBioPortal datasets page][cbioportal-datasets-page] or [this direct link][colorectal-dataset].

All the correlations results were compared directly with R-Multiomics output (old version of [multiomix.org][multiomix] only available for R lang).


### Performance

Run `cargo bench --bench benchmarks` for the existing case matrix and forced-spill benchmarks. The [benchmark instructions](benches/README.md) cover peak RSS, throughput, and sampled scratch usage on larger datasets.


## Troubleshooting

### Undefined References During Compilation (Ubuntu)

If you encounter errors related to undefined references when compiling the project on Ubuntu, such as:

```
undefined reference to `_Py_Dealloc`
undefined reference to `PyGILState_Release`
undefined reference to `PyUnicode_AsUTF8AndSize`
```

Or linking errors like:

> error: linking with `cc` failed: exit status: 1\
> ...\
> = note: some `extern` functions couldn't be found; some native libraries may need to be installed or have their path specified\
> = note: use the `-l` flag to specify native libraries to link\
> = note: use the `cargo:rustc-link-lib` directive to specify the native libraries to link with Cargo (see https://doc.rust-lang.org/cargo/reference/build-scripts.html#cargorustc-link-libkindname)

This typically happens because the necessary Python development libraries are either not installed or the linker is unable to find them. Below are steps to resolve this issue.

### Steps to Resolve:

1. **Install Python Development Libraries**:
   Ensure that the Python development headers and libraries are installed. You can install them using the following command:
   
   ```bash
   sudo apt-get install python3-dev
   ```

   This will provide the necessary files for linking Rust with Python.

2. **Ensure Correct Python Version**:
   Make sure you are using the correct version of Python that matches the libraries you are linking against. You can check your Python version by running:

   ```bash
   python3 --version
   ```

   If you have multiple Python versions installed, ensure that your environment is set up to use the correct one. You can do this using virtual environments or by explicitly setting the `PYTHON_PATH` and `LD_LIBRARY_PATH` environment variables.

3. **Set Up Correct Linker Flags**:
   If you are still encountering issues, ensure that the linker is able to find the necessary libraries. Add the following configuration to your `Cargo.toml`:

   ```toml
   [dependencies]
   pyo3 = { version = "0.15", features = ["extension-module"] }

   [build]
   rustflags = ["-L", "/usr/lib/python3.x/config-x.x-x86_64-linux-gnu", "-lpython3.x"]
   ```

   Replace `3.x` with the version of Python you're using, e.g., `3.8` for Python 3.8.

   Or just set the environment variables before compiling:

   ```bash
   export RUSTFLAGS="-L /usr/lib/python3.x/config-3.x-x86_64-linux-gnu -lpython3.x"
   ```

4. **Verify Library Paths**:
   Ensure that the paths to the Python libraries are correctly set up. You can export these variables before compiling:

   ```bash
   export LD_LIBRARY_PATH=/usr/lib/python3.x/config-x.x-x86_64-linux-gnu:$LD_LIBRARY_PATH
   export LIBRARY_PATH=/usr/lib/python3.x/config-x.x-x86_64-linux-gnu:$LIBRARY_PATH
   ```

   This will help the linker locate the necessary Python libraries.

By following these steps, the undefined reference errors should be resolved, and your compilation should complete successfully. If the issue persists, consider checking your system’s Python installation and ensuring all dependencies are properly installed.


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
[pyo3-issue]: https://github.com/PyO3/pyo3/issues/1084
[r-cor-test]: https://www.rdocumentation.org/packages/stats/versions/3.6.2/topics/cor.test
[r-p-adjust]: https://www.rdocumentation.org/packages/stats/versions/3.6.2/topics/p.adjust
[statsmodels]: https://www.statsmodels.org/dev/generated/statsmodels.stats.multitest.multipletests.html
[cbioportal-datasets-page]: https://www.cbioportal.org/datasets
[colorectal-dataset]: https://cbioportal-datahub.s3.amazonaws.com/coadread_tcga_pub.tar.gz
[multiomix]: https://www.multiomix.org
[env-logger]: https://docs.rs/env_logger/latest/env_logger/
[maturin-actions]: https://github.com/PyO3/maturin-action
[criterion]: https://github.com/bheisler/criterion.rs
[pyo3-python-import]: https://pyo3.rs/v0.22.1/building-and-distribution#manual-builds
