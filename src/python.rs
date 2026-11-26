use crate::adjustment::AdjustmentMethod;
use crate::analysis::{Analysis, GGCADiffSamples, GGCADiffSamplesLength};
use crate::correlation::{CorResult, CorrelationMethod};
use crate::dataset::GGCAError;
use crate::types::VecOfResults;
use pyo3::wrap_pyfunction;
use pyo3::{create_exception, prelude::*};
use std::path::PathBuf;

// Errors
create_exception!(
    ggca,
    InvalidCorrelationMethod,
    pyo3::exceptions::PyException
);
create_exception!(ggca, InvalidAdjustmentMethod, pyo3::exceptions::PyException);

/// Return the selected results, the reported count, and the number of valid pairs.
///
/// With keep_top_n, the reported count includes all valid pairs whose absolute
/// correlation meets the threshold before truncation. Otherwise it equals the
/// valid count. The valid count includes pairs with defined correlations and
/// p-values. scratch_dir defaults to the system temporary directory.
#[allow(clippy::too_many_arguments)]
#[pyfunction]
#[pyo3(signature = (gene_file_path, gem_file_path, correlation_method, correlation_threshold, sort_buf_size, adjustment_method, is_all_vs_all, gem_contains_cpg, collect_gem_dataset=None, keep_top_n=None, *, scratch_dir=None))]
fn correlate(
    py: Python,
    gene_file_path: String,
    gem_file_path: String,
    correlation_method: CorrelationMethod,
    correlation_threshold: f64,
    sort_buf_size: usize,
    adjustment_method: AdjustmentMethod,
    is_all_vs_all: bool,
    gem_contains_cpg: bool,
    collect_gem_dataset: Option<bool>,
    keep_top_n: Option<usize>,
    scratch_dir: Option<PathBuf>,
) -> PyResult<(VecOfResults, usize, usize)> {
    py.allow_threads(|| {
        // Creates analysis and run
        let analysis = Analysis {
            gene_file_path,
            gem_file_path,
            gem_contains_cpg,
            correlation_method,
            correlation_threshold,
            sort_buf_size,
            adjustment_method,
            is_all_vs_all,
            collect_gem_dataset,
            keep_top_n,
            scratch_dir,
        };

        analysis.compute()
    })
}

/// Call on_result for each selected row and return (threshold_passing, evaluated).
///
/// threshold_passing counts valid pairs whose absolute correlation meets the
/// threshold before truncation. evaluated counts pairs with defined correlations
/// and p-values. scratch_dir defaults to the system temporary directory.
#[allow(clippy::too_many_arguments)]
#[pyfunction]
#[pyo3(signature = (gene_file_path, gem_file_path, correlation_method, correlation_threshold, sort_buf_size, adjustment_method, is_all_vs_all, gem_contains_cpg, on_result, collect_gem_dataset=None, keep_top_n=None, *, scratch_dir=None))]
fn correlate_stream(
    py: Python,
    gene_file_path: String,
    gem_file_path: String,
    correlation_method: CorrelationMethod,
    correlation_threshold: f64,
    sort_buf_size: usize,
    adjustment_method: AdjustmentMethod,
    is_all_vs_all: bool,
    gem_contains_cpg: bool,
    on_result: Py<PyAny>,
    collect_gem_dataset: Option<bool>,
    keep_top_n: Option<usize>,
    scratch_dir: Option<PathBuf>,
) -> PyResult<(usize, usize)> {
    if !on_result.bind(py).is_callable() {
        return Err(pyo3::exceptions::PyTypeError::new_err(
            "on_result must be callable",
        ));
    }
    py.allow_threads(|| {
        let analysis = Analysis {
            gene_file_path,
            gem_file_path,
            gem_contains_cpg,
            correlation_method,
            correlation_threshold,
            sort_buf_size,
            adjustment_method,
            is_all_vs_all,
            collect_gem_dataset,
            keep_top_n,
            scratch_dir,
        };
        analysis.visit_results(|result| {
            Python::with_gil(|py| on_result.call1(py, (result,)).map(|_| ()))
        })
    })
}

/// A Python module implemented in Rust.
#[pymodule]
fn ggca(py: Python<'_>, m: &Bound<'_, PyModule>) -> PyResult<()> {
    // Functions
    m.add_function(wrap_pyfunction!(correlate, m)?)?;
    m.add_function(wrap_pyfunction!(correlate_stream, m)?)?;

    // Enums
    m.add_class::<CorrelationMethod>()?;
    m.add_class::<AdjustmentMethod>()?;

    // Structs
    m.add_class::<CorResult>()?;

    // Errors
    m.add("GGCAError", py.get_type_bound::<GGCAError>())?;
    m.add(
        "GGCADiffSamplesLength",
        py.get_type_bound::<GGCADiffSamplesLength>(),
    )?;
    m.add("GGCADiffSamples", py.get_type_bound::<GGCADiffSamples>())?;
    m.add(
        "InvalidCorrelationMethod",
        py.get_type_bound::<InvalidCorrelationMethod>(),
    )?;
    m.add(
        "InvalidAdjustmentMethod",
        py.get_type_bound::<InvalidAdjustmentMethod>(),
    )?;
    Ok(())
}
