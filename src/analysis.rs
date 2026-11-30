use crate::adjustment::AdjustmentMethod;
use crate::correlation::{CorResult, CorrelationMethod};
use crate::dataset::{Dataset, GGCAError};
use crate::pairs::PairSource;
use crate::results;
use crate::types::VecOfResults;
use log::warn;
use pyo3::{create_exception, prelude::*};
use std::fs;
use std::path::PathBuf;

create_exception!(ggca, GGCADiffSamplesLength, pyo3::exceptions::PyException);
create_exception!(ggca, GGCADiffSamples, pyo3::exceptions::PyException);

/// Represents a correlation analysis
#[derive(Clone, Debug)]
pub struct Analysis {
    /// mRNA file path
    pub gene_file_path: String,
    /// Gene Expression Modulator (GEM) file path
    pub gem_file_path: String,
    /// Indicates if the second column of GEM dataset contains CpG Site IDs
    pub gem_contains_cpg: bool,
    /// Correlation method (Pearson, Spearman or Kendall)
    pub correlation_method: CorrelationMethod,
    /// Minimum absolute correlation for a pair to pass the threshold.
    pub correlation_threshold: f64,
    /// Number of elements to hold in memory during external sorting. Bigger values gives better performance but uses more memory
    pub sort_buf_size: usize,
    /// P-values adjustment method (Benjamini-Hochberg, Benjamini-Yekutieli, Bonferroni or None)
    pub adjustment_method: AdjustmentMethod,
    /// True if all Genes must be evaluated with all GEMs. Otherwise only matching Genes/GEM will be evaluated (useful for CNA or Methylation analysis)
    pub is_all_vs_all: bool,
    /// True to make the GEM dataset available in memory. This has a HUGE impact in analysis performance. Specify a boolean value to force or use None to allocate in memory automatically when GEM dataset size is small (<= 100MB)
    pub collect_gem_dataset: Option<bool>,
    /// Specify a number of results to keep or None to return all the resulting combinations
    pub keep_top_n: Option<usize>,
    /// Directory for external-sort files. `None` uses the system temporary directory.
    pub scratch_dir: Option<PathBuf>,
}

impl Analysis {
    /// Return `(results, reported_count, evaluated)`.
    ///
    /// `evaluated` counts pairs with defined correlations and p-values. When
    /// `keep_top_n` is set, `reported_count` counts evaluated pairs whose absolute
    /// correlation meets or exceeds the threshold, before truncation. Otherwise
    /// `reported_count` equals `evaluated` for compatibility.
    pub fn compute(&self) -> PyResult<(VecOfResults, usize, usize)> {
        let mut result = Vec::new();
        let (threshold_passing, evaluated) = self.visit_results(|row| {
            result.push(row);
            Ok(())
        })?;
        let reported_count = if self.keep_top_n.is_some() {
            threshold_passing
        } else {
            evaluated
        };
        Ok((result, reported_count, evaluated))
    }

    /// Call `emit` for each selected result without building a result vector.
    ///
    /// Returns `(threshold_passing, evaluated)`. The first count includes all
    /// valid pairs with absolute correlation at least `correlation_threshold`,
    /// before any top-N limit. The second counts all pairs with defined
    /// correlations and p-values.
    ///
    /// A callback error stops emission and propagates to the caller. Inputs must
    /// stay unchanged during the analysis.
    pub fn visit_results(
        &self,
        emit: impl FnMut(CorResult) -> PyResult<()>,
    ) -> PyResult<(usize, usize)> {
        if self.sort_buf_size == 0 {
            return Err(GGCAError::new_err(
                "sort_buf_size must be greater than zero",
            ));
        }
        let _ = env_logger::try_init();
        let (gene, gem, samples) = self.datasets_and_shapes()?;
        let collect_gems = match self.collect_gem_dataset {
            Some(collect) => collect,
            None => fs::metadata(&self.gem_file_path)?.len() <= 100 * 1_048_576,
        };
        // Pearson is symmetric. Preserve both ordered tests and their identifiers
        // while computing each off-diagonal pair only once.
        let symmetric = self.is_all_vs_all
            && !self.gem_contains_cpg
            && self.correlation_method == CorrelationMethod::Pearson
            && self.gene_file_path == self.gem_file_path;
        let mut source = PairSource::new(
            gene.lazy_matrix,
            gem.lazy_matrix,
            samples,
            &self.correlation_method,
            self.is_all_vs_all,
            collect_gems,
            symmetric,
        )?;
        let scratch_dir = self.scratch_dir.clone().unwrap_or_else(std::env::temp_dir);
        let (passing, counts) = results::visit(
            &mut source,
            &self.adjustment_method,
            self.correlation_threshold,
            self.sort_buf_size,
            self.keep_top_n,
            &scratch_dir,
            emit,
        )?;
        if counts.nan != 0 {
            warn!(
                "{} combinations produced undefined correlations or p-values and were filtered",
                counts.nan
            );
        }
        Ok((passing, counts.valid))
    }

    fn datasets_and_shapes(&self) -> PyResult<(Dataset, Dataset, usize)> {
        let mut gene = Dataset::new(&self.gene_file_path, false)?;
        let gem = Dataset::new(&self.gem_file_path, self.gem_contains_cpg)?;
        let gem_sample_start = if self.gem_contains_cpg { 2 } else { 1 };
        let gene_samples = gene.headers.get(1..).unwrap_or_default();
        let gem_samples = gem.headers.get(gem_sample_start..).ok_or_else(|| {
            GGCAError::new_err("The GEM header must include an ID and any declared CpG column")
        })?;

        if gene_samples.len() != gem_samples.len() {
            return Err(GGCADiffSamplesLength::new_err(format!(
                "Datasets have different sample counts (mRNA: {}, GEM: {})",
                gene_samples.len(),
                gem_samples.len()
            )));
        }
        if gene_samples != gem_samples {
            return Err(GGCADiffSamples::new_err(
                "The datasets have different sample headers or sample order",
            ));
        }
        if gene.lazy_matrix.next_row()?.is_none() {
            return Err(GGCAError::new_err("The mRNA dataset contains no data rows"));
        }
        let samples = gene_samples.len();
        let minimum = if self.correlation_method == CorrelationMethod::Kendall {
            1
        } else {
            3
        };
        if samples < minimum {
            return Err(GGCAError::new_err(format!(
                "{} correlation requires at least {} samples",
                self.correlation_method, minimum
            )));
        }
        Ok((gene, gem, samples))
    }
}
