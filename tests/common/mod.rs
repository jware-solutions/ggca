use approx::assert_relative_eq;
use ggca::{
    adjustment::AdjustmentMethod,
    analysis::Analysis,
    correlation::{CorResult, CorrelationMethod},
    types::VecOfResults,
};
use itertools::Itertools;

type ResultRow = (String, String, f64, f64, f64);
type UnadjustedResultRow = (String, String, f64, f64);

pub type ResultTupleSimple = Vec<ResultRow>;
pub type ResultTupleWithoutAdj = Vec<UnadjustedResultRow>;

/// Generates a Vec of tuples with all the data without the CpG Sited ID
pub fn get_tuples_from_result(result: &[CorResult]) -> ResultTupleSimple {
    result
        .iter()
        .map(|elem| {
            (
                elem.gene.clone(),
                elem.gem.clone(),
                elem.correlation.unwrap(),
                elem.p_value.unwrap(),
                elem.adjusted_p_value.unwrap(),
            )
        })
        .collect()
}

/// Merges correlation and p-values result with adjustment. It's responsibility of developers to provide correct order
pub fn merge_with_adjustment(
    result: &[UnadjustedResultRow],
    adjustment_result: &[f64],
) -> ResultTupleSimple {
    result
        .iter()
        .zip(adjustment_result.iter())
        .map(|(elem, adj)| (elem.0.clone(), elem.1.clone(), elem.2, elem.3, *adj))
        .collect()
}

/// Asserts equality between 2 vec of tuples. Checks with a zip to prevent issues with floating point equality
pub fn assert_eq_results(result: &[ResultRow], expected: &[ResultRow]) {
    result.iter().zip(expected.iter()).for_each(|(a, b)| {
        assert_eq!(a.0, b.0); // mRNA
        assert_eq!(a.1, b.1); // GEM
        assert_relative_eq!(a.2, b.2, epsilon = 1e-7); // R cor.test only provides a 6/7 digit precision for correlation values
        assert_relative_eq!(a.3, b.3, epsilon = 1e-9); // P-value
        assert_relative_eq!(a.4, b.4, epsilon = 1e-9); // Adjusted p-value
    });
}

/// Sorts a vec of tuples by abs correlation descending
pub fn get_sorted_by_correlation_abs_desc(result: &[ResultRow]) -> ResultTupleSimple {
    result
        .iter()
        .sorted_by(|a, b| b.2.abs().partial_cmp(&a.2.abs()).unwrap())
        .cloned()
        .collect()
}

/// Sorts a vec of tuples by abs correlation descending and then by gene and GEM
pub fn get_sorted_by_correlation_abs_desc_gene_gem(result: &[ResultRow]) -> ResultTupleSimple {
    result
        .iter()
        .sorted_by(|a, b| {
            // If it's the same correlation value, sorts by gene and GEM
            if b.2 == a.2 {
                // If it's the same gene, sorts by GEM (ascending)
                if a.0 == b.0 {
                    a.1.partial_cmp(&b.1).unwrap()
                } else {
                    // Sorts by gene (ascending)
                    a.0.partial_cmp(&b.0).unwrap()
                }
            } else {
                // Sorts by correlation (descending)
                b.2.abs().partial_cmp(&a.2.abs()).unwrap()
            }
        })
        .cloned()
        .collect()
}

/// Computes an analysis with specific parameters, without CpG Site IDs and without truncating (keep_top_n = None)
pub fn compute_no_truncate(
    paths: (&str, &str),
    correlation_method: CorrelationMethod,
    correlation_threshold: f64,
    adjustment_method: AdjustmentMethod,
    is_all_vs_all: bool,
    collect_gem_dataset: Option<bool>,
) -> (VecOfResults, usize) {
    let (result, _, number_of_combinations_evaluated) = compute_with_top_n(
        paths,
        correlation_method,
        correlation_threshold,
        adjustment_method,
        is_all_vs_all,
        collect_gem_dataset,
        None,
    );

    (result, number_of_combinations_evaluated)
}

/// Computes an analysis with specific parameters (truncating with the `keep_top_n` parameter), without CpG Site IDs
pub fn compute_with_top_n(
    paths: (&str, &str),
    correlation_method: CorrelationMethod,
    correlation_threshold: f64,
    adjustment_method: AdjustmentMethod,
    is_all_vs_all: bool,
    collect_gem_dataset: Option<bool>,
    keep_top_n: Option<usize>,
) -> (VecOfResults, usize, usize) {
    Analysis {
        gene_file_path: paths.0.into(),
        gem_file_path: paths.1.into(),
        gem_contains_cpg: false,
        correlation_method,
        correlation_threshold,
        sort_buf_size: 2_000_000,
        adjustment_method,
        is_all_vs_all,
        collect_gem_dataset,
        keep_top_n,
        scratch_dir: None,
    }
    .compute()
    .unwrap()
}
