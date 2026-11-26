use ggca::{
    adjustment::AdjustmentMethod,
    analysis::Analysis,
    correlation::{CorResult, CorrelationMethod},
};
use pyo3::exceptions::PyValueError;
use std::fs;
use std::path::Path;

const GENES: [&str; 3] = ["z", "a", "b"];
const HEADER: &str = "id\ts1\ts2\ts3\ts4\ts5\n";

fn test_inputs(dir: &Path) -> Analysis {
    let gene_file = dir.join("genes.tsv");
    let gem_file = dir.join("gems.tsv");
    fs::write(
        &gene_file,
        format!(
            "{HEADER}z\t1\t2\t3\t4\t5\na\t3\t1\t4\t2\t5\nb\t5\t1\t3\t4\t2\nflat\t1\t1\t1\t1\t1\n"
        ),
    )
    .unwrap();
    let mut gems = HEADER.replace("id\t", "id\tcpg\t");
    for index in 0..45 {
        let samples = match index {
            0 => "1\t1\t1\t1\t1",
            1 => "1\tNaN\t1\t2\t3",
            _ if index % 2 == 0 => "1\t2\t4\t3\t5",
            _ => "5\t4\t2\t3\t1",
        };
        gems.push_str(&format!("{}\t{index}\t{samples}\n", GENES[index % 3]));
    }
    fs::write(&gem_file, gems).unwrap();

    Analysis {
        gene_file_path: gene_file.to_str().unwrap().into(),
        gem_file_path: gem_file.to_str().unwrap().into(),
        gem_contains_cpg: true,
        correlation_method: CorrelationMethod::Pearson,
        correlation_threshold: 0.5,
        sort_buf_size: 10_000,
        adjustment_method: AdjustmentMethod::BenjaminiHochberg,
        is_all_vs_all: true,
        collect_gem_dataset: Some(true),
        keep_top_n: None,
        scratch_dir: None,
    }
}

fn sort_top(results: &mut [CorResult]) {
    let input_order = |result: &CorResult| {
        (
            GENES.iter().position(|gene| *gene == result.gene).unwrap(),
            result
                .cpg_site_id
                .as_ref()
                .unwrap()
                .parse::<usize>()
                .unwrap(),
        )
    };
    results.sort_by(|a, b| {
        b.abs_correlation()
            .total_cmp(&a.abs_correlation())
            .then_with(|| input_order(a).cmp(&input_order(b)))
    });
}

/// Force spills through multiple merge levels and compare disk results with a RAM run.
/// Check the counts, CpG IDs, p-values, and top-N boundaries across all adjustment
/// methods in both all-vs-all and matching-only mode. Constant and NaN rows are excluded.
#[test]
fn multiple_merge_levels_preserve_values_counts_and_top_n() {
    let temp = tempfile::tempdir().unwrap();
    let scratch = tempfile::tempdir_in(temp.path()).unwrap();
    let mut analysis = test_inputs(temp.path());

    for method in [
        AdjustmentMethod::BenjaminiHochberg,
        AdjustmentMethod::BenjaminiYekutieli,
        AdjustmentMethod::Bonferroni,
    ] {
        for all_vs_all in [true, false] {
            analysis.adjustment_method = method.clone();
            analysis.is_all_vs_all = all_vs_all;
            analysis.correlation_threshold = 0.5;
            analysis.collect_gem_dataset = Some(true);
            analysis.sort_buf_size = 10_000;
            analysis.keep_top_n = None;
            analysis.scratch_dir = None;
            let (mut expected, _, evaluated) = analysis.compute().unwrap();
            assert_eq!(evaluated, if all_vs_all { 129 } else { 43 });

            analysis.collect_gem_dataset = Some(false);
            analysis.sort_buf_size = 2;
            analysis.scratch_dir = Some(scratch.path().to_owned());
            let mut streamed = Vec::new();
            let counts = analysis
                .visit_results(|result| {
                    streamed.push(result);
                    Ok(())
                })
                .unwrap();
            assert_eq!(streamed, expected);
            assert_eq!(counts, (expected.len(), evaluated));

            let passing = expected.len();
            sort_top(&mut expected);
            for top in [0, 1, 3, passing + 1] {
                analysis.keep_top_n = Some(top);
                let (actual, before_truncation, valid) = analysis.compute().unwrap();
                assert_eq!(actual, expected[..top.min(passing)]);
                assert_eq!(before_truncation, passing);
                assert_eq!(valid, evaluated);
                assert_eq!(fs::read_dir(scratch.path()).unwrap().count(), 0);
            }
        }
    }
}

/// Place two valid rows in different blocks to exercise the same-file Pearson shortcut.
/// Both pair directions must count, and equal absolute correlations must follow input
/// row order at the top-N cutoff in disk mode, RAM mode, and the two-file baseline.
#[test]
fn symmetric_blocks_emit_both_orders_and_break_ties_by_input_row() {
    let temp = tempfile::tempdir().unwrap();
    let file = temp.path().join("symmetric.tsv");
    let duplicate = temp.path().join("copy.tsv");
    let mut data = format!("{HEADER}z\t1\t2\t3\t4\t5\n");
    for index in 1..512 {
        data.push_str(&format!("constant{index}\t1\t1\t1\t1\t1\n"));
    }
    data.push_str("a\t5\t4\t3\t2\t1\n");
    fs::write(&file, &data).unwrap();
    fs::write(&duplicate, data).unwrap();

    let mut analysis = test_inputs(temp.path());
    analysis.gene_file_path = file.to_str().unwrap().into();
    analysis.gem_file_path = analysis.gene_file_path.clone();
    analysis.gem_contains_cpg = false;
    analysis.collect_gem_dataset = Some(false);
    analysis.keep_top_n = Some(3);
    analysis.sort_buf_size = 1;
    let (symmetric, passing, evaluated) = analysis.compute().unwrap();
    assert_eq!((passing, evaluated), (4, 4));
    let names: Vec<_> = symmetric
        .iter()
        .map(|pair| (pair.gene.as_str(), pair.gem.as_str()))
        .collect();
    assert_eq!(names, [("z", "z"), ("z", "a"), ("a", "z")]);
    assert!(symmetric
        .iter()
        .all(|pair| pair.adjusted_p_value == Some(0.0)));

    for collect in [false, true] {
        analysis.collect_gem_dataset = Some(collect);
        assert_eq!(analysis.compute().unwrap(), (symmetric.clone(), 4, 4));
    }
    analysis.gem_file_path = duplicate.to_str().unwrap().into();
    assert_eq!(analysis.compute().unwrap(), (symmetric, 4, 4));
}

/// Stop a streaming run after it has spilled and verify that the callback error
/// propagates and scratch is cleaned up. A file used as the scratch directory must
/// also produce an error naming the supplied path.
#[test]
fn spill_cleanup_on_callback_error_and_scratch_error() {
    let temp = tempfile::tempdir().unwrap();
    let scratch = tempfile::tempdir_in(temp.path()).unwrap();
    let mut analysis = test_inputs(temp.path());
    analysis.sort_buf_size = 2;
    analysis.scratch_dir = Some(scratch.path().to_owned());

    let error = analysis
        .visit_results(|_| {
            assert!(fs::read_dir(scratch.path()).unwrap().next().is_some());
            Err(PyValueError::new_err("stop streaming"))
        })
        .unwrap_err();
    pyo3::prepare_freethreaded_python();
    assert!(error.to_string().contains("stop streaming"));
    assert_eq!(fs::read_dir(scratch.path()).unwrap().count(), 0);

    let bad_path = temp.path().join("not-a-directory");
    fs::write(&bad_path, "occupied").unwrap();
    analysis.scratch_dir = Some(bad_path);
    let error = analysis.compute().unwrap_err();
    assert!(error.to_string().contains("Correlation scratch I/O failed"));
    assert!(error.to_string().contains("not-a-directory"));
}

/// Put a malformed sample after a full block has generated spills. The parser must
/// report the original line and column, and the failure must remove any prior runs.
#[test]
fn malformed_sample_reports_file_location_and_releases_runs() {
    let temp = tempfile::tempdir().unwrap();
    let scratch = tempfile::tempdir_in(temp.path()).unwrap();
    let mut analysis = test_inputs(temp.path());
    analysis.collect_gem_dataset = Some(false);
    analysis.sort_buf_size = 2;
    analysis.scratch_dir = Some(scratch.path().to_owned());
    let mut gems = HEADER.replace("id\t", "id\tcpg\t");
    for index in 0..512 {
        gems.push_str(&format!("z\t{index}\t1\t2\t3\t4\t5\n"));
    }
    gems.push_str("z\tbroken\t1\t2\tbad\t4\t5\n");
    fs::write(&analysis.gem_file_path, gems).unwrap();

    pyo3::prepare_freethreaded_python();
    let error = analysis.compute().unwrap_err();
    assert!(error.to_string().contains("line 514, column 5"));
    assert_eq!(fs::read_dir(scratch.path()).unwrap().count(), 0);
}
