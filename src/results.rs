use crate::adjustment::{get_adjustment_method, AdjustmentMethod};
use crate::correlation::CorResult;
use crate::dataset::GGCAError;
use crate::pairs::{Pair, PairCounts, PairSource};
use crate::spill::{push_bounded, Sorter, SpillRecord};
use pyo3::PyResult;
use std::cmp::{Ordering, Reverse};
use std::collections::BinaryHeap;
use std::convert::TryInto;
use std::io::{self, Read, Write};
use std::path::Path;

pub(crate) fn visit(
    source: &mut PairSource,
    method: &AdjustmentMethod,
    threshold: f64,
    buffer_size: usize,
    top_n: Option<usize>,
    scratch: &Path,
    mut emit: impl FnMut(CorResult) -> PyResult<()>,
) -> PyResult<(usize, PairCounts)> {
    if let Some(top_n) = top_n {
        return visit_top(source, method, threshold, buffer_size, top_n, scratch, emit);
    }

    let ranked = *method != AdjustmentMethod::Bonferroni;
    let compare = if ranked {
        descending_p_then_rows
    } else {
        by_rows
    };
    let mut sorter = Sorter::new(buffer_size, compare, scratch);
    let counts = source.visit(|pair| {
        // Bonferroni only needs the total test count. Store only reportable pairs.
        if ranked || passes_threshold(pair, threshold) {
            sorter.push(pair)?;
        }
        Ok(())
    })?;

    let mut adjustment = get_adjustment_method(method, counts.valid as f64);
    let mut rank = 0;
    let mut passing = 0;
    sorter.visit_sorted(|pair| {
        let q = adjustment.adjust(pair.p_value, rank);
        rank += 1;
        if passes_threshold(pair, threshold) {
            passing += 1;
            emit(source.result(pair, q))?;
        }
        Ok(())
    })?;
    Ok((passing, counts))
}

fn visit_top(
    source: &mut PairSource,
    method: &AdjustmentMethod,
    threshold: f64,
    buffer_size: usize,
    top_n: usize,
    scratch: &Path,
    mut emit: impl FnMut(CorResult) -> PyResult<()>,
) -> PyResult<(usize, PairCounts)> {
    let ranked = *method != AdjustmentMethod::Bonferroni;
    let mut p_values = (ranked && top_n != 0).then(Vec::new);
    let mut passing = 0;
    let mut top = BinaryHeap::<Reverse<TopPair>>::new();
    let counts = source.visit(|pair| {
        if let Some(values) = &mut p_values {
            if values.len() == buffer_size {
                p_values = None;
            } else {
                push_bounded(values, buffer_size, pair.p_value);
            }
        }
        if passes_threshold(pair, threshold) {
            passing += 1;
            let candidate = Reverse(TopPair(pair));
            if top.len() < top_n {
                top.push(candidate);
            } else if let Some(mut worst) = top.peek_mut() {
                if candidate < *worst {
                    *worst = candidate;
                }
            }
        }
        Ok(())
    })?;

    let mut top: Vec<_> = top
        .into_sorted_vec()
        .into_iter()
        .map(|Reverse(TopPair(pair))| (pair, 0.0))
        .collect();
    if !ranked {
        let mut adjustment = get_adjustment_method(method, counts.valid as f64);
        for (pair, q) in &mut top {
            *q = adjustment.adjust(pair.p_value, 0);
        }
    } else if top.iter().any(|(pair, _)| pair.p_value != 0.0) {
        adjust_top(
            source,
            method,
            buffer_size,
            scratch,
            counts.valid,
            p_values,
            &mut top,
        )?;
    }
    for (pair, q) in top {
        emit(source.result(pair, q))?;
    }
    Ok((passing, counts))
}

fn adjust_top(
    source: &mut PairSource,
    method: &AdjustmentMethod,
    buffer_size: usize,
    scratch: &Path,
    evaluated: usize,
    cached: Option<Vec<f64>>,
    top: &mut [(Pair, f64)],
) -> PyResult<()> {
    let mut queries: Vec<_> = (0..top.len()).collect();
    queries.sort_unstable_by(|&a, &b| top[b].0.p_value.total_cmp(&top[a].0.p_value));
    let highest_p = top[queries[0]].0.p_value;

    // The largest selected p-value has at least top.len() tests at or below it.
    // Its adjustment at that minimum rank is an upper bound on every selected q-value.
    // Larger raw p-values cannot tighten that bound, but still count in the total.
    let mut adjustment = get_adjustment_method(method, evaluated as f64);
    let cutoff = adjustment.adjust(highest_p, evaluated - top.len());
    let mut sorter = Sorter::new(buffer_size, |a: &f64, b: &f64| b.total_cmp(a), scratch);
    let mut kept = 0;
    let mut push = |p: f64| -> PyResult<()> {
        if p <= cutoff {
            sorter.push(p)?;
            kept += 1;
        }
        Ok(())
    };
    if let Some(values) = cached {
        values.into_iter().try_for_each(push)?;
    } else {
        let replayed = source.visit(|pair| push(pair.p_value))?.valid;
        if replayed != evaluated {
            return Err(GGCAError::new_err(
                "The number of valid pairs changed when rereading the inputs",
            ));
        }
    }

    let mut rank = evaluated - kept;
    let mut queries = queries.into_iter().peekable();
    // Seeding the running minimum with the cutoff preserves each selected q-value,
    // which is already at or below the cutoff.
    sorter.visit_sorted(|p| {
        let q = adjustment.adjust(p, rank);
        rank += 1;
        while let Some(&index) = queries.peek() {
            if top[index].0.p_value != p {
                break;
            }
            top[index].1 = q;
            queries.next();
        }
        Ok(())
    })?;
    if queries.peek().is_some() {
        return Err(GGCAError::new_err(
            "Selected p-values changed when rereading the inputs",
        ));
    }
    Ok(())
}

fn passes_threshold(pair: Pair, threshold: f64) -> bool {
    pair.correlation.abs() >= threshold
}

fn by_rows(a: &Pair, b: &Pair) -> Ordering {
    a.rows().cmp(&b.rows())
}

fn descending_p_then_rows(a: &Pair, b: &Pair) -> Ordering {
    b.p_value.total_cmp(&a.p_value).then_with(|| by_rows(a, b))
}

struct TopPair(Pair);

impl Ord for TopPair {
    fn cmp(&self, other: &Self) -> Ordering {
        self.0
            .correlation
            .abs()
            .total_cmp(&other.0.correlation.abs())
            .then_with(|| by_rows(&other.0, &self.0))
    }
}

impl PartialOrd for TopPair {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl PartialEq for TopPair {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl Eq for TopPair {}

impl SpillRecord for Pair {
    fn write_to(self, output: &mut impl Write) -> io::Result<()> {
        let mut record = [0; 24];
        record[..4].copy_from_slice(&self.gene.to_le_bytes());
        record[4..8].copy_from_slice(&self.gem.to_le_bytes());
        record[8..16].copy_from_slice(&self.correlation.to_le_bytes());
        record[16..].copy_from_slice(&self.p_value.to_le_bytes());
        output.write_all(&record)
    }

    fn read_from(input: &mut impl Read) -> io::Result<Self> {
        let mut record = [0; 24];
        input.read_exact(&mut record)?;
        Ok(Self {
            gene: u32::from_le_bytes(record[..4].try_into().unwrap()),
            gem: u32::from_le_bytes(record[4..8].try_into().unwrap()),
            correlation: f64::from_le_bytes(record[8..16].try_into().unwrap()),
            p_value: f64::from_le_bytes(record[16..].try_into().unwrap()),
        })
    }
}

impl SpillRecord for f64 {
    fn write_to(self, output: &mut impl Write) -> io::Result<()> {
        output.write_all(&self.to_le_bytes())
    }

    fn read_from(input: &mut impl Read) -> io::Result<Self> {
        let mut record = [0; 8];
        input.read_exact(&mut record)?;
        Ok(f64::from_le_bytes(record))
    }
}
