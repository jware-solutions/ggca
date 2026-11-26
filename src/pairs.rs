use crate::correlation::{
    get_correlation_method, CorResult, Correlation, CorrelationMethod, Pearson, PearsonStats,
};
use crate::dataset::{GGCAError, LazyMatrix};
use pyo3::PyResult;
use rayon::prelude::*;
use std::convert::TryFrom;

const BLOCK_ROWS: usize = 512;

#[derive(Clone, Copy, Debug)]
pub(crate) struct Pair {
    pub gene: u32,
    pub gem: u32,
    pub correlation: f64,
    pub p_value: f64,
}

impl Pair {
    pub fn rows(self) -> (u32, u32) {
        (self.gene, self.gem)
    }
}

struct Row {
    index: u32,
    id: String,
    cpg: Option<String>,
    samples: Vec<f64>,
    pearson: PearsonStats,
}

enum PairCorrelation {
    Pearson(Pearson),
    Other(Box<dyn Correlation>),
}

impl PairCorrelation {
    fn correlate(&self, x: &Row, y: &Row) -> (f64, f64) {
        match self {
            Self::Pearson(pearson) => {
                pearson.correlate_prepared(&x.samples, &y.samples, x.pearson, y.pearson)
            }
            Self::Other(method) => method.correlate(&x.samples, &y.samples),
        }
    }
}

#[derive(Default)]
pub(crate) struct PairCounts {
    pub valid: usize,
    pub nan: usize,
}

pub(crate) struct PairSource {
    genes: LazyMatrix,
    gems: LazyMatrix,
    resident_gems: Option<Vec<Row>>,
    method: PairCorrelation,
    all_vs_all: bool,
    symmetric: bool,
    gene_names: Vec<String>,
    gem_names: Vec<(String, Option<String>)>,
}

impl PairSource {
    pub fn new(
        genes: LazyMatrix,
        gems: LazyMatrix,
        samples: usize,
        method: &CorrelationMethod,
        all_vs_all: bool,
        collect_gems: bool,
        symmetric: bool,
    ) -> PyResult<Self> {
        let method = match method {
            CorrelationMethod::Pearson => PairCorrelation::Pearson(Pearson::new(samples)),
            _ => PairCorrelation::Other(get_correlation_method(method, samples)),
        };
        let mut source = Self {
            genes,
            gems,
            resident_gems: None,
            method,
            all_vs_all,
            symmetric,
            gene_names: Vec::new(),
            gem_names: Vec::new(),
        };
        if collect_gems {
            let pearson = matches!(source.method, PairCorrelation::Pearson(_));
            let rows = read_rows(&mut source.gems, 0, usize::MAX, pearson)?;
            source.gem_names.extend(rows.iter().map(gem_name));
            source.resident_gems = Some(rows);
        }
        Ok(source)
    }

    pub fn result(&self, pair: Pair, adjusted: f64) -> CorResult {
        let (gem, cpg) = &self.gem_names[pair.gem as usize];
        CorResult {
            gene: self.gene_names[pair.gene as usize].clone(),
            gem: gem.clone(),
            cpg_site_id: cpg.clone(),
            correlation: Some(pair.correlation),
            p_value: Some(pair.p_value),
            adjusted_p_value: Some(adjusted),
        }
    }

    pub fn visit(&mut self, mut visit: impl FnMut(Pair) -> PyResult<()>) -> PyResult<PairCounts> {
        self.genes.rewind()?;
        let pearson = matches!(self.method, PairCorrelation::Pearson(_));
        let mut counts = PairCounts::default();
        let mut gene_start = 0;
        let mut batches = Vec::new();
        let symmetric = self.symmetric;
        let all_vs_all = self.all_vs_all;
        let method = &self.method;
        loop {
            let position = self.genes.position();
            let genes = read_rows(&mut self.genes, gene_start, BLOCK_ROWS, pearson)?;
            if genes.is_empty() {
                break;
            }
            if gene_start == self.gene_names.len() {
                self.gene_names
                    .extend(genes.iter().map(|row| row.id.clone()));
            }

            let mut process_block = |gems: &[Row]| -> PyResult<()> {
                genes
                    .par_iter()
                    .map(|gene| Self::correlate_row(method, gene, gems, all_vs_all, symmetric))
                    .collect_into_vec(&mut batches);
                for (pairs, nan) in batches.drain(..) {
                    counts.nan += nan;
                    counts.valid += pairs.len();
                    for pair in pairs {
                        visit(pair)?;
                        if symmetric && pair.gene != pair.gem {
                            counts.valid += 1;
                            visit(Pair {
                                gene: pair.gem,
                                gem: pair.gene,
                                ..pair
                            })?;
                        }
                    }
                }
                Ok(())
            };

            let gem_start = if self.symmetric { gene_start } else { 0 };
            if let Some(gems) = &self.resident_gems {
                for block in gems[gem_start..].chunks(BLOCK_ROWS) {
                    process_block(block)?;
                }
            } else {
                if self.symmetric {
                    self.gems.seek(position)?;
                } else {
                    self.gems.rewind()?;
                }
                let mut gem_start = gem_start;
                loop {
                    let gems = read_rows(&mut self.gems, gem_start, BLOCK_ROWS, pearson)?;
                    if gems.is_empty() {
                        break;
                    }
                    if gene_start == 0 && gem_start == self.gem_names.len() {
                        self.gem_names.extend(gems.iter().map(gem_name));
                    }
                    process_block(&gems)?;
                    gem_start += gems.len();
                }
            }
            gene_start += genes.len();
        }
        Ok(counts)
    }

    fn correlate_row(
        method: &PairCorrelation,
        gene: &Row,
        gems: &[Row],
        all_vs_all: bool,
        symmetric: bool,
    ) -> (Vec<Pair>, usize) {
        let mut pairs = Vec::new();
        let mut nan = 0;
        for gem in gems {
            if (symmetric && gem.index < gene.index) || (!all_vs_all && gem.id != gene.id) {
                continue;
            }
            let (correlation, p_value) = method.correlate(gene, gem);
            if p_value.is_nan() || correlation.is_nan() {
                nan += if symmetric && gene.index != gem.index {
                    2
                } else {
                    1
                };
            } else {
                pairs.push(Pair {
                    gene: gene.index,
                    gem: gem.index,
                    correlation,
                    p_value,
                });
            }
        }
        (pairs, nan)
    }
}

fn gem_name(row: &Row) -> (String, Option<String>) {
    (row.id.clone(), row.cpg.clone())
}

fn read_rows(
    matrix: &mut LazyMatrix,
    start: usize,
    limit: usize,
    pearson: bool,
) -> PyResult<Vec<Row>> {
    let mut rows = Vec::new();
    for offset in 0..limit {
        let Some((id, cpg, samples)) = matrix.next_row()? else {
            break;
        };
        let index = u32::try_from(start + offset)
            .map_err(|_| GGCAError::new_err("Dataset exceeds the maximum of 2^32 rows"))?;
        let stats = if pearson {
            PearsonStats::new(&samples)
        } else {
            PearsonStats::default()
        };
        rows.push(Row {
            index,
            id,
            cpg,
            samples,
            pearson: stats,
        });
    }
    Ok(rows)
}
