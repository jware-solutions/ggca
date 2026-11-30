use crate::types::TupleExpressionValues;
use csv::{Position, Reader, ReaderBuilder, StringRecord};
use pyo3::{create_exception, exceptions::PyException, PyErr, PyResult};
use std::fs::File;

create_exception!(ggca, GGCAError, PyException);

pub struct LazyMatrix {
    path: String,
    gem_contains_cpg: bool,
    reader: Reader<File>,
    record: StringRecord,
    data_start: Position,
}

impl LazyMatrix {
    pub(crate) fn open(path: &str, gem_contains_cpg: bool) -> PyResult<(Vec<String>, Self)> {
        let mut reader = ReaderBuilder::new()
            .buffer_capacity(65_536)
            .delimiter(b'\t')
            .from_path(path)
            .map_err(|error| dataset_error(path, error))?;
        let headers = reader
            .headers()
            .map_err(|error| dataset_error(path, error))?
            .iter()
            .map(str::to_owned)
            .collect();
        let data_start = reader.position().clone();
        Ok((
            headers,
            Self {
                path: path.to_owned(),
                gem_contains_cpg,
                reader,
                record: StringRecord::new(),
                data_start,
            },
        ))
    }

    pub(crate) fn position(&self) -> Position {
        self.reader.position().clone()
    }

    pub(crate) fn seek(&mut self, position: Position) -> PyResult<()> {
        self.reader
            .seek(position)
            .map_err(|error| dataset_error(&self.path, error))
    }

    pub(crate) fn rewind(&mut self) -> PyResult<()> {
        self.seek(self.data_start.clone())
    }

    pub(crate) fn next_row(&mut self) -> PyResult<Option<TupleExpressionValues>> {
        if !self
            .reader
            .read_record(&mut self.record)
            .map_err(|error| dataset_error(&self.path, error))?
        {
            return Ok(None);
        }

        let sample_start = if self.gem_contains_cpg { 2 } else { 1 };
        if self.record.len() < sample_start {
            return Err(dataset_error(
                &self.path,
                "a row is missing its ID or CpG column",
            ));
        }
        let mut cells = self.record.iter();
        let id = cells.next().unwrap().to_owned();
        let cpg = if self.gem_contains_cpg {
            Some(cells.next().unwrap().to_owned())
        } else {
            None
        };
        let mut values = Vec::with_capacity(self.record.len() - sample_start);
        for (index, cell) in cells.enumerate() {
            let value = fast_float2::parse(cell).map_err(|_| {
                let line = self.record.position().map_or(0, Position::line);
                dataset_error(
                    &self.path,
                    format!(
                        "line {}, column {} has an invalid sample value '{}'",
                        line,
                        index + sample_start + 1,
                        cell
                    ),
                )
            })?;
            values.push(value);
        }
        Ok(Some((id, cpg, values)))
    }
}

impl Iterator for LazyMatrix {
    type Item = TupleExpressionValues;

    fn next(&mut self) -> Option<Self::Item> {
        self.next_row().unwrap()
    }
}

impl Clone for LazyMatrix {
    fn clone(&self) -> Self {
        Self::open(&self.path, self.gem_contains_cpg).unwrap().1
    }
}

fn dataset_error(path: &str, error: impl std::fmt::Display) -> PyErr {
    GGCAError::new_err(format!("Dataset '{}': {}", path, error))
}

pub struct Dataset {
    pub headers: Vec<String>,
    pub lazy_matrix: LazyMatrix,
}

impl Dataset {
    pub fn new(path: &str, gem_contains_cpg: bool) -> PyResult<Self> {
        let (headers, lazy_matrix) = LazyMatrix::open(path, gem_contains_cpg)?;
        Ok(Self {
            headers,
            lazy_matrix,
        })
    }
}
