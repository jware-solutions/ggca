use crate::dataset::GGCAError;
use pyo3::PyResult;
use rayon::prelude::*;
use std::cmp::Ordering;
use std::collections::BinaryHeap;
use std::fs::File;
use std::io::{self, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use tempfile::{NamedTempFile, TempDir, TempPath};

pub(crate) const MERGE_FAN_IN: usize = 32;
const IO_BUFFER_SIZE: usize = 64 * 1024;

type Compare<T> = fn(&T, &T) -> Ordering;

pub(crate) trait SpillRecord: Copy + Send {
    fn write_to(self, output: &mut impl Write) -> io::Result<()>;
    fn read_from(input: &mut impl io::Read) -> io::Result<Self>;
}

struct Run {
    path: TempPath,
    records: usize,
}

struct Head<T> {
    value: T,
    run: usize,
    compare: Compare<T>,
}

impl<T> Ord for Head<T> {
    fn cmp(&self, other: &Self) -> Ordering {
        (self.compare)(&other.value, &self.value).then_with(|| other.run.cmp(&self.run))
    }
}

impl<T> PartialOrd for Head<T> {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl<T> PartialEq for Head<T> {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl<T> Eq for Head<T> {}

pub(crate) struct Sorter<T> {
    buffer: Vec<T>,
    limit: usize,
    compare: Compare<T>,
    levels: Vec<Vec<Run>>,
    scratch: PathBuf,
    directory: Option<TempDir>,
}

impl<T: SpillRecord> Sorter<T> {
    pub fn new(limit: usize, compare: Compare<T>, scratch: &Path) -> Self {
        Self {
            buffer: Vec::new(),
            limit,
            compare,
            levels: Vec::new(),
            scratch: scratch.to_owned(),
            directory: None,
        }
    }

    pub fn push(&mut self, value: T) -> PyResult<()> {
        if self.buffer.len() == self.limit {
            self.spill()?;
        }
        push_bounded(&mut self.buffer, self.limit, value);
        Ok(())
    }

    pub fn visit_sorted(mut self, mut visit: impl FnMut(T) -> PyResult<()>) -> PyResult<()> {
        if self.levels.is_empty() {
            self.buffer.par_sort_unstable_by(self.compare);
            return self.buffer.into_iter().try_for_each(visit);
        }
        if !self.buffer.is_empty() {
            self.spill()?;
        }

        let mut runs: Vec<_> = self.levels.drain(..).flatten().collect();
        // Online compaction bounds the number of outstanding runs even with tiny buffers.
        // Consolidate remaining levels before opening the final merge.
        while runs.len() > MERGE_FAN_IN {
            let mut next = Vec::new();
            let mut pending = runs.into_iter();
            loop {
                let group: Vec<_> = pending.by_ref().take(MERGE_FAN_IN).collect();
                if group.is_empty() {
                    break;
                }
                next.push(self.compact(group)?);
            }
            runs = next;
        }
        Merge::new(&runs, self.compare)
            .map_err(|error| self.io_error(error))?
            .try_for_each(|record| visit(record.map_err(|error| self.io_error(error))?))
    }

    fn spill(&mut self) -> PyResult<()> {
        let mut buffer = std::mem::take(&mut self.buffer);
        buffer.par_sort_unstable_by(self.compare);
        let count = buffer.len();
        let run = self.write_run(buffer.drain(..).map(Ok), count)?;
        self.buffer = buffer;

        let mut level = 0;
        let mut run = run;
        loop {
            if self.levels.len() == level {
                self.levels.push(Vec::new());
            }
            let runs = &mut self.levels[level];
            runs.push(run);
            if runs.len() < MERGE_FAN_IN {
                return Ok(());
            }
            let group = std::mem::take(runs);
            run = self.compact(group)?;
            level += 1;
        }
    }

    fn compact(&mut self, mut runs: Vec<Run>) -> PyResult<Run> {
        if runs.len() == 1 {
            return Ok(runs.pop().unwrap());
        }
        let count = runs.iter().map(|run| run.records).sum();
        let records = Merge::new(&runs, self.compare).map_err(|error| self.io_error(error))?;
        self.write_run(records, count)
    }

    fn write_run(
        &mut self,
        records: impl Iterator<Item = io::Result<T>>,
        count: usize,
    ) -> PyResult<Run> {
        if self.directory.is_none() {
            self.directory = Some(
                tempfile::Builder::new()
                    .prefix("ggca-")
                    .tempdir_in(&self.scratch)
                    .map_err(|error| self.io_error(error))?,
            );
        }
        let mut file = NamedTempFile::new_in(self.directory.as_ref().unwrap().path())
            .map_err(|error| self.io_error(error))?;
        let mut writer = BufWriter::with_capacity(IO_BUFFER_SIZE, file.as_file_mut());
        for record in records {
            record
                .and_then(|record| record.write_to(&mut writer))
                .map_err(|error| self.io_error(error))?;
        }
        writer.flush().map_err(|error| self.io_error(error))?;
        drop(writer);
        Ok(Run {
            path: file.into_temp_path(),
            records: count,
        })
    }

    fn io_error(&self, error: io::Error) -> pyo3::PyErr {
        GGCAError::new_err(format!(
            "Correlation scratch I/O failed in '{}': {}",
            self.scratch.display(),
            error
        ))
    }
}

pub(crate) fn push_bounded<T>(buffer: &mut Vec<T>, limit: usize, value: T) {
    let capacity = buffer.capacity();
    if buffer.len() == capacity {
        let next = capacity.saturating_mul(2).max(4).min(limit);
        buffer.reserve_exact(next - buffer.len());
    }
    buffer.push(value);
}

struct Merge<T> {
    readers: Vec<(BufReader<File>, usize)>,
    heads: BinaryHeap<Head<T>>,
}

impl<T: SpillRecord> Merge<T> {
    fn new(runs: &[Run], compare: Compare<T>) -> io::Result<Self> {
        let mut readers = Vec::with_capacity(runs.len());
        let mut heads = Vec::with_capacity(runs.len());
        for (run_idx, run) in runs.iter().enumerate() {
            let file = File::open(&run.path)?;
            let mut reader = BufReader::with_capacity(IO_BUFFER_SIZE, file);
            let value = T::read_from(&mut reader)?;
            readers.push((reader, run.records - 1));
            heads.push(Head {
                value,
                run: run_idx,
                compare,
            });
        }
        Ok(Self {
            readers,
            heads: BinaryHeap::from(heads),
        })
    }
}

impl<T: SpillRecord> Iterator for Merge<T> {
    type Item = io::Result<T>;

    fn next(&mut self) -> Option<Self::Item> {
        let mut head = self.heads.peek_mut()?;
        let value = head.value;
        let (input, left) = &mut self.readers[head.run];
        if *left == 0 {
            std::collections::binary_heap::PeekMut::pop(head);
        } else {
            *left -= 1;
            match T::read_from(input) {
                Ok(next) => head.value = next,
                Err(error) => {
                    drop(head);
                    self.heads.clear();
                    return Some(Err(error));
                }
            }
        }
        Some(Ok(value))
    }
}
