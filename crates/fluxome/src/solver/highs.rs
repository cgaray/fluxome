//! The HiGHS backend, over its C API.
//!
//! A HiGHS instance keeps its basis between runs, so changing bounds or the
//! objective and running again hot-starts. The LP is mirrored on the Rust
//! side, along with the last basis, so that a clone can rebuild an instance
//! without touching the original's.
//!
//! The only unsafe code in fluxome: calls into the HiGHS C library.
#![allow(unsafe_code)]

use std::any::Any;
use std::ffi::{CString, c_void};
use std::time::Duration;

use highs_sys::*;

use super::{LpSolution, LpSolver, not_optimal};
use crate::Error;
use crate::problem::Status;

#[derive(Debug, Clone)]
struct Mirror {
    lower: Vec<f64>,
    upper: Vec<f64>,
    cost: Vec<f64>,
    integer: Vec<bool>,
    rows: Vec<(Vec<HighsInt>, Vec<f64>, f64, f64)>,
    maximize: bool,
    threads: usize,
    time_limit: Option<Duration>,
    keep_incumbent: bool,
    /// Column and row statuses after the last optimal solve.
    basis: Option<(Vec<HighsInt>, Vec<HighsInt>)>,
}

/// An LP solved with [HiGHS](https://highs.dev) (the `highs` feature).
#[derive(Debug)]
pub struct HighsLp {
    ptr: *mut c_void,
    mirror: Mirror,
}

// SAFETY: a HiGHS instance has no thread affinity. `&self` methods read the
// Rust-side mirror; the one that reads HiGHS (`has_feasible_solution`) is
// called only from `solve`, under `&mut self`.
unsafe impl Send for HighsLp {}
unsafe impl Sync for HighsLp {}

impl Drop for HighsLp {
    fn drop(&mut self) {
        // SAFETY: `ptr` came from Highs_create and is destroyed once.
        unsafe { Highs_destroy(self.ptr) }
    }
}

impl Default for HighsLp {
    fn default() -> Self {
        Self::new()
    }
}

impl HighsLp {
    pub fn new() -> HighsLp {
        let mirror = Mirror {
            lower: vec![],
            upper: vec![],
            cost: vec![],
            integer: vec![],
            rows: vec![],
            maximize: true,
            threads: 0,
            time_limit: None,
            keep_incumbent: false,
            basis: None,
        };
        let mut lp = HighsLp { ptr: unsafe { Highs_create() }, mirror };
        lp.configure();
        // SAFETY: valid instance; HiGHS starts out minimizing
        unsafe { Highs_changeObjectiveSense(lp.ptr, sense(true)) };
        lp
    }

    /// Sets a HiGHS option, e.g. `("primal_feasibility_tolerance", "1e-9")`
    /// or `("simplex_strategy", "4")`; an error if HiGHS rejects it.
    pub fn set_option(&mut self, name: &str, value: &str) -> Result<(), Error> {
        let bad = || Error::Solver(format!("HiGHS rejected option {name:?} = {value:?}"));
        let c_name = CString::new(name).map_err(|_| bad())?;
        let mut kind: HighsInt = -1;
        // SAFETY: valid instance, NUL-terminated name, and an out pointer.
        if unsafe { Highs_getOptionType(self.ptr, c_name.as_ptr(), &mut kind) } == STATUS_ERROR {
            return Err(Error::Solver(format!("HiGHS has no option {name:?}")));
        }
        // SAFETY: as above, with the setter of the option's type.
        let status = unsafe {
            match kind {
                0 => {
                    let v = match value {
                        "true" | "on" | "1" => 1,
                        "false" | "off" | "0" => 0,
                        _ => return Err(bad()),
                    };
                    Highs_setBoolOptionValue(self.ptr, c_name.as_ptr(), v)
                }
                1 => Highs_setIntOptionValue(self.ptr, c_name.as_ptr(), value.parse().map_err(|_| bad())?),
                2 => Highs_setDoubleOptionValue(self.ptr, c_name.as_ptr(), value.parse().map_err(|_| bad())?),
                _ => {
                    let v = CString::new(value).map_err(|_| bad())?;
                    Highs_setStringOptionValue(self.ptr, c_name.as_ptr(), v.as_ptr())
                }
            }
        };
        if status == STATUS_ERROR { Err(bad()) } else { Ok(()) }
    }

    /// Whether HiGHS holds a feasible primal solution.
    fn has_feasible_solution(&self) -> bool {
        let name = CString::new("primal_solution_status").expect("no NUL");
        let mut status: HighsInt = 0;
        // SAFETY: valid instance, NUL-terminated name, and an out pointer.
        unsafe { Highs_getIntInfoValue(self.ptr, name.as_ptr(), &mut status) };
        status == SOLUTION_STATUS_FEASIBLE
    }

    fn configure(&mut self) {
        let _ = self.set_option("output_flag", "false");
        let limit = self.mirror.time_limit.map_or(f64::INFINITY, |d| d.as_secs_f64());
        let _ = self.set_option("time_limit", &limit.to_string());
    }
}

fn sense(maximize: bool) -> HighsInt {
    if maximize { OBJECTIVE_SENSE_MAXIMIZE } else { OBJECTIVE_SENSE_MINIMIZE }
}

impl LpSolver for HighsLp {
    fn name(&self) -> &'static str {
        "highs"
    }

    fn boxed_clone(&self) -> Box<dyn LpSolver> {
        let mut lp = HighsLp::new();
        let m = &self.mirror;
        lp.mirror.time_limit = m.time_limit;
        lp.mirror.threads = m.threads;
        lp.mirror.keep_incumbent = m.keep_incumbent;
        lp.configure();
        for j in 0..m.cost.len() {
            lp.add_column(m.lower[j], m.upper[j], m.cost[j]);
            if m.integer[j] {
                lp.set_integer(j, true);
            }
        }
        for (idx, val, lower, upper) in &m.rows {
            // SAFETY: index and value arrays have the same length.
            unsafe { Highs_addRow(lp.ptr, *lower, *upper, idx.len() as HighsInt, idx.as_ptr(), val.as_ptr()) };
        }
        lp.mirror.rows = m.rows.clone();
        lp.mirror.maximize = m.maximize;
        // SAFETY: valid instance.
        unsafe { Highs_changeObjectiveSense(lp.ptr, sense(m.maximize)) };
        if let Some((cols, rows)) = &m.basis {
            // SAFETY: the arrays have one status per column and per row.
            if unsafe { Highs_setBasis(lp.ptr, cols.as_ptr(), rows.as_ptr()) } != STATUS_ERROR {
                lp.mirror.basis = m.basis.clone();
            }
        }
        Box::new(lp)
    }

    fn num_columns(&self) -> usize {
        self.mirror.cost.len()
    }

    fn num_rows(&self) -> usize {
        self.mirror.rows.len()
    }

    fn add_column(&mut self, lower: f64, upper: f64, objective: f64) -> usize {
        // SAFETY: a column without coefficients.
        unsafe { Highs_addCol(self.ptr, objective, lower, upper, 0, std::ptr::null(), std::ptr::null()) };
        let m = &mut self.mirror;
        m.lower.push(lower);
        m.upper.push(upper);
        m.cost.push(objective);
        m.integer.push(false);
        m.basis = None;
        m.cost.len() - 1
    }

    fn add_row(&mut self, terms: &[(usize, f64)], lower: f64, upper: f64) -> usize {
        // HiGHS rejects repeated indices, so sum them first
        let mut merged: Vec<(usize, f64)> = terms.to_vec();
        merged.sort_by_key(|t| t.0);
        merged.dedup_by(|b, a| {
            if a.0 == b.0 {
                a.1 += b.1;
                true
            } else {
                false
            }
        });
        let idx: Vec<HighsInt> = merged.iter().map(|t| t.0 as HighsInt).collect();
        let val: Vec<f64> = merged.iter().map(|t| t.1).collect();
        // SAFETY: index and value arrays have the same length.
        unsafe { Highs_addRow(self.ptr, lower, upper, idx.len() as HighsInt, idx.as_ptr(), val.as_ptr()) };
        self.mirror.rows.push((idx, val, lower, upper));
        self.mirror.basis = None;
        self.mirror.rows.len() - 1
    }

    fn column_bounds(&self, column: usize) -> (f64, f64) {
        (self.mirror.lower[column], self.mirror.upper[column])
    }

    fn set_column_bounds(&mut self, column: usize, lower: f64, upper: f64) {
        // SAFETY: valid instance; HiGHS checks the index.
        unsafe { Highs_changeColBounds(self.ptr, column as HighsInt, lower, upper) };
        self.mirror.lower[column] = lower;
        self.mirror.upper[column] = upper;
    }

    fn set_row_bounds(&mut self, row: usize, lower: f64, upper: f64) {
        // SAFETY: valid instance; HiGHS checks the index.
        unsafe { Highs_changeRowBounds(self.ptr, row as HighsInt, lower, upper) };
        let r = &mut self.mirror.rows[row];
        r.2 = lower;
        r.3 = upper;
    }

    fn set_objective(&mut self, terms: &[(usize, f64)], maximize: bool) {
        let mut cost = vec![0.0; self.mirror.cost.len()];
        for &(j, c) in terms {
            cost[j] += c;
        }
        // only change the coefficients that differ: FVA changes two
        let changed: Vec<usize> = (0..cost.len()).filter(|&j| cost[j] != self.mirror.cost[j]).collect();
        for j in changed {
            // SAFETY: valid instance and column.
            unsafe { Highs_changeColCost(self.ptr, j as HighsInt, cost[j]) };
        }
        self.mirror.cost = cost;
        if maximize != self.mirror.maximize {
            // SAFETY: valid instance.
            unsafe { Highs_changeObjectiveSense(self.ptr, sense(maximize)) };
            self.mirror.maximize = maximize;
        }
    }

    fn objective(&self) -> Vec<(usize, f64)> {
        self.mirror.cost.iter().copied().enumerate().filter(|(_, c)| *c != 0.0).collect()
    }

    fn maximizing(&self) -> bool {
        self.mirror.maximize
    }

    fn set_integer(&mut self, column: usize, integer: bool) {
        // SAFETY: valid instance; HiGHS checks the index.
        unsafe { Highs_changeColIntegrality(self.ptr, column as HighsInt, HighsInt::from(integer)) };
        self.mirror.integer[column] = integer;
    }

    fn solve(&mut self) -> Result<LpSolution, Error> {
        let (n, m) = (self.num_columns(), self.num_rows());
        let mip = self.mirror.integer.iter().any(|&b| b);
        let hot = self.mirror.basis.is_some();
        // SAFETY: valid instance.
        let mut run = unsafe { Highs_run(self.ptr) };
        let mut status = unsafe { Highs_getModelStatus(self.ptr) };
        // a hot start that doesn't end at an optimum (an error, an unknown
        // status, or a verdict of infeasibility) is confirmed from scratch:
        // on badly scaled models the hot start can mislead HiGHS
        let limits = [MODEL_STATUS_REACHED_TIME_LIMIT, MODEL_STATUS_REACHED_ITERATION_LIMIT, MODEL_STATUS_REACHED_INTERRUPT];
        if hot && (run == STATUS_ERROR || (status != MODEL_STATUS_OPTIMAL && !limits.contains(&status))) {
            // SAFETY: valid instance.
            unsafe {
                Highs_clearSolver(self.ptr);
                run = Highs_run(self.ptr);
                status = Highs_getModelStatus(self.ptr);
            }
        }
        if run == STATUS_ERROR {
            return Err(Error::Solver("HiGHS failed".into()));
        }
        let mut optimal = true;
        match status {
            MODEL_STATUS_OPTIMAL => {}
            MODEL_STATUS_REACHED_TIME_LIMIT | MODEL_STATUS_REACHED_ITERATION_LIMIT | MODEL_STATUS_REACHED_INTERRUPT
                if mip && self.mirror.keep_incumbent && self.has_feasible_solution() =>
            {
                optimal = false;
            }
            MODEL_STATUS_INFEASIBLE => return Err(not_optimal(Status::Infeasible)),
            MODEL_STATUS_UNBOUNDED => return Err(not_optimal(Status::Unbounded)),
            MODEL_STATUS_UNBOUNDED_OR_INFEASIBLE => {
                // tell the two apart with a feasibility solve of a copy
                let mut copy = self.boxed_clone();
                copy.clear_basis();
                copy.set_objective(&[], true);
                return Err(match copy.solve() {
                    Ok(_) => not_optimal(Status::Unbounded),
                    Err(e) => e,
                });
            }
            MODEL_STATUS_REACHED_TIME_LIMIT | MODEL_STATUS_REACHED_ITERATION_LIMIT | MODEL_STATUS_REACHED_INTERRUPT => {
                return Err(not_optimal(Status::Stopped));
            }
            s => return Err(Error::Solver(format!("HiGHS stopped with model status {s}"))),
        }
        let (mut x, mut dj, mut row_value, mut y) = (vec![0.0; n], vec![0.0; n], vec![0.0; m], vec![0.0; m]);
        let (mut cols, mut rows) = (vec![0 as HighsInt; n], vec![0 as HighsInt; m]);
        // SAFETY: the buffers have one entry per column and per row.
        unsafe {
            Highs_getSolution(self.ptr, x.as_mut_ptr(), dj.as_mut_ptr(), row_value.as_mut_ptr(), y.as_mut_ptr());
            Highs_getBasis(self.ptr, cols.as_mut_ptr(), rows.as_mut_ptr());
        }
        self.mirror.basis = if mip { None } else { Some((cols, rows)) };
        let iterations = unsafe { Highs_getSimplexIterationCount(self.ptr) }.max(0) as u64;
        Ok(LpSolution {
            objective: unsafe { Highs_getObjectiveValue(self.ptr) },
            values: x,
            row_duals: (!mip).then_some(y),
            reduced_costs: (!mip).then_some(dj),
            iterations,
            optimal,
        })
    }

    fn clear_basis(&mut self) {
        // SAFETY: valid instance.
        unsafe { Highs_clearSolver(self.ptr) };
        self.mirror.basis = None;
    }

    fn set_threads(&mut self, threads: usize) {
        // HiGHS's thread pool is global and fixed on first use; a single LP
        // solve with the simplex method runs on one thread anyway
        self.mirror.threads = threads;
    }

    fn set_time_limit(&mut self, limit: Option<Duration>) {
        self.mirror.time_limit = limit;
        self.configure();
    }

    fn set_keep_incumbent(&mut self, keep: bool) {
        self.mirror.keep_incumbent = keep;
    }

    fn set_mip_start(&mut self, start: &[(usize, f64)]) {
        if start.is_empty() {
            return;
        }
        let idx: Vec<HighsInt> = start.iter().map(|t| t.0 as HighsInt).collect();
        let val: Vec<f64> = start.iter().map(|t| t.1).collect();
        // SAFETY: index and value arrays have the same length.
        unsafe { Highs_setSparseSolution(self.ptr, idx.len() as HighsInt, idx.as_ptr(), val.as_ptr()) };
    }

    fn as_any_mut(&mut self) -> &mut dyn Any {
        self
    }
}
