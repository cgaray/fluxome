//! The GLPK backend (the `glpk` feature), over its C API. GLPK is GPL
//! software: fluxome links to an installed GLPK only in builds that ask for
//! it, and such a build, if passed on to others, carries GLPK's GPL terms.
//!
//! GLPK keeps its state, including the record of every block it allocates,
//! per thread: a problem must be created, changed, solved and deleted on one
//! thread. fluxome moves problems between threads (parallel analyses, Python
//! threads), so each [`GlpkLp`] owns a thread that holds its GLPK problem and
//! runs every call on it. The LP is mirrored on the Rust side, along with the
//! last basis, so that `&self` methods don't wait for that thread and a clone
//! can rebuild the problem on its own.
//!
//! The only unsafe code here is the calls into GLPK.
#![allow(unsafe_code)]

use std::any::Any;
use std::sync::mpsc;
use std::thread::{self, JoinHandle};
use std::time::Duration;

use super::{LpSolution, LpSolver, not_optimal};
use crate::Error;
use crate::problem::Status;

/// GLPK's C API, as declared in `glpk.h` (version 5.0; the parameter structs
/// have reserved space to keep their layout across versions).
mod ffi {
    use std::ffi::{c_char, c_double, c_int, c_void};

    #[repr(C)]
    pub struct glp_prob {
        _private: [u8; 0],
    }

    pub const GLP_MIN: c_int = 1;
    pub const GLP_MAX: c_int = 2;
    pub const GLP_CV: c_int = 1;
    pub const GLP_IV: c_int = 2;
    pub const GLP_FR: c_int = 1;
    pub const GLP_LO: c_int = 2;
    pub const GLP_UP: c_int = 3;
    pub const GLP_DB: c_int = 4;
    pub const GLP_FX: c_int = 5;
    pub const GLP_FEAS: c_int = 2;
    pub const GLP_NOFEAS: c_int = 4;
    pub const GLP_OPT: c_int = 5;
    pub const GLP_UNBND: c_int = 6;
    pub const GLP_MSG_OFF: c_int = 0;
    pub const GLP_ON: c_int = 1;
    pub const GLP_OFF: c_int = 0;
    pub const GLP_EBADB: c_int = 0x01;
    pub const GLP_ESING: c_int = 0x02;
    pub const GLP_ECOND: c_int = 0x03;
    pub const GLP_EBOUND: c_int = 0x04;
    pub const GLP_EITLIM: c_int = 0x08;
    pub const GLP_ETMLIM: c_int = 0x09;
    pub const GLP_ENOPFS: c_int = 0x0A;
    pub const GLP_ENODFS: c_int = 0x0B;

    /// Simplex control parameters (`glp_smcp`).
    #[repr(C)]
    pub struct glp_smcp {
        pub msg_lev: c_int,
        pub meth: c_int,
        pub pricing: c_int,
        pub r_test: c_int,
        pub tol_bnd: c_double,
        pub tol_dj: c_double,
        pub tol_piv: c_double,
        pub obj_ll: c_double,
        pub obj_ul: c_double,
        pub it_lim: c_int,
        pub tm_lim: c_int,
        pub out_frq: c_int,
        pub out_dly: c_int,
        pub presolve: c_int,
        pub excl: c_int,
        pub shift: c_int,
        pub aorn: c_int,
        pub foo_bar: [c_double; 33],
        /// Room in case an installed GLPK's struct is larger.
        pub spare: [c_double; 64],
    }

    /// Integer optimizer control parameters (`glp_iocp`).
    #[repr(C)]
    pub struct glp_iocp {
        pub msg_lev: c_int,
        pub br_tech: c_int,
        pub bt_tech: c_int,
        pub tol_int: c_double,
        pub tol_obj: c_double,
        pub tm_lim: c_int,
        pub out_frq: c_int,
        pub out_dly: c_int,
        pub cb_func: Option<unsafe extern "C" fn(*mut c_void, *mut c_void)>,
        pub cb_info: *mut c_void,
        pub cb_size: c_int,
        pub pp_tech: c_int,
        pub mip_gap: c_double,
        pub mir_cuts: c_int,
        pub gmi_cuts: c_int,
        pub cov_cuts: c_int,
        pub clq_cuts: c_int,
        pub presolve: c_int,
        pub binarize: c_int,
        pub fp_heur: c_int,
        pub ps_heur: c_int,
        pub ps_tm_lim: c_int,
        pub sr_heur: c_int,
        pub use_sol: c_int,
        pub save_sol: *const c_char,
        pub alien: c_int,
        pub flip: c_int,
        pub foo_bar: [c_double; 23],
        /// Room in case an installed GLPK's struct is larger.
        pub spare: [c_double; 64],
    }

    #[link(name = "glpk")]
    unsafe extern "C" {
        pub fn glp_create_prob() -> *mut glp_prob;
        pub fn glp_delete_prob(p: *mut glp_prob);
        pub fn glp_set_obj_dir(p: *mut glp_prob, dir: c_int);
        pub fn glp_add_rows(p: *mut glp_prob, nrs: c_int) -> c_int;
        pub fn glp_add_cols(p: *mut glp_prob, ncs: c_int) -> c_int;
        pub fn glp_set_row_bnds(p: *mut glp_prob, i: c_int, kind: c_int, lb: c_double, ub: c_double);
        pub fn glp_set_col_bnds(p: *mut glp_prob, j: c_int, kind: c_int, lb: c_double, ub: c_double);
        pub fn glp_set_obj_coef(p: *mut glp_prob, j: c_int, coef: c_double);
        pub fn glp_set_mat_row(p: *mut glp_prob, i: c_int, len: c_int, ind: *const c_int, val: *const c_double);
        pub fn glp_set_col_kind(p: *mut glp_prob, j: c_int, kind: c_int);
        pub fn glp_set_row_stat(p: *mut glp_prob, i: c_int, stat: c_int);
        pub fn glp_set_col_stat(p: *mut glp_prob, j: c_int, stat: c_int);
        pub fn glp_std_basis(p: *mut glp_prob);
        pub fn glp_adv_basis(p: *mut glp_prob, flags: c_int);
        pub fn glp_init_smcp(params: *mut glp_smcp);
        pub fn glp_simplex(p: *mut glp_prob, params: *const glp_smcp) -> c_int;
        pub fn glp_get_status(p: *mut glp_prob) -> c_int;
        pub fn glp_get_obj_val(p: *mut glp_prob) -> c_double;
        pub fn glp_get_row_stat(p: *mut glp_prob, i: c_int) -> c_int;
        pub fn glp_get_row_dual(p: *mut glp_prob, i: c_int) -> c_double;
        pub fn glp_get_col_stat(p: *mut glp_prob, j: c_int) -> c_int;
        pub fn glp_get_col_prim(p: *mut glp_prob, j: c_int) -> c_double;
        pub fn glp_get_col_dual(p: *mut glp_prob, j: c_int) -> c_double;
        pub fn glp_get_it_cnt(p: *mut glp_prob) -> c_int;
        pub fn glp_get_num_rows(p: *mut glp_prob) -> c_int;
        pub fn glp_get_num_cols(p: *mut glp_prob) -> c_int;
        pub fn glp_init_iocp(params: *mut glp_iocp);
        pub fn glp_intopt(p: *mut glp_prob, params: *const glp_iocp) -> c_int;
        pub fn glp_mip_status(p: *mut glp_prob) -> c_int;
        pub fn glp_mip_obj_val(p: *mut glp_prob) -> c_double;
        pub fn glp_mip_col_val(p: *mut glp_prob, j: c_int) -> c_double;
        pub fn glp_version() -> *const c_char;
        pub fn glp_term_out(flag: c_int) -> c_int;
        pub fn glp_free_env() -> c_int;
    }
}

use ffi::*;

/// A GLPK problem, only ever touched by its own thread.
struct Prob(*mut glp_prob);

type Job = Box<dyn FnOnce(&mut Prob) + Send>;

/// The thread that owns one GLPK problem and runs every call on it.
#[derive(Debug)]
struct Worker {
    jobs: Option<mpsc::Sender<Job>>,
    thread: Option<JoinHandle<()>>,
}

impl Worker {
    fn spawn() -> Worker {
        let (tx, rx) = mpsc::channel::<Job>();
        let thread = thread::Builder::new()
            .name("glpk".into())
            .stack_size(8 << 20)
            .spawn(move || {
                // SAFETY: GLPK's environment is this thread's own; the
                // problem is created, used and deleted here only.
                let mut prob = unsafe {
                    glp_term_out(GLP_OFF);
                    Prob(glp_create_prob())
                };
                for job in rx {
                    job(&mut prob);
                }
                // SAFETY: as above; nothing of this thread's GLPK state
                // outlives it.
                unsafe {
                    glp_delete_prob(prob.0);
                    glp_free_env();
                }
            })
            .expect("can start a GLPK thread");
        Worker { jobs: Some(tx), thread: Some(thread) }
    }

    /// Runs `f` on the problem's thread and waits for its result.
    fn run<R: Send + 'static>(&self, f: impl FnOnce(&mut Prob) -> R + Send + 'static) -> R {
        let (tx, rx) = mpsc::sync_channel(1);
        let job: Job = Box::new(move |p| {
            let _ = tx.send(f(p));
        });
        self.jobs.as_ref().expect("open until dropped").send(job).expect("the GLPK thread is running");
        rx.recv().expect("the GLPK thread finished the call")
    }
}

impl Drop for Worker {
    fn drop(&mut self) {
        drop(self.jobs.take());
        if let Some(t) = self.thread.take() {
            let _ = t.join();
        }
    }
}

#[derive(Debug, Clone)]
struct Mirror {
    lower: Vec<f64>,
    upper: Vec<f64>,
    cost: Vec<f64>,
    integer: Vec<bool>,
    /// `(column indices, coefficients, lower, upper)`, without repeats or zeros.
    rows: Vec<(Vec<i32>, Vec<f64>, f64, f64)>,
    maximize: bool,
    time_limit: Option<Duration>,
    keep_incumbent: bool,
    /// Column and row statuses after the last optimal LP solve.
    basis: Option<(Vec<i32>, Vec<i32>)>,
}

/// An LP solved with [GLPK](https://www.gnu.org/software/glpk/) (the `glpk`
/// feature; GPL).
#[derive(Debug)]
pub struct GlpkLp {
    worker: Worker,
    mirror: Mirror,
}

impl Default for GlpkLp {
    fn default() -> Self {
        Self::new()
    }
}

/// GLPK's bound type for `lower <= x <= upper`.
fn bound_type(lower: f64, upper: f64) -> (i32, f64, f64) {
    match (lower.is_finite(), upper.is_finite()) {
        (false, false) => (GLP_FR, 0.0, 0.0),
        (true, false) => (GLP_LO, lower, 0.0),
        (false, true) => (GLP_UP, 0.0, upper),
        _ if lower == upper => (GLP_FX, lower, upper),
        // lower > upper is left for the simplex to report (GLP_EBOUND)
        _ => (GLP_DB, lower, upper),
    }
}

impl GlpkLp {
    pub fn new() -> GlpkLp {
        let mirror = Mirror {
            lower: vec![],
            upper: vec![],
            cost: vec![],
            integer: vec![],
            rows: vec![],
            maximize: true,
            time_limit: None,
            keep_incumbent: false,
            basis: None,
        };
        let lp = GlpkLp { worker: Worker::spawn(), mirror };
        // SAFETY: on the problem's own thread.
        lp.worker.run(|p| unsafe { glp_set_obj_dir(p.0, GLP_MAX) });
        lp
    }

    /// The installed GLPK's version, e.g. `"5.0"`.
    pub fn version() -> String {
        // SAFETY: a static NUL-terminated string; no environment needed.
        let v = unsafe { std::ffi::CStr::from_ptr(glp_version()) };
        v.to_string_lossy().into_owned()
    }

    fn time_limit_ms(&self) -> i32 {
        self.mirror.time_limit.map_or(i32::MAX, |d| d.as_millis().min(i32::MAX as u128) as i32)
    }
}

/// Builds the mirrored problem in an empty GLPK problem.
fn build(p: &mut Prob, m: &Mirror) {
    // SAFETY: on the problem's own thread; indices are 1-based and in range,
    // and each row's arrays have a dummy entry 0 as GLPK expects.
    unsafe {
        glp_set_obj_dir(p.0, if m.maximize { GLP_MAX } else { GLP_MIN });
        if !m.cost.is_empty() {
            glp_add_cols(p.0, m.cost.len() as i32);
        }
        for j in 0..m.cost.len() {
            let (t, lo, up) = bound_type(m.lower[j], m.upper[j]);
            glp_set_col_bnds(p.0, j as i32 + 1, t, lo, up);
            glp_set_obj_coef(p.0, j as i32 + 1, m.cost[j]);
            if m.integer[j] {
                glp_set_col_kind(p.0, j as i32 + 1, GLP_IV);
            }
        }
        for (idx, val, lower, upper) in &m.rows {
            add_row(p, idx, val, *lower, *upper);
        }
        if let Some((cols, rows)) = &m.basis {
            for (j, &s) in cols.iter().enumerate() {
                glp_set_col_stat(p.0, j as i32 + 1, s);
            }
            for (i, &s) in rows.iter().enumerate() {
                glp_set_row_stat(p.0, i as i32 + 1, s);
            }
        }
    }
}

/// Adds a row with 0-based column indices.
fn add_row(p: &mut Prob, idx: &[i32], val: &[f64], lower: f64, upper: f64) {
    let ind: Vec<i32> = std::iter::once(0).chain(idx.iter().map(|j| j + 1)).collect();
    let val: Vec<f64> = std::iter::once(0.0).chain(val.iter().copied()).collect();
    let (t, lo, up) = bound_type(lower, upper);
    // SAFETY: on the problem's own thread; the arrays have len + 1 entries.
    unsafe {
        let i = glp_add_rows(p.0, 1);
        glp_set_mat_row(p.0, i, idx.len() as i32, ind.as_ptr(), val.as_ptr());
        glp_set_row_bnds(p.0, i, t, lo, up);
    }
}

/// The outcome of one solve on the problem's thread.
enum Outcome {
    Solved(LpSolution, Option<(Vec<i32>, Vec<i32>)>),
    NotOptimal(Status),
    /// The MILP relaxation has no dual feasible solution: unbounded or
    /// infeasible.
    UnboundedOrInfeasible,
    Failed(String),
}

fn solve_lp(p: &mut Prob, tm_lim: i32, hot: bool) -> Outcome {
    // SAFETY: on the problem's own thread; the parameter struct is the size
    // GLPK expects or larger, and filled in by glp_init_smcp.
    unsafe {
        let mut params: glp_smcp = std::mem::zeroed();
        glp_init_smcp(&mut params);
        params.msg_lev = GLP_MSG_OFF;
        params.presolve = GLP_OFF;
        params.tm_lim = tm_lim;
        let run = |p: &mut Prob| {
            let mut ret = glp_simplex(p.0, &params);
            if matches!(ret, GLP_EBADB | GLP_ESING | GLP_ECOND) {
                // the stored basis can't be factorized: start from a fresh one
                glp_adv_basis(p.0, 0);
                ret = glp_simplex(p.0, &params);
            }
            (ret, glp_get_status(p.0))
        };
        let (mut ret, mut status) = run(p);
        // a hot start that doesn't end at an optimum is confirmed from
        // scratch, as for HiGHS
        let stopped = matches!(ret, GLP_ETMLIM | GLP_EITLIM);
        if hot && !stopped && !(ret == 0 && status == GLP_OPT) {
            glp_adv_basis(p.0, 0);
            (ret, status) = run(p);
        }
        match ret {
            0 => {}
            GLP_ETMLIM | GLP_EITLIM => return Outcome::NotOptimal(Status::Stopped),
            GLP_EBOUND => return Outcome::NotOptimal(Status::Infeasible),
            r => return Outcome::Failed(format!("GLPK simplex failed with code {r}")),
        }
        match status {
            GLP_OPT => {}
            GLP_NOFEAS => return Outcome::NotOptimal(Status::Infeasible),
            GLP_UNBND => return Outcome::NotOptimal(Status::Unbounded),
            s => return Outcome::Failed(format!("GLPK simplex ended with status {s}")),
        }
        let (n, m) = (columns(p), rows(p));
        let values = (1..=n).map(|j| glp_get_col_prim(p.0, j)).collect();
        let reduced_costs = (1..=n).map(|j| glp_get_col_dual(p.0, j)).collect();
        let row_duals = (1..=m).map(|i| glp_get_row_dual(p.0, i)).collect();
        let basis = ((1..=n).map(|j| glp_get_col_stat(p.0, j)).collect(), (1..=m).map(|i| glp_get_row_stat(p.0, i)).collect());
        let sol = LpSolution {
            objective: glp_get_obj_val(p.0),
            values,
            row_duals: Some(row_duals),
            reduced_costs: Some(reduced_costs),
            iterations: glp_get_it_cnt(p.0).max(0) as u64,
            optimal: true,
        };
        Outcome::Solved(sol, Some(basis))
    }
}

fn solve_mip(p: &mut Prob, tm_lim: i32, keep_incumbent: bool) -> Outcome {
    // SAFETY: as in solve_lp, with glp_iocp.
    unsafe {
        let mut params: glp_iocp = std::mem::zeroed();
        glp_init_iocp(&mut params);
        params.msg_lev = GLP_MSG_OFF;
        // the presolver solves the relaxation itself, so no LP solve first
        params.presolve = GLP_ON;
        params.tm_lim = tm_lim;
        let ret = glp_intopt(p.0, &params);
        let status = glp_mip_status(p.0);
        let mut optimal = true;
        match ret {
            0 => match status {
                GLP_OPT => {}
                GLP_NOFEAS => return Outcome::NotOptimal(Status::Infeasible),
                s => return Outcome::Failed(format!("GLPK MIP ended with status {s}")),
            },
            GLP_ETMLIM if keep_incumbent && status == GLP_FEAS => optimal = false,
            GLP_ETMLIM => return Outcome::NotOptimal(Status::Stopped),
            GLP_ENOPFS | GLP_EBOUND => return Outcome::NotOptimal(Status::Infeasible),
            GLP_ENODFS => return Outcome::UnboundedOrInfeasible,
            r => return Outcome::Failed(format!("GLPK MIP solver failed with code {r}")),
        }
        let n = columns(p);
        let sol = LpSolution {
            objective: glp_mip_obj_val(p.0),
            values: (1..=n).map(|j| glp_mip_col_val(p.0, j)).collect(),
            row_duals: None,
            reduced_costs: None,
            iterations: glp_get_it_cnt(p.0).max(0) as u64,
            optimal,
        };
        Outcome::Solved(sol, None)
    }
}

fn columns(p: &mut Prob) -> i32 {
    // SAFETY: on the problem's own thread.
    unsafe { glp_get_num_cols(p.0) }
}

fn rows(p: &mut Prob) -> i32 {
    // SAFETY: on the problem's own thread.
    unsafe { glp_get_num_rows(p.0) }
}

impl LpSolver for GlpkLp {
    fn name(&self) -> &'static str {
        "glpk"
    }

    fn boxed_clone(&self) -> Box<dyn LpSolver> {
        let lp = GlpkLp { worker: Worker::spawn(), mirror: self.mirror.clone() };
        let m = self.mirror.clone();
        lp.worker.run(move |p| build(p, &m));
        Box::new(lp)
    }

    fn num_columns(&self) -> usize {
        self.mirror.cost.len()
    }

    fn num_rows(&self) -> usize {
        self.mirror.rows.len()
    }

    fn add_column(&mut self, lower: f64, upper: f64, objective: f64) -> usize {
        let (t, lo, up) = bound_type(lower, upper);
        // SAFETY: on the problem's own thread; the new column's index.
        self.worker.run(move |p| unsafe {
            let j = glp_add_cols(p.0, 1);
            glp_set_col_bnds(p.0, j, t, lo, up);
            glp_set_obj_coef(p.0, j, objective);
        });
        let m = &mut self.mirror;
        m.lower.push(lower);
        m.upper.push(upper);
        m.cost.push(objective);
        m.integer.push(false);
        m.basis = None;
        m.cost.len() - 1
    }

    fn add_row(&mut self, terms: &[(usize, f64)], lower: f64, upper: f64) -> usize {
        // GLPK rejects repeated indices, so sum them first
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
        merged.retain(|t| t.1 != 0.0);
        let idx: Vec<i32> = merged.iter().map(|t| t.0 as i32).collect();
        let val: Vec<f64> = merged.iter().map(|t| t.1).collect();
        let (i, v) = (idx.clone(), val.clone());
        self.worker.run(move |p| add_row(p, &i, &v, lower, upper));
        self.mirror.rows.push((idx, val, lower, upper));
        self.mirror.basis = None;
        self.mirror.rows.len() - 1
    }

    fn column_bounds(&self, column: usize) -> (f64, f64) {
        (self.mirror.lower[column], self.mirror.upper[column])
    }

    fn set_column_bounds(&mut self, column: usize, lower: f64, upper: f64) {
        let (t, lo, up) = bound_type(lower, upper);
        // SAFETY: on the problem's own thread; an existing column.
        self.worker.run(move |p| unsafe { glp_set_col_bnds(p.0, column as i32 + 1, t, lo, up) });
        self.mirror.lower[column] = lower;
        self.mirror.upper[column] = upper;
    }

    fn set_row_bounds(&mut self, row: usize, lower: f64, upper: f64) {
        let (t, lo, up) = bound_type(lower, upper);
        // SAFETY: on the problem's own thread; an existing row.
        self.worker.run(move |p| unsafe { glp_set_row_bnds(p.0, row as i32 + 1, t, lo, up) });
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
        let changed: Vec<(usize, f64)> =
            (0..cost.len()).filter(|&j| cost[j] != self.mirror.cost[j]).map(|j| (j, cost[j])).collect();
        let dir = (maximize != self.mirror.maximize).then_some(if maximize { GLP_MAX } else { GLP_MIN });
        // SAFETY: on the problem's own thread; existing columns.
        self.worker.run(move |p| unsafe {
            for (j, c) in changed {
                glp_set_obj_coef(p.0, j as i32 + 1, c);
            }
            if let Some(dir) = dir {
                glp_set_obj_dir(p.0, dir);
            }
        });
        self.mirror.cost = cost;
        self.mirror.maximize = maximize;
    }

    fn objective(&self) -> Vec<(usize, f64)> {
        self.mirror.cost.iter().copied().enumerate().filter(|(_, c)| *c != 0.0).collect()
    }

    fn maximizing(&self) -> bool {
        self.mirror.maximize
    }

    fn set_integer(&mut self, column: usize, integer: bool) {
        let kind = if integer { GLP_IV } else { GLP_CV };
        // SAFETY: on the problem's own thread; an existing column.
        self.worker.run(move |p| unsafe { glp_set_col_kind(p.0, column as i32 + 1, kind) });
        self.mirror.integer[column] = integer;
    }

    fn solve(&mut self) -> Result<LpSolution, Error> {
        let mip = self.mirror.integer.iter().any(|&b| b);
        let (tm_lim, hot, keep) = (self.time_limit_ms(), self.mirror.basis.is_some(), self.mirror.keep_incumbent);
        let outcome = self.worker.run(move |p| if mip { solve_mip(p, tm_lim, keep) } else { solve_lp(p, tm_lim, hot) });
        match outcome {
            Outcome::Solved(sol, basis) => {
                self.mirror.basis = basis;
                Ok(sol)
            }
            Outcome::NotOptimal(status) => Err(not_optimal(status)),
            Outcome::UnboundedOrInfeasible => {
                // tell the two apart with a feasibility solve of a copy
                let mut copy = self.boxed_clone();
                copy.clear_basis();
                copy.set_objective(&[], true);
                Err(match copy.solve() {
                    Ok(_) => not_optimal(Status::Unbounded),
                    Err(e) => e,
                })
            }
            Outcome::Failed(message) => Err(Error::Solver(message)),
        }
    }

    fn clear_basis(&mut self) {
        // SAFETY: on the problem's own thread.
        self.worker.run(|p| unsafe { glp_std_basis(p.0) });
        self.mirror.basis = None;
    }

    fn set_threads(&mut self, _threads: usize) {
        // GLPK solves on one thread
    }

    fn set_time_limit(&mut self, limit: Option<Duration>) {
        self.mirror.time_limit = limit;
    }

    fn set_keep_incumbent(&mut self, keep: bool) {
        self.mirror.keep_incumbent = keep;
    }

    fn as_any_mut(&mut self) -> &mut dyn Any {
        self
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The parameter structs match the installed GLPK's layout: its own
    /// defaults land in the fields fluxome sets, and in their neighbors.
    #[test]
    fn parameter_layouts_match_glpk() {
        // SAFETY: zeroed structs filled in by GLPK.
        let (s, m) = unsafe {
            let mut s: glp_smcp = std::mem::zeroed();
            glp_init_smcp(&mut s);
            let mut m: glp_iocp = std::mem::zeroed();
            glp_init_iocp(&mut m);
            (s, m)
        };
        assert_eq!((s.msg_lev, s.meth, s.it_lim, s.tm_lim, s.presolve), (3, 1, i32::MAX, i32::MAX, GLP_OFF));
        assert_eq!((s.tol_bnd, s.tol_dj), (1e-7, 1e-7));
        assert_eq!((m.msg_lev, m.tol_int, m.tol_obj, m.tm_lim), (3, 1e-5, 1e-7, i32::MAX));
        assert_eq!((m.cb_size, m.mip_gap, m.presolve), (0, 0.0, GLP_OFF));
        assert!(m.cb_func.is_none() && m.cb_info.is_null() && m.save_sol.is_null());
    }

    #[test]
    fn version() {
        assert!(GlpkLp::version().starts_with(|c: char| c.is_ascii_digit()));
    }
}
