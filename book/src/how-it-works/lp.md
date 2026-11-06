# The flux-balance LP

Every analysis in fluxome is one or more solves of a single linear program. `FluxProblem` builds it from a model.

## Layout

\\[
\begin{aligned}
\text{optimize}\quad & c^\mathsf{T} v\\
\text{subject to}\quad & S v = 0 && \text{(one row per metabolite)}\\
& \ell_k \le a_k^\mathsf{T} v \le u_k && \text{(one row per extra constraint)}\\
& \ell_j \le v_j \le u_j && \text{(one column per reaction)}
\end{aligned}
\\]

- **Columns:** columns `0..n` are the reactions in model order, so a column index is a reaction index.
- **Rows:** rows `0..m` are the metabolites' mass balances, followed by the model's constraints.
- **Additions:** analyses that need more variables or rows add them after these with `add_column` and `add_row`, so the indices of the reactions never move.

The LP is solved by [feasible](https://github.com/cgaray/feasible)'s simplex method. On first use the model is presolved, and both the simplex and an interior-point method run, in parallel for large models.

## Warm starts

After each optimal solve, `FluxProblem` keeps the basis: which variables are basic, and at which bound the others sit. The next solve starts from it. If only a few bounds or the objective changed, that basis is close to the new optimum and the dual or primal simplex needs few iterations. A solve that starts from a stored basis skips presolve.

feasible accepts a basis only for a model of the same shape. Adding a row or a column therefore discards the stored basis, and the next solve starts cold. Analyses add their extra rows once, re-solve once, and then only change bounds and objectives. If a warm-started solve fails numerically, it is retried cold.

## Keeping the optimum

pFBA and FVA keep the objective near its optimum \\(z^*\\) with one extra row. When maximizing, that row is

\\[ c^\mathsf{T} v \;\ge\; z^* - (1 - f)\,|z^*| - 10^{-9} \max(|z^*|, 1) \\]

with the inequality and signs reversed when minimizing. \\(f\\) is the `fraction`. The last term is a small relaxation: \\(z^*\\) itself carries rounding error, and requiring \\(c^\mathsf{T} v \ge z^*\\) exactly can make the problem infeasible. Results are therefore accurate to a relative \\(10^{-9}\\), which is far below the precision of any model's parameters.

## Parsimonious FBA

To minimize \\(\sum_j |v_j|\\) as an LP, each reaction that can run in both directions (\\(\ell_j < 0 < u_j\\)) gets two new columns \\(p_j, q_j \ge 0\\) and a row \\(v_j - p_j + q_j = 0\\). Its term in the objective is \\(p_j + q_j\\). At the optimum one of the two is zero, so \\(p_j + q_j = |v_j|\\). A reaction that can only run forwards contributes \\(v_j\\), and one that can only run backwards \\(-v_j\\), with no new columns.

## Flux variability analysis

After the cutoff row is added and the problem re-solved once, every reaction is minimized and maximized in turn. The reactions are split into contiguous blocks, about four per thread, and each thread clones the `FluxProblem`. Each thread then solves its block in order, warm-starting every solve from the one before. Neighboring reactions in a model are often in the same pathway, so consecutive optima tend to be close.

## Deletions

A deletion saves the bounds of the deleted reactions, sets them to \\([0, 0]\\), solves, and restores them. The shape of the LP never changes, so every solve in a scan can warm-start. A gene deletion that disables no reaction (all its reactions have isozymes) reuses the wild-type optimum without a new solve.

## Performance

On `e_coli_core`, warm-started re-solves are about 3.5× faster than cold solves. On some genome-scale models the advantage disappears. On the 1,108-reaction *M. tuberculosis* model of Colijn et al. (2009), a warm-started iteration without presolve costs several times a presolved one, so warm and cold solves take about the same time. A full FVA takes about 14 s on four cores. Improving this is solver work in feasible; `cargo run --release --example fva_bench -- MODEL` measures it.
