"""fluxome vs cobrapy: read, FBA, FVA and single gene deletions.

    pip install cobra            # next to an installed fluxome (maturin develop --release)
    python bench/bench_cobra.py MODEL.json [MODEL.json ...] [--repeat 5]

fluxome runs FVA and deletions on every core. cobrapy runs them both in one
process and with `processes=os.cpu_count()` (worker start-up dominates on
small models). Each step runs `--repeat` times (FVA and deletions once on
large models) and the best time is shown. Every FVA range and every gene's
deletion growth must agree with cobrapy (1e-5, relative to the larger of 1
and the value), or the script fails.
"""

import argparse
import logging
import math
import os
import time
from pathlib import Path


def best(f, repeat):
    if repeat < 1:
        raise ValueError("repeat must be positive")
    fastest = math.inf
    for _ in range(repeat):
        start = time.perf_counter()
        result = f()
        elapsed = time.perf_counter() - start
        if elapsed < fastest:
            fastest, output = elapsed, result
    return fastest, output


# At 100% of the optimum, FVA ranges carry each solver's feasibility
# tolerance: on iJR904 cobrapy with GLPK and with HiGHS differ by ~1e-6.
def close(a, b, tol=1e-5):
    return (a is not None and b is not None and math.isfinite(a) and math.isfinite(b)
            and math.isclose(a, b, rel_tol=tol, abs_tol=tol))


def checked_rows(rows):
    table = {}
    for key, *values in rows:
        if key in table:
            raise ValueError(f"duplicate result: {key}")
        table[key] = values
    return table


def compare(actual, reference):
    if not actual or actual.keys() != reference.keys():
        raise ValueError(f"empty or mismatched results: {len(actual)} vs {len(reference)} rows")
    for key, values in actual.items():
        expected = reference[key]
        if not values or len(values) != len(expected) or not all(close(a, b) for a, b in zip(values, expected)):
            raise ValueError(f"missing or different values for {key}: {values} vs {expected}")


def fmt(seconds):
    return f"{seconds * 1e3:.1f} ms" if seconds < 1 else f"{seconds:.2f} s"


def bench(path, repeat):
    import cobra
    from cobra.flux_analysis import flux_variability_analysis, single_gene_deletion

    import fluxome

    procs = os.cpu_count()
    path = str(path)
    rows = []

    t_fx, fx = best(lambda: fluxome.read(path), repeat)
    t_cb, cb = best(lambda: cobra.io.load_json_model(path), repeat)
    rows.append(("read (JSON)", t_fx, t_cb, None, f"{len(fx.reactions)} reactions"))

    t_fx, sol_fx = best(lambda: fx.fba(), repeat)
    t_cb, sol_cb = best(lambda: cb.optimize(), repeat)
    if not close(sol_fx.objective, sol_cb.objective_value, 1e-6):
        raise ValueError(f"objective mismatch: {sol_fx.objective} vs {sol_cb.objective_value}")
    rows.append(("FBA", t_fx, t_cb, None, f"objective {sol_fx.objective:.6f} / {sol_cb.objective_value:.6f}"))

    r = 1 if len(fx.reactions) > 1000 else repeat
    t_fx, fva_fx = best(lambda: fx.fva(), r)
    t_cb1, fva_cb = best(lambda: flux_variability_analysis(cb, processes=1), r)
    t_cbn, parallel = best(lambda: flux_variability_analysis(cb, processes=procs), r)
    actual = checked_rows((key, lo, hi) for key, (lo, hi) in fva_fx.items())
    for frame in (fva_cb, parallel):
        compare(actual, checked_rows(frame[["minimum", "maximum"]].itertuples(name=None)))
    rows.append(("FVA (all reactions)", t_fx, t_cb1, t_cbn, f"{len(actual)} ranges agree"))

    t_fx, del_fx = best(lambda: fx.deletions(), r)
    t_cb1, del_cb = best(lambda: single_gene_deletion(cb, processes=1), r)
    t_cbn, parallel = best(lambda: single_gene_deletion(cb, processes=procs), r)
    actual = checked_rows((d.id, d.objective) for d in del_fx)
    for frame in (del_cb, parallel):
        reference = checked_rows((key, value) for (key,), value in zip(frame["ids"], frame["growth"]))
        compare(actual, reference)
    rows.append(("single gene deletions", t_fx, t_cb1, t_cbn, f"{len(actual)} genes agree"))
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("models", nargs="+", type=Path)
    ap.add_argument("--repeat", type=int, default=5)
    args = ap.parse_args()
    logging.getLogger("cobra").setLevel(logging.ERROR)

    import cobra

    import fluxome

    solver = cobra.Configuration().solver.__name__
    print(f"fluxome {fluxome.__version__}, cobrapy {cobra.__version__} ({solver}), {os.cpu_count()} cores\n")
    n = os.cpu_count()
    print(f"| model | step | fluxome | cobrapy | cobrapy, {n} processes | speedup | check (fluxome / cobrapy) |")
    print("|---|---|---:|---:|---:|---:|---|")
    for path in args.models:
        for step, t_fx, t_cb, t_cbn, check in bench(path, args.repeat):
            fastest = min(t_cb, t_cbn or t_cb)
            many = fmt(t_cbn) if t_cbn else ""
            speedup = fastest / t_fx
            speedup = f"{speedup:.1f}x" if speedup < 10 else f"{speedup:.0f}x"
            print(
                f"| {path.stem} | {step} | {fmt(t_fx)} | {fmt(t_cb)} | {many} | {speedup} | {check} |",
                flush=True,
            )


if __name__ == "__main__":
    main()
