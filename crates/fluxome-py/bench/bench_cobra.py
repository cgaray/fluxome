"""fluxome vs cobrapy: read, FBA, FVA and single gene deletions.

    pip install cobra            # next to an installed fluxome (maturin develop --release)
    python bench/bench_cobra.py MODEL.json [MODEL.json ...] [--repeat 5]

fluxome runs FVA and deletions on every core. cobrapy runs them both in one
process and with `processes=os.cpu_count()` (worker start-up dominates on
small models). Each step runs `--repeat` times (FVA and deletions once on
large models) and the best time is shown, with the objective or a checksum
to show that both agree.
"""

import argparse
import logging
import os
import time
from pathlib import Path


def best(f, repeat):
    times, out = [], None
    for _ in range(repeat):
        t = time.perf_counter()
        out = f()
        times.append(time.perf_counter() - t)
    return min(times), out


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
    assert abs(sol_fx.objective - sol_cb.objective_value) < 1e-6 * max(1, abs(sol_cb.objective_value))
    rows.append(("FBA", t_fx, t_cb, None, f"objective {sol_fx.objective:.6f} / {sol_cb.objective_value:.6f}"))

    r = 1 if len(fx.reactions) > 1000 else repeat
    t_fx, fva_fx = best(lambda: fx.fva(), r)
    t_cb1, fva_cb = best(lambda: flux_variability_analysis(cb, processes=1), r)
    t_cbn, _ = best(lambda: flux_variability_analysis(cb, processes=procs), r)
    sum_fx = sum(hi - lo for lo, hi in fva_fx.values())
    sum_cb = float((fva_cb.maximum - fva_cb.minimum).sum())
    rows.append(("FVA (all reactions)", t_fx, t_cb1, t_cbn, f"sum of widths {sum_fx:.1f} / {sum_cb:.1f}"))

    t_fx, del_fx = best(lambda: fx.deletions(), r)
    t_cb1, del_cb = best(lambda: single_gene_deletion(cb, processes=1), r)
    t_cbn, _ = best(lambda: single_gene_deletion(cb, processes=procs), r)
    wt = sol_cb.objective_value
    lethal_fx = len(del_fx.lethal(0.01))
    lethal_cb = int(((del_cb.growth.fillna(0) / wt) < 0.01).sum())
    rows.append(("single gene deletions", t_fx, t_cb1, t_cbn, f"{len(del_fx)} genes, {lethal_fx} / {lethal_cb} lethal"))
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
