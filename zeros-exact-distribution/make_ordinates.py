"""Compute and check positive zeta ordinates for the midpoint experiments.

Python 3.12, python-flint 0.9.0, numpy.  No network or supplied zero table.
Example: python -B make_ordinates.py --out ordinates.npz --jobs 4
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import freeze_support
from pathlib import Path
from time import monotonic

HEIGHT = 130000
SCALE = 10**13
PRECISION = 72


def ordinate_batch(args):
    from flint import acb, arb, ctx
    ctx.prec = PRECISION
    ctx.threads = 1
    start, count = args
    vals = []
    for z in acb.zeta_zeros(start, count):
        if z.real != arb("0.5") or not z.imag.is_finite():
            raise ArithmeticError("unresolved zero at index %d" % (start+len(vals)))
        y = z.imag*SCALE
        a = int(y.mid().floor().unique_fmpz())
        if not abs(y-a) < 2:
            raise ArithmeticError("wide enclosure at index %d" % (start+len(vals)))
        vals.append(a)
    if len(vals) != count:
        raise ArithmeticError("unexpected batch length")
    return vals


def compute(out, jobs):
    import numpy as np
    from flint import arb, ctx
    if out.exists():
        raise FileExistsError("Choose a new output path. Existing files are kept.")
    ctx.prec = PRECISION
    n = int(arb(HEIGHT).zeta_nzeros().unique_fmpz())
    print("N(%d) = %d" % (HEIGHT, n), flush=True)
    step = 512
    tasks = [(s, min(step, n+1-s)) for s in range(1, n+1, step)]
    tic = monotonic()
    values = []
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        for i, batch in enumerate(pool.map(ordinate_batch, tasks), 1):
            values.extend(batch)
            if i % 12 == 0 or i in (1, len(tasks)):
                print("validated", len(values), "/", n, "seconds",
                      round(monotonic()-tic, 1), flush=True)
    ticks = np.array(values, dtype=np.int64)
    if (len(ticks) != n or ticks[0] <= 2 or ticks[-1] >= HEIGHT*SCALE-2
            or not np.all(np.diff(ticks) > 4)):
        raise ArithmeticError("count, range or separation check failed")
    with out.open("xb") as handle:
        np.savez_compressed(handle, ticks=ticks, eps_ticks=2, scale=SCALE,
                            height=HEIGHT, prec=PRECISION, count=n)
    print("wrote", out, flush=True)


if __name__ == "__main__":
    freeze_support()
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=Path("ordinates.npz"))
    ap.add_argument("--jobs", type=int, default=1)
    args = ap.parse_args()
    compute(args.out, args.jobs)
