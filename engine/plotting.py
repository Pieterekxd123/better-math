"""Próbkowanie funkcji do wykresów (wykonywane w głównym procesie serwera)."""
from __future__ import annotations

import math

import mpmath
import sympy as sp


def sample(expr: sp.Expr, var: sp.Symbol, xmin: float, xmax: float, n: int = 700):
    try:
        f = sp.lambdify(var, expr, modules=["mpmath"])
    except Exception:
        return []
    xs = [xmin + (xmax - xmin) * i / (n - 1) for i in range(n)]
    out = []
    for xv in xs:
        try:
            v = f(mpmath.mpf(xv))
            if isinstance(v, mpmath.mpc):
                if abs(v.imag) > 1e-9:
                    out.append([xv, None])
                    continue
                v = v.real
            y = float(v)
            if math.isnan(y) or math.isinf(y):
                y = None
        except Exception:
            y = None
        out.append([xv, y])
    # przerwy przy asymptotach: duży skok ze zmianą znaku
    ys = [p[1] for p in out if p[1] is not None]
    if len(ys) > 10:
        srt = sorted(abs(y) for y in ys)
        scale = srt[int(len(srt) * 0.9)] or 1.0
        for i in range(1, len(out)):
            a, b = out[i - 1][1], out[i][1]
            if a is not None and b is not None and abs(a - b) > 50 * scale and a * b < 0:
                out[i - 1][1] = None
    return out


def auto_range(points_x):
    pts = [p for p in points_x if p is not None and math.isfinite(p)]
    if not pts:
        return -10.0, 10.0
    lo, hi = min(pts), max(pts)
    span = max(hi - lo, 4.0)
    pad = span * 0.6
    lo, hi = lo - pad, hi + pad
    if lo > -1:
        lo = min(lo, -1.0)
    if hi < 1:
        hi = max(hi, 1.0)
    return lo, hi
