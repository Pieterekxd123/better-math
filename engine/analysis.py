"""Analiza funkcji jednej zmiennej i dodatkowe informacje (jak „pody” Wolframa)."""
from __future__ import annotations

import sympy as sp
from sympy.calculus.util import continuous_domain, function_range

from .util import L, step, interval_latex, approx_latex, sorted_solutions, is_real_value
from .equations import numeric_roots


def _safe(fn, default=None):
    try:
        return fn()
    except Exception:
        return default


def domain_of(f, x):
    xr = sp.Symbol(x.name, real=True)
    d = _safe(lambda: continuous_domain(f.subs(x, xr), xr, sp.S.Reals))
    return d


def zeros_of(f, x, domain=None):
    xr = sp.Symbol(x.name, real=True)
    s = _safe(lambda: sp.solveset(f.subs(x, xr), xr, domain or sp.S.Reals))
    if isinstance(s, sp.FiniteSet):
        return sorted_solutions([v.subs(xr, x) for v in s]), "exact"
    if s == sp.S.EmptySet:
        return [], "exact"
    if isinstance(s, (sp.ImageSet, sp.Union)) and not isinstance(s, sp.ConditionSet):
        return s, "set"
    return numeric_roots(f, x, -30, 30, 1200), "numeric"


def analyze_function(f, x, name="f"):
    steps = []
    fx = f"{name}({L(x)})"
    dom = domain_of(f, x)
    if dom is not None:
        steps.append(step("Dziedzina", f"D_{name} = {interval_latex(dom)}"))
    zs, kind = zeros_of(f, x, dom if dom is not None else None)
    if kind == "set":
        steps.append(step("Miejsca zerowe", L(zs)))
    elif zs:
        approx = "\\approx " if kind == "numeric" else ""
        steps.append(step("Miejsca zerowe", ",\\ ".join(f"{L(x)} {approx or '='} {L(v)}" for v in zs[:12])))
    else:
        steps.append(step("Miejsca zerowe", "\\text{brak}"))
    if dom is None or dom.contains(0) == sp.true:
        y0 = _safe(lambda: sp.simplify(f.subs(x, 0)))
        if y0 is not None and y0.is_finite:
            steps.append(step("Punkt przecięcia z osią $Oy$", f"(0,\\ {L(y0)})"))
    # parzystość
    par = None
    if _safe(lambda: sp.simplify(f.subs(x, -x) - f) == 0):
        par = "parzysta (wykres symetryczny względem osi $Oy$)"
    elif _safe(lambda: sp.simplify(f.subs(x, -x) + f) == 0):
        par = "nieparzysta (wykres symetryczny względem początku układu)"
    if par:
        steps.append(step(f"Funkcja jest {par}"))
    # pochodna, ekstrema, monotoniczność
    df = _safe(lambda: sp.simplify(sp.diff(f, x)))
    extrema = []
    if df is not None:
        steps.append(step("Pochodna", f"{name}'({L(x)}) = {L(df)}"))
        crit, ck = zeros_of(df, x, dom if dom is not None else None)
        if isinstance(crit, list) and crit and len(crit) <= 10:
            d2 = _safe(lambda: sp.diff(df, x))
            for c in crit:
                if not is_real_value(c):
                    continue
                v2 = _safe(lambda: sp.N(d2.subs(x, c)))
                yc = _safe(lambda: sp.simplify(f.subs(x, c)))
                if v2 is None or yc is None:
                    continue
                if v2 > 0:
                    extrema.append(("minimum", c, yc))
                elif v2 < 0:
                    extrema.append(("maksimum", c, yc))
            if extrema:
                steps.append(step("Ekstrema lokalne (z warunku $f'(x) = 0$ i znaku $f''$)",
                                  ",\\ ".join(f"\\text{{{k}}}\\ ({L(c)},\\ {L(y)})" for k, c, y in extrema)))
        xr = sp.Symbol(x.name, real=True)
        inc = _safe(lambda: sp.solve_univariate_inequality(df.subs(x, xr) > 0, xr, relational=False))
        dec = _safe(lambda: sp.solve_univariate_inequality(df.subs(x, xr) < 0, xr, relational=False))
        if inc is not None and dec is not None:
            if dom is not None:
                inc, dec = inc.intersect(dom), dec.intersect(dom)
            mono = []
            if inc != sp.S.EmptySet:
                mono.append(f"\\nearrow \\text{{ rosnąca: }} {interval_latex(inc)}")
            if dec != sp.S.EmptySet:
                mono.append(f"\\searrow \\text{{ malejąca: }} {interval_latex(dec)}")
            if mono:
                steps.append(step("Monotoniczność (znak pochodnej)", " \\\\ ".join(mono)))
    rng = _safe(lambda: function_range(f, x, dom if dom is not None else sp.S.Reals))
    if rng is not None and not isinstance(rng, sp.ConditionSet):
        steps.append(step("Zbiór wartości", f"ZW = {interval_latex(rng)}"))
    # asymptoty
    from .limits import one_sided, DNE

    def _lim(expr, pt, side=1):
        v = _safe(lambda: one_sided(expr, x, pt, side).value)
        return None if (v is None or v is DNE) else v

    def _real_finite(v):
        return v is not None and v.is_number and v.is_finite and v.is_real

    asym = []
    found = {}
    for side, pt in (("+", sp.oo), ("-", -sp.oo)):
        if dom is not None and not _safe(lambda: dom.sup == pt if side == "+" else dom.inf == pt, True):
            continue
        lv = _lim(f, pt)
        if _real_finite(lv):
            found[side] = ("pozioma", lv)
        elif lv in (sp.oo, -sp.oo):
            a = _lim(f / x, pt)
            if _real_finite(a) and a != 0:
                b = _lim(f - a * x, pt)
                if _real_finite(b):
                    found[side] = ("ukośna", a * x + b)
    if "+" in found and "-" in found and found["+"] == found["-"]:
        kind, line = found["+"]
        asym.append(f"y = {L(line)}\\ \\text{{({kind}, }} x \\to \\pm\\infty)")
    else:
        for side in ("+", "-"):
            if side in found:
                kind, line = found[side]
                asym.append(f"y = {L(line)}\\ \\text{{({kind}, }} x \\to {side}\\infty)")
    if dom is not None and dom != sp.S.Reals:
        bpts = set()
        for p in sp.preorder_traversal(f):
            if p.is_Pow and p.exp.is_negative:
                for r in _safe(lambda: sp.solve(p.base, x), []) or []:
                    if is_real_value(r):
                        bpts.add(r)
        for r in sorted_solutions(list(bpts)):
            sides = [_lim(f, r, +1), _lim(f, r, -1)]
            if any(v in (sp.oo, -sp.oo) for v in sides):
                asym.append(f"x = {L(r)}\\ \\text{{(pionowa)}}")
    if asym:
        steps.append(step("Asymptoty", " \\\\ ".join(asym)))
    return steps, {"zeros": zs if isinstance(zs, list) else [], "extrema": extrema}


def expression_pods(f, x):
    """Dodatkowe informacje o wyrażeniu z jedną zmienną."""
    pods = []
    ex = _safe(lambda: sp.expand(f))
    fa = _safe(lambda: sp.factor(f))
    alts = []
    for v in (ex, fa, _safe(lambda: sp.simplify(f))):
        if v is not None and v != f and L(v) not in alts and L(v) != L(f):
            alts.append(L(v))
    if alts:
        pods.append({"title": "Postacie alternatywne", "latex": " \\\\ ".join(alts[:3])})
    zs, kind = zeros_of(f, x)
    if isinstance(zs, list):
        if zs:
            pods.append({"title": "Miejsca zerowe" + (" (numerycznie)" if kind == "numeric" else ""),
                         "latex": ",\\ ".join(f"{L(x)} = {L(z)}" for z in zs[:10])})
    df = _safe(lambda: sp.simplify(sp.diff(f, x)))
    if df is not None:
        pods.append({"title": "Pochodna", "latex": f"\\frac{{d}}{{d{L(x)}}}\\left({L(f)}\\right) = {L(df)}",
                     "action": "derivative"})
    F = _safe(lambda: sp.integrate(f, x, risch=False) if sp.count_ops(f) < 25 else None)
    if F is not None and not isinstance(F, sp.Integral) and not F.has(sp.Integral):
        pods.append({"title": "Całka nieoznaczona", "latex": f"\\int {L(f)}\\,d{L(x)} = {L(F)} + C",
                     "action": "integral"})
    ser = _safe(lambda: sp.series(f, x, 0, 5).removeO() if sp.count_ops(f) < 25 else None)
    if ser is not None and ser != f and not ser.has(sp.zoo, sp.nan, sp.log(x)):
        pods.append({"title": "Szereg Taylora w punkcie 0", "latex": f"{L(ser)} + O({L(x)}^5)"})
    return pods
