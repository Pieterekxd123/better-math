"""Zbieżność szeregów liczbowych Σ a_n (n → ∞) z krokami.

Kolejność: warunek konieczny, kryterium d'Alemberta / Cauchy'ego (gdy w wyrazie są silnie lub
potęgi o wykładniku zależnym od n), kryterium porównawcze (ilorazowe) z szeregiem Σ 1/n^p.
"""
from __future__ import annotations

import mpmath
import sympy as sp

from .util import L, step
from .limits import one_sided, DNE


def _lim(expr, n):
    out = one_sided(expr, n, sp.oo, 1, seq=True)
    return out.value


def _sign(f, n, a):
    """+1 / −1 gdy wyrazy (od pewnego miejsca) mają stały znak, inaczej 0."""
    try:
        fn = sp.lambdify(n, f, "mpmath")
        start = int(a) if a.is_Integer else 1
        pts = list(range(max(start, 1) + 5, max(start, 1) + 60)) + [10 ** 3, 10 ** 4, 10 ** 6]
        with mpmath.workdps(40):
            vals = [mpmath.re(mpmath.mpmathify(fn(mpmath.mpf(p)))) for p in pts]
        if all(v > 0 for v in vals):
            return 1
        if all(v < 0 for v in vals):
            return -1
    except Exception:
        pass
    return 0


def _has_exp_in_n(f, n):
    return any((p.is_Pow and p.exp.has(n)) or isinstance(p, (sp.factorial, sp.gamma, sp.binomial, sp.exp))
               for p in sp.preorder_traversal(f))


def _ratio_test(f, n, A):
    q_expr = sp.combsimp(sp.expand_func(sp.powsimp(f.subs(n, n + 1) / f, force=True)))
    q = _lim(q_expr, n)
    if q is None or q is DNE:
        return None
    if q == 1:
        return None
    st = step("Kryterium d'Alemberta: $\\lim_{n\\to\\infty} \\frac{a_{n+1}}{a_n} = q$",
              f"\\lim_{{n \\to \\infty}} {L(q_expr)} = {L(q)}")
    if q.is_number and (q == sp.oo or q > 1):
        return "div", [st, step(f"$q = {L(q)} > 1$ — szereg jest rozbieżny")]
    if q.is_number and q < 1:
        return "conv", [st, step(f"$q = {L(q)} < 1$ — szereg jest zbieżny")]
    return None


def _root_test(f, n, A):
    r_expr = sp.powsimp(sp.expand_power_base(f ** (1 / n), force=True), force=True)
    r = _lim(r_expr, n)
    if r is None or r is DNE or r == 1:
        return None
    st = step("Kryterium Cauchy'ego: $\\lim_{n\\to\\infty} \\sqrt[n]{a_n} = q$",
              f"\\lim_{{n \\to \\infty}} {L(r_expr)} = {L(r)}")
    if r == sp.oo or (r.is_number and r > 1):
        return "div", [st, step(f"$q = {L(r)} > 1$ — szereg jest rozbieżny")]
    if r.is_number and r < 1:
        return "conv", [st, step(f"$q = {L(r)} < 1$ — szereg jest zbieżny")]
    return None


def _p_test(f, n, A):
    p = _lim(-sp.log(f) / sp.log(n), n)
    if p is None or p is DNE or not p.is_finite:
        return None
    if not p.is_Rational:
        p_try = sp.nsimplify(p, rational=True, tolerance=1e-9)
        p = p_try if p_try.is_Rational else p
    c = _lim(f * n ** p, n)
    if c is None or c is DNE or not c.is_finite or not (c > 0):
        return None
    cmp = 1 / n ** p
    steps = [step(f"Kryterium porównawcze (ilorazowe): porównaj z szeregiem $\\sum {L(cmp)}$",
                  f"\\lim_{{n \\to \\infty}} \\frac{{a_n}}{{{L(cmp)}}} = \\lim_{{n \\to \\infty}} {L(sp.simplify(f * n ** p))} = {L(c)}")]
    steps.append(step(f"Granica jest skończona i dodatnia, więc oba szeregi są jednocześnie zbieżne albo rozbieżne"))
    if p > 1:
        steps.append(step(f"$\\sum \\frac{{1}}{{n^{{{L(p)}}}}}$ jest zbieżny ($p = {L(p)} > 1$) — badany szereg jest zbieżny"))
        return "conv", steps
    steps.append(step(f"$\\sum \\frac{{1}}{{n^{{{L(p)}}}}}$ jest rozbieżny ($p = {L(p)} \\le 1$) — badany szereg jest rozbieżny"))
    return "div", steps


def convergence(f, n, a):
    """Zwraca (werdykt, kroki). Werdykt: 'conv' | 'div+' | 'div-' | 'div' | None."""
    steps = []
    A = sp.Symbol("a_n")
    lim0 = _lim(f, n)
    if lim0 is not None and lim0 is not DNE and lim0 != 0:
        steps.append(step("Warunek konieczny zbieżności: $\\lim_{n\\to\\infty} a_n = 0$",
                          f"\\lim_{{n \\to \\infty}} {L(f)} = {L(lim0)} \\neq 0"))
        steps.append(step("Wyrazy nie dążą do zera — szereg jest rozbieżny"))
        if lim0 == sp.oo or (lim0.is_number and lim0 > 0):
            return "div+", steps
        if lim0 == -sp.oo or (lim0.is_number and lim0 < 0):
            return "div-", steps
        return "div", steps
    if lim0 is DNE:
        steps.append(step("Warunek konieczny zbieżności: granica wyrazu ogólnego nie istnieje — szereg jest rozbieżny"))
        return "div", steps
    if lim0 == 0:
        steps.append(step("Warunek konieczny spełniony: $\\lim_{n\\to\\infty} a_n = 0$ (to jeszcze nie przesądza o zbieżności)",
                          f"\\lim_{{n \\to \\infty}} {L(f)} = 0"))
    sgn = _sign(f, n, a)
    if sgn == 0:
        return None, steps
    g = f if sgn > 0 else -f
    if sgn < 0:
        steps.append(step("Wyrazy są ujemne — zbadaj szereg $\\sum (-a_n)$ o wyrazach dodatnich", L(g)))
    tests = [_ratio_test, _root_test, _p_test] if _has_exp_in_n(g, n) else [_p_test, _ratio_test, _root_test]
    for t in tests:
        try:
            r = t(g, n, A)
        except Exception:
            r = None
        if r is not None:
            verdict, st = r
            steps += st
            if verdict == "div":
                verdict = "div+" if sgn > 0 else "div-"
            return verdict, steps
    return None, steps


def numeric_sum(f, n, a):
    """Suma numeryczna szeregu zbieżnego (dwie metody — zgodność = wiarygodność)."""
    try:
        fn = sp.lambdify(n, f, "mpmath")
        with mpmath.workdps(30):
            v1 = mpmath.nsum(fn, [int(a), mpmath.inf], method="r+s")
            try:
                v2 = mpmath.nsum(fn, [int(a), mpmath.inf], method="e")
            except Exception:
                v2 = mpmath.nsum(fn, [int(a), mpmath.inf], method="d")
            rel = abs(v1 - v2) / max(1, abs(v1))
            if rel < 1e-10:
                return sp.Float(mpmath.nstr(v1, 15), 15)
            if rel < 1e-5:
                # metody zgadzają się tylko na kilku cyfrach — podaj tyle, ile pewne
                digits = max(3, int(-mpmath.log10(rel)) - 1)
                return sp.Float(mpmath.nstr(v2, digits), digits)
    except Exception:
        pass
    return None
