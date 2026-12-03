"""Funkcje odwrotne i pochodna funkcji odwrotnej."""
from __future__ import annotations

import mpmath
import sympy as sp
from sympy.calculus.util import function_range, continuous_domain
from sympy.solvers.inequalities import solve_univariate_inequality

from .util import L, step, SolveError, interval_latex


def _real_roots(e):
    """Pierwiastki nieparzystego stopnia jako rzeczywiste (do obliczeń numerycznych)."""
    return e.replace(lambda s: s.is_Pow and s.exp.is_Rational and not s.exp.is_Integer and s.exp.q % 2 == 1,
                     lambda s: sp.sign(s.base) * sp.Abs(s.base) ** s.exp)


def _num(e, var, val):
    try:
        v = complex(sp.N(_real_roots(e).subs(var, val), 30))
        return v if abs(v.imag) < 1e-12 * max(1, abs(v.real)) else None
    except Exception:
        return None


def _complexity(e):
    return sp.count_ops(e) + len(str(e)) / 50


def _nicest(g):
    cands = [g]
    for fn in (sp.simplify, lambda t: sp.powsimp(t, force=True), lambda t: sp.logcombine(t, force=True),
               lambda t: sp.expand_log(sp.simplify(t), force=True),
               lambda t: sp.simplify(sp.powsimp(sp.expand_log(t, force=True), force=True)), sp.factor, sp.radsimp):
        try:
            cands.append(fn(g))
        except Exception:
            pass
    good = [c for c in cands if not c.has(sp.I)]
    return min(good or cands, key=_complexity)


def _domain(f, x, dom):
    if dom is not None:
        return dom
    try:
        return continuous_domain(f, x, sp.S.Reals)
    except Exception:
        return sp.S.Reals


def _samples(rng):
    """Kilka punktów wewnątrz zbioru wartości."""
    pts = []
    try:
        for part in (rng.args if isinstance(rng, sp.Union) else [rng]):
            a, b = part.inf, part.sup
            if a.is_finite and b.is_finite:
                pts += [a + (b - a) * t for t in (sp.Rational(1, 7), sp.Rational(1, 2), sp.Rational(5, 6))]
            elif a.is_finite:
                pts += [a + t for t in (sp.Rational(1, 3), 2, 17)]
            elif b.is_finite:
                pts += [b - t for t in (sp.Rational(1, 3), 2, 17)]
            else:
                pts += [sp.Rational(-13, 3), sp.Rational(1, 3), sp.Rational(7, 2)]
    except Exception:
        pts = [sp.Rational(1, 3), sp.Rational(7, 5)]
    return pts


def _odd_power_shift(f, x, y):
    """f = a(x−h)^k + c dla nieparzystego k → x = h + ((y−c)/a)^{1/k}."""
    if not f.is_polynomial(x):
        return None
    p = sp.Poly(f, x)
    k = p.degree()
    if k < 3 or k % 2 == 0:
        return None
    a = p.LC()
    h = -p.coeff_monomial(x ** (k - 1)) / (k * a)
    rest = sp.expand(f - a * (x - h) ** k)
    if rest.has(x):
        return None
    return h + ((y - rest) / a) ** sp.Rational(1, k), a, h, rest, k


def inverse_function(f, x, dom=None, name="f"):
    y = sp.Symbol("y")
    steps = []
    D = _domain(f, x, dom)
    # różnowartościowość: znak pochodnej
    d = sp.simplify(sp.diff(f, x))
    mono = None
    try:
        pos = solve_univariate_inequality(d > 0, x, relational=False, domain=D) if not d.is_number else (D if d > 0 else sp.EmptySet)
        neg = solve_univariate_inequality(d < 0, x, relational=False, domain=D) if not d.is_number else (D if d < 0 else sp.EmptySet)
        pos, neg = pos.intersect(D), neg.intersect(D)
        if neg.measure == 0:
            mono = "rosnąca"
        elif pos.measure == 0:
            mono = "malejąca"
        else:
            raise SolveError(
                f"Funkcja nie jest różnowartościowa na ${interval_latex(D)}$ (rośnie na ${interval_latex(pos)}$, "
                f"maleje na ${interval_latex(neg)}$), więc nie ma funkcji odwrotnej. Zawęź dziedzinę, "
                f"np. ${name}(x) = \\dots,\\ x \\in {interval_latex(pos.args[0] if isinstance(pos, sp.Union) else pos)}$.")
    except SolveError:
        raise
    except Exception:
        mono = None
    if mono is None:
        # numerycznie: znak pochodnej (z pierwiastkami rzeczywistymi) w wielu punktach dziedziny
        fr = _real_roots(f)
        lo = D.inf if D.inf.is_finite else sp.Integer(-60)
        hi = D.sup if D.sup.is_finite else sp.Integer(60)
        vals = []
        h = sp.Rational(1, 10 ** 6)
        for i in range(1, 400):
            xv = lo + (hi - lo) * sp.Rational(i, 400) + sp.Rational(1, 997)
            a_, b_ = _num(fr, x, xv - h), _num(fr, x, xv + h)
            if a_ is not None and b_ is not None and abs(b_.real - a_.real) > 1e-15:
                vals.append(b_.real - a_.real)
        if vals and all(v > 0 for v in vals):
            mono = "rosnąca"
        elif vals and all(v < 0 for v in vals):
            mono = "malejąca"
    if mono:
        steps.append(step(f"Funkcja jest {mono} na ${interval_latex(D)}$ (znak pochodnej), więc jest różnowartościowa",
                          f"{name}'(x) = {L(d)}"))
    try:
        rng = function_range(f, x, D)
    except Exception:
        rng = None
    if (rng is None or isinstance(rng, sp.ConditionSet)) and mono and (isinstance(D, sp.Interval) or D == sp.S.Reals):
        from .limits import one_sided, DNE
        fr = _real_roots(f)      # ∛ jako pierwiastek rzeczywisty
        ends = []
        for pt, side, opn in ((D.inf, 1, D.left_open), (D.sup, -1, D.right_open)):
            if pt.is_finite and not opn:
                ends.append((sp.simplify(fr.subs(x, pt)), False))
            else:
                v = one_sided(fr, x, pt, side).value
                ends.append((v, True))
        try:
            if all(v is not None and v is not DNE and v.is_extended_real for v, _ in ends):
                (a, ao), (b, bo) = ends
                if mono == "malejąca":
                    (a, ao), (b, bo) = (b, bo), (a, ao)
                rng = sp.Interval(a, b, ao, bo)
        except Exception:
            rng = None
    # rozwiąż y = f(x) względem x
    special = _odd_power_shift(f, x, y)
    cands = []
    if special:
        g, a, h, c, k = special
        steps.append(step("Zwiń wielomian do pełnej potęgi",
                          f"{name}(x) = {L(a * sp.Symbol('Q') ** k).replace('Q', L(x - h, True))} {'+' if c >= 0 else '-'} {L(abs(c))}"))
        cands.append(g)
    try:
        sols = sp.solve(sp.Eq(f, y), x)
    except Exception:
        sols = []
    cands += [s for s in sols if not s.has(sp.I)]
    if f.has(sp.sin, sp.cos, sp.tan, sp.cot):
        cands += [s + k_ * sp.pi for s in list(cands) for k_ in (-3, -2, -1, 1, 2, 3)]
    pts = _samples(rng) if rng is not None else [sp.Rational(1, 3), sp.Rational(7, 5)]
    chosen = None
    for g in cands:
        ok = True
        for yy in pts:
            xv = _num(g, y, yy)
            if xv is None:
                ok = False
                break
            xr = sp.Float(xv.real, 25)
            try:
                inside = D.contains(xr)
                if inside not in (True, sp.true):
                    ok = False
                    break
            except Exception:
                pass
            back = _num(f, x, xr)
            if back is None or abs(back - complex(sp.N(yy))) > 1e-8 * max(1, abs(complex(sp.N(yy)))):
                ok = False
                break
        if ok:
            chosen = g
            break
    if chosen is None:
        raise SolveError("Nie udało się wyznaczyć wzoru funkcji odwrotnej.")
    chosen = _nicest(chosen)
    try:
        from .equations import solve_eq
        sol = solve_eq(f, y, x)
        sub = sol.steps
    except Exception:
        sub = []
    steps.append(step(f"Zapisz $y = {name}(x)$ i wyznacz $x$ w zależności od $y$",
                      f"y = {L(f)} \\iff x = {L(chosen)}", sub if sub and not special else None))
    finv = chosen.subs(y, x)
    steps.append(step("Zamień oznaczenia zmiennych $x \\leftrightarrow y$", f"{name}^{{-1}}(x) = {L(finv)}"))
    if rng is not None:
        steps.append(step(f"Dziedzina funkcji odwrotnej to zbiór wartości funkcji ${name}$",
                          f"D_{{{name}^{{-1}}}} = ZW_{{{name}}} = {interval_latex(rng)}, \\qquad "
                          f"ZW_{{{name}^{{-1}}}} = D_{{{name}}} = {interval_latex(D)}"))
    ans = [f"{name}^{{-1}}(x) = {L(finv)}"]
    if rng is not None:
        ans.append(f"x \\in {interval_latex(rng)}")
    return {"title": "Funkcja odwrotna", "steps": steps, "answer": ans, "_finv": finv, "_rng": rng, "_dom": D}


def inverse_derivative(f, x, y0, name="f"):
    from .equations import solve_eq
    steps = [step("Twierdzenie o pochodnej funkcji odwrotnej",
                  f"\\left({name}^{{-1}}\\right)'(y_0) = \\frac{{1}}{{{name}'(x_0)}}, \\quad \\text{{gdzie }} {name}(x_0) = y_0")]
    sol = solve_eq(f, y0, x)
    xs = [s for s in sol.solutions if s.is_real is not False]
    if not xs:
        raise SolveError("Równanie f(x) = y₀ nie ma rozwiązań — y₀ nie należy do zbioru wartości.")
    steps.append(step(f"Znajdź $x_0$: rozwiąż ${name}(x) = {L(y0)}$", ", ".join(f"x_0 = {L(v)}" for v in xs), sol.steps))
    d = sp.diff(f, x)
    res = []
    for x0 in xs:
        dv = sp.simplify(d.subs(x, x0))
        steps.append(step(f"Oblicz pochodną ${name}'(x)$ w punkcie $x_0 = {L(x0)}$",
                          f"{name}'(x) = {L(d)}, \\qquad {name}'({L(x0)}) = {L(dv)}"))
        if dv == 0:
            raise SolveError(f"{name}'(x₀) = 0 — pochodna funkcji odwrotnej w tym punkcie nie istnieje.")
        r = sp.simplify(1 / dv)
        res.append(r)
        steps.append(step("Podstaw do wzoru", f"\\left({name}^{{-1}}\\right)'({L(y0)}) = \\frac{{1}}{{{L(dv)}}} = {L(r)}"))
    ans = [f"\\left({name}^{{-1}}\\right)'({L(y0)}) = {L(r)}" for r in res]
    return {"title": "Pochodna funkcji odwrotnej", "steps": steps, "answer": ans}
