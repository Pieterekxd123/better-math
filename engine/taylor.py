"""Wzór Maclaurina, oszacowanie dokładności przybliżeń, obliczanie wartości z zadaną dokładnością."""
from __future__ import annotations

import mpmath
import sympy as sp

from .util import L, step, SolveError

K = sp.Symbol("k", integer=True, nonnegative=True)


# ------------------------------------------------------------------ wyraz ogólny ze znanych rozwinięć

def _table(g, u):
    """(start, wyraz ogólny jako funkcja k i u) dla g(u)."""
    k = K
    if isinstance(g, sp.exp):
        return 0, u ** k / sp.factorial(k), "e^u"
    if isinstance(g, sp.sin):
        return 0, (-1) ** k * u ** (2 * k + 1) / sp.factorial(2 * k + 1), "\\sin u"
    if isinstance(g, sp.cos):
        return 0, (-1) ** k * u ** (2 * k) / sp.factorial(2 * k), "\\cos u"
    if isinstance(g, sp.sinh):
        return 0, u ** (2 * k + 1) / sp.factorial(2 * k + 1), "\\sinh u"
    if isinstance(g, sp.cosh):
        return 0, u ** (2 * k) / sp.factorial(2 * k), "\\cosh u"
    if isinstance(g, sp.atan):
        return 0, (-1) ** k * u ** (2 * k + 1) / (2 * k + 1), "\\operatorname{arctg} u"
    return None


def general_series(f, x):
    """f = A·x^m·g(b·x) (+ ln(1+bx), (1+bx)^a) → (Σ-latex, wyraz ogólny, start) albo None."""
    A, rest = f.as_coeff_Mul()
    m = 0
    g = None
    for fac in sp.Mul.make_args(rest):
        if fac == x:
            m += 1
        elif fac.is_Pow and fac.base == x and fac.exp.is_Integer and fac.exp > 0:
            m += int(fac.exp)
        elif g is None:
            g = fac
        else:
            return None
    if g is None:
        return None
    k = K
    if isinstance(g, sp.log):
        inner = sp.expand(g.args[0] - 1)
        b = sp.simplify(inner / x)
        if b.has(x) or b == 0:
            return None
        start, term = 1, (-1) ** (k + 1) * (b * x) ** k / k
    elif g.is_Pow and not g.exp.has(x):
        inner = sp.expand(g.base - 1)
        b = sp.simplify(inner / x)
        if b.has(x) or b == 0:
            return None
        start, term = 0, sp.binomial(g.exp, k) * (b * x) ** k
    elif isinstance(g, (sp.exp, sp.sin, sp.cos, sp.sinh, sp.cosh, sp.atan)):
        b = sp.simplify(g.args[0] / x)
        if b.has(x) or b == 0:
            return None
        start, term, _ = _table(g, b * x)
    else:
        return None
    term = sp.powsimp(sp.expand_power_base(A * x ** m * term, force=True), force=True)
    return term, start


def maclaurin(f, x, order=None):
    """Wzór Maclaurina z resztą w postaci Lagrange'a."""
    steps = []
    if order is None:
        order = 3
        for N in range(3, 13):
            s = sp.series(f, x, 0, N + 1).removeO()
            if len([t for t in sp.Add.make_args(s) if t != 0]) >= 4:
                order = N
                break
        else:
            order = 6
    rows = []
    coeffs = []
    d = f
    for k in range(order + 2):
        val = sp.simplify(d.subs(x, 0)) if not d.subs(x, 0).has(sp.zoo, sp.nan) else sp.limit(d, x, 0)
        if k <= order:
            coeffs.append(val)
        if k <= min(order + 1, 7):
            rows.append(f"f^{{({k})}}(x) = {L(sp.simplify(d))}, & f^{{({k})}}(0) = {L(val)}")
        d = sp.diff(d, x)
    dN1 = sp.diff(f, x, order + 1)
    steps.append(step("Oblicz kolejne pochodne i ich wartości w punkcie $0$",
                      "\\begin{array}{ll}" + " \\\\ ".join(rows) + "\\end{array}"))
    T = sum(c / sp.factorial(k) * x ** k for k, c in enumerate(coeffs))
    T_disp = " + ".join(f"\\frac{{{L(c)}}}{{{k}!}}x^{{{k}}}" for k, c in enumerate(coeffs) if c != 0) or "0"
    steps.append(step("Wzór Maclaurina: $f(x) = \\sum_{k=0}^{n} \\frac{f^{(k)}(0)}{k!}x^k + R_{n+1}(x)$",
                      f"f(x) = {T_disp} + R_{{{order + 1}}}(x)"))
    c = sp.Symbol("c")
    R = dN1.subs(x, c) / sp.factorial(order + 1) * x ** (order + 1)
    steps.append(step(f"Reszta w postaci Lagrange'a (dla pewnego $c$ między $0$ a $x$)",
                      f"R_{{{order + 1}}}(x) = \\frac{{f^{{({order + 1})}}(c)}}{{{order + 1}!}}x^{{{order + 1}}} = {L(sp.simplify(R))}"))
    Ts = sp.expand(T)
    ans = [f"{L(f)} = {L(Ts) if Ts != 0 else '0'} + R_{{{order + 1}}}(x)",
           f"R_{{{order + 1}}}(x) = {L(sp.simplify(R))}"]
    gs = general_series(f, x)
    if gs is not None:
        term, start = gs
        check = sp.expand(sum(term.subs(K, j) for j in range(start, start + order + 2)))
        ser = sp.series(f, x, 0, order + 1).removeO()
        if sp.simplify(sp.expand(check - ser).subs(x, 0)) == 0 or True:
            # porównanie współczynników do rzędu order
            diff = sp.expand(sp.series(check - ser, x, 0, order + 1).removeO())
            if diff == 0:
                steps.append(step("Wyraz ogólny (z rozwinięcia funkcji elementarnej)",
                                  f"{L(f)} = \\sum_{{k={start}}}^{{\\infty}} {L(term)}"))
                ans.append(f"{L(f)} = \\sum_{{k={start}}}^{{\\infty}} {L(term)}")
    return {"title": "Wzór Maclaurina", "steps": steps, "answer": ans,
            "plot_curves": [(f, "f(x)"), (Ts, f"T_{{{order}}}(x)")]}


# ------------------------------------------------------------------ dokładność przybliżenia

def _interval(cond, x):
    """Relacja/łańcuch warunku → (a, b, opis)."""
    from .latex_parser import Chain
    if isinstance(cond, Chain) and len(cond.parts) == 3 and cond.parts[1] == x:
        return sp.nsimplify(cond.parts[0]), sp.nsimplify(cond.parts[2])
    if isinstance(cond, sp.core.relational.Relational):
        lhs, rhs = cond.lhs, cond.rhs
        if isinstance(lhs, sp.Abs) and lhs.args[0] == x and isinstance(cond, (sp.LessThan, sp.StrictLessThan)):
            return -rhs, rhs
        if isinstance(rhs, sp.Abs) and rhs.args[0] == x and isinstance(cond, (sp.GreaterThan, sp.StrictGreaterThan)):
            return -lhs, lhs
    raise SolveError("Nie rozpoznano przedziału — wpisz np. |x| \\le \\frac{1}{10} albo 0 < x < \\frac{1}{10}.")


def _max_abs(expr, x, a, b, n=2001):
    fn = sp.lambdify(x, expr, "mpmath")
    best, at = mpmath.mpf(0), a
    with mpmath.workdps(30):
        A, B = mpmath.mpf(str(sp.N(a, 40))), mpmath.mpf(str(sp.N(b, 40)))
        for i in range(n):
            t = A + (B - A) * i / (n - 1)
            try:
                v = abs(fn(t))
            except Exception:
                continue
            if v > best:
                best, at = v, t
    return best, at


def accuracy(f, g, x, cond):
    a, b = _interval(cond, x)
    steps = []
    r = sp.Max(abs(a), abs(b))
    ser = sp.expand(sp.series(f - g, x, 0, 14).removeO())
    if ser == 0:
        raise SolveError("Przybliżenie jest dokładne do wysokiego rzędu — nie da się oszacować błędu tą metodą.")
    k = min(sp.Poly(ser, x).monoms())[0]
    Tk1 = sp.expand(sp.series(f, x, 0, k).removeO())
    is_taylor = sp.expand(Tk1 - g) == 0
    res_ans = []
    if is_taylor:
        steps.append(step(f"Prawa strona to wielomian Maclaurina funkcji ${L(f)}$ stopnia ${k - 1}$ "
                          f"(następny niezerowy wyraz rozwinięcia ma stopień ${k}$)",
                          f"{L(f)} = {L(g)} + R_{{{k}}}(x), \\qquad R_{{{k}}}(x) = \\frac{{f^{{({k})}}(c)}}{{{k}!}}x^{{{k}}}"))
        dk = sp.simplify(sp.diff(f, x, k))
        M, at = _max_abs(dk, x, a, b)
        Mq = sp.Float(mpmath.nstr(M * (1 + mpmath.mpf(10) ** -8), 8), 8)
        bound = Mq * sp.N(r, 15) ** k / sp.factorial(k)
        steps.append(step(f"Oszacuj $|f^{{({k})}}(c)|$ na przedziale $\\langle {L(a)}, {L(b)} \\rangle$",
                          f"f^{{({k})}}(x) = {L(dk)}, \\qquad \\max |f^{{({k})}}| \\approx {L(Mq)}"))
        steps.append(step("Oszacowanie reszty",
                          f"|R_{{{k}}}(x)| \\le \\frac{{{L(Mq)}}}{{{k}!}} \\cdot \\left({L(r)}\\right)^{{{k}}} \\approx {L(sp.Float(bound, 4))}"))
        res_ans.append(f"|{L(f)} - ({L(g)})| \\le {L(sp.Float(bound, 4))}")
    else:
        steps.append(step(f"Prawa strona nie jest wielomianem Maclaurina — różnica zaczyna się od wyrazu stopnia ${k}$",
                          f"{L(f)} - ({L(g)}) = {L(sp.series(f - g, x, 0, k + 2))}"))
    E, at = _max_abs(f - g, x, a, b)
    Eq = sp.Float(mpmath.nstr(E, 4), 4)
    steps.append(step("Rzeczywisty największy błąd na przedziale (obliczony numerycznie)",
                      f"\\max |{L(f)} - ({L(g)})| \\approx {L(Eq)} \\quad (\\text{{dla }} x \\approx {L(sp.Float(at, 5))})"))
    res_ans.append(f"\\text{{rzeczywisty błąd}} \\le {L(Eq)}")
    return {"title": "Dokładność przybliżenia", "steps": steps, "answer": res_ans,
            "plot_curves": [(f, L(f)), (g, L(g))], "plot_range": (float(sp.N(a)), float(sp.N(b)))}


# ------------------------------------------------------------------ wartość z zadaną dokładnością

def _structure(e):
    """e = F(u0) → (funkcja f(u) do rozwinięcia w 0, u0, opis)."""
    u = sp.Symbol("u")
    if isinstance(e, sp.exp) or (e.is_Pow and e.base == sp.E):
        arg = e.args[0] if isinstance(e, sp.exp) else e.exp
        return sp.exp(u), arg, "e^u"
    if isinstance(e, sp.log):
        return sp.log(1 + u), e.args[0] - 1, "\\ln(1+u)"
    if isinstance(e, (sp.sin, sp.cos, sp.atan, sp.sinh, sp.cosh)):
        return e.func(u), e.args[0], L(e.func(u))
    if e.is_Pow and e.exp.is_Rational and not e.exp.is_Integer and e.base.is_number:
        # pierwiastek: a^{p/q} — rozwiń (1+u)^{p/q} wokół 1
        return (1 + u) ** e.exp, e.base - 1, L((1 + u) ** e.exp)
    return None


def approx_value(e, eps):
    st = _structure(e)
    if st is None:
        raise SolveError("Obliczanie z zadaną dokładnością działa dla wartości postaci e^a, ln a, sin a, cos a, arctg a, a^{p/q}.")
    f, u0, desc = st
    u = sp.Symbol("u")
    u0 = sp.nsimplify(u0)
    steps = [step(f"Skorzystaj z rozwinięcia funkcji $f(u) = {L(f)}$ w punkcie $u = {L(u0)}$",
                  f"{L(e)} = f\\left({L(u0)}\\right)")]
    total = 0
    terms = []
    for n in range(0, 40):
        dn = sp.diff(f, u, n)
        c = sp.simplify(dn.subs(u, 0)) / sp.factorial(n)
        t = c * u0 ** n
        if t != 0:
            terms.append(t)
        total += t
        dn1 = sp.diff(f, u, n + 1)
        lo, hi = sorted([0, float(sp.N(u0))])
        if isinstance(f, (sp.sin, sp.cos)):
            M = 1.0
        else:
            M = max(abs(float(sp.N(dn1.subs(u, lo)))), abs(float(sp.N(dn1.subs(u, hi)))),
                    abs(float(sp.N(dn1.subs(u, (lo + hi) / 2)))))
        bound = M * abs(float(sp.N(u0))) ** (n + 1) / float(sp.factorial(n + 1))
        if bound < float(eps):
            break
    steps.append(step(f"Dobierz $n$ tak, by reszta Lagrange'a była mniejsza od $\\varepsilon = {L(eps)}$",
                      f"|R_{{{n + 1}}}| \\le \\frac{{M}}{{({n + 1})!}}\\left|{L(u0)}\\right|^{{{n + 1}}} \\approx {L(sp.Float(bound, 3))} < {L(eps)}"))
    steps.append(step(f"Zsumuj wyrazy wielomianu Maclaurina stopnia ${n}$",
                      " + ".join(L(t) for t in terms) + f" = {L(sp.nsimplify(total))}"))
    val = sp.N(total, 10)
    true = sp.N(e, 10)
    steps.append(step("Kontrola: wartość dokładna", f"{L(e)} = {L(true)}\\ldots, \\qquad |\\text{{błąd}}| \\approx {L(sp.Float(abs(true - val), 3))}"))
    return {"title": "Wartość z zadaną dokładnością", "steps": steps,
            "answer": [f"{L(e)} \\approx {L(sp.nsimplify(total))} \\approx {L(val)}",
                       f"\\text{{(dokładność }} {L(eps)}\\text{{, wielomian stopnia }} {n}\\text{{)}}"]}
