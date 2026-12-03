"""Granice liczone ostrożnie.

SymPy potrafi zwrócić błędną granicę (np. dla (√(n²+9)−n)/(√(n²+4)−n) zwraca 1 zamiast 9/4,
a dla 2^{1/sin x} przy x→π⁻ zwraca 0 zamiast ∞). Dlatego każdy wynik symboliczny jest
konfrontowany z obliczeniem numerycznym (50+ cyfr) w punktach coraz bliższych granicy.
Gdy wynik się nie zgadza, próbowane są przekształcenia (sprzężenie, wzory na sumę funkcji
trygonometrycznych, podstawienie x = a ± t, okresowość dla ciągów, skracanie silni).
"""
from __future__ import annotations

import mpmath
import sympy as sp
from sympy.simplify.fu import TR9

from .util import L, step

SEQ_NAMES = {"n", "k", "m"}
DNE = sp.nan          # „granica nie istnieje”


class Outcome:
    """Wynik obliczenia granicy jednostronnej / w nieskończoności."""

    def __init__(self, value, how="exact", form=None, note=None):
        self.value = value          # liczba SymPy, ±oo, DNE, albo None (nie wiadomo)
        self.how = how              # exact | numeric | osc
        self.form = form            # przekształcone wyrażenie, na którym policzono granicę
        self.note = note            # opis przekształcenia (krok)


# ------------------------------------------------------------------ numeryka

def _points(a, side, seq):
    if a == sp.oo or a == -sp.oo:
        sgn = 1 if a == sp.oo else -1
        if seq:
            return [sgn * mpmath.mpf(10 ** k + 7) for k in (3, 4, 5, 6, 8, 10, 12)]
        # punkty „niewymierne” — żeby funkcje okresowe (cos πx …) nie trafiały zawsze w tę samą fazę
        with mpmath.workdps(80):
            return [sgn * (mpmath.mpf(10) ** k * mpmath.sqrt(2) + mpmath.mpf(1) / 7) for k in (3, 4, 5, 6, 8, 10, 12)]
    a_mp = mpmath.mpf(str(sp.N(a, 70))) if not a.is_Integer else mpmath.mpf(int(a))
    return [a_mp + side * mpmath.mpf(10) ** (-k) * mpmath.mpf("1.2345678") for k in (3, 4, 5, 6, 8, 10, 12)]


def profile(f, x, a, side=1, seq=False):
    """Wartości f w punktach zbliżających się do a. None, gdy nie da się policzyć."""
    if f.has(sp.Sum, sp.Product, sp.Integral, sp.Limit, sp.Derivative):
        return None
    try:
        fn = sp.lambdify(x, f, modules=["mpmath"])
    except Exception:
        return None
    vals = []
    with mpmath.workdps(60):
        for p in _points(a, side, seq):
            try:
                v = fn(p)
                v = mpmath.mpmathify(v)
                if isinstance(v, mpmath.mpc):
                    if abs(v.imag) > 1e-30 * max(1, abs(v.real)):
                        return None          # wartości zespolone — poza dziedziną rzeczywistą
                    v = v.real
                if mpmath.isnan(v):
                    continue
                vals.append(v)
            except Exception:
                continue
    return vals if len(vals) >= 4 else None


def classify(vals):
    """('conv', v) | ('inf', ±1) | ('osc', None) | ('unclear', None)."""
    if not vals:
        return ("unclear", None)
    last = vals[-4:]
    if all(mpmath.isinf(v) for v in last[-2:]):
        s = 1 if last[-1] > 0 else -1
        return ("inf", s)
    finite = [v for v in last if not mpmath.isinf(v)]
    if len(finite) < 4:
        return ("unclear", None)
    mags = [abs(v) for v in finite]
    same_sign = all(v > 0 for v in finite) or all(v < 0 for v in finite)
    if same_sign and all(mags[i + 1] > mags[i] * 1.5 for i in range(3)) and mags[-1] > 1e6:
        return ("inf", 1 if finite[-1] > 0 else -1)
    # oscylacje o malejącej amplitudzie → 0
    allf = [abs(v) for v in vals if not mpmath.isinf(v)]
    if len(allf) >= 6 and max(allf[-3:]) < 1e-4 and max(allf[-3:]) < 0.01 * max(allf[:3]):
        return ("conv", mpmath.mpf(0))
    diffs = [abs(finite[i + 1] - finite[i]) for i in range(3)]
    scale = max(1, abs(finite[-1]))
    if diffs[-1] < 1e-6 * scale and diffs[-1] <= diffs[0] + 1e-40:
        return ("conv", finite[-1])
    if same_sign and all(mags[i + 1] > mags[i] for i in range(3)):
        return ("grow", 1 if finite[-1] > 0 else -1)
    if not (all(diffs[i + 1] <= diffs[i] * 1.01 for i in range(2))):
        return ("osc", None)
    return ("unclear", None)


def consistent(value, vals):
    """Czy wynik symboliczny zgadza się z wartościami numerycznymi."""
    if vals is None:
        return True
    kind, v = classify(vals)
    if value is DNE or isinstance(value, sp.AccumBounds) or (isinstance(value, sp.Basic) and value.has(sp.AccumBounds)):
        # SymPy zwraca przedział, gdy wartości oscylują; próbkowanie może nie trafić w „dołki”
        # (np. e^x(1+sin x) zeruje się w punktach 3π/2+2kπ), więc sprzeciw tylko przy wyraźnej zbieżności
        return kind != "conv"
    if value == sp.zoo:
        return kind in ("osc", "unclear")
    if value in (sp.oo, -sp.oo):
        s = 1 if value == sp.oo else -1
        return (kind in ("inf", "grow") and v == s) or kind == "unclear"
    if value is None or not value.is_number or not value.is_finite:
        return False
    if not value.is_real:
        return False
    rv = mpmath.mpf(str(sp.N(value, 60)))
    scale = max(1, abs(rv))
    errs = [abs(t - rv) for t in vals[-4:] if not mpmath.isinf(t)]
    if len(errs) < 3:
        return False
    if errs[-1] < 1e-6 * scale:
        return True
    # wolna zbieżność (np. 1/ln x): błąd maleje i jest już mały
    return all(errs[i + 1] <= errs[i] * 1.0001 for i in range(len(errs) - 1)) and errs[-1] < 0.1 * scale \
        and kind not in ("conv",)


# ------------------------------------------------------------------ przekształcenia

def _is_sqrtish(t):
    t = -t if t.could_extract_minus_sign() else t
    for fac in sp.Mul.make_args(t):
        if fac.is_Pow and fac.exp.is_Rational and not fac.exp.is_Integer and fac.base.has(sp.Symbol):
            return True
    return False


def conjugate_form(e):
    """a − b z pierwiastkiem → (a² − b²)/(a + b) (mnożenie przez sprzężenie)."""
    def rat(s):
        u, v = s.args
        return sp.expand(u ** 2 - v ** 2) / (u - v)
    return e.replace(lambda s: s.is_Add and len(s.args) == 2 and any(_is_sqrtish(t) for t in s.args)
                     and all(t.has(sp.Symbol) for t in s.args), rat)


def seq_periodic_form(f, n):
    """Dla ciągu: sin(u_n), gdzie u_n ≈ mπn, zamień na ±sin(u_n − mπn) (n całkowite)."""
    ni = sp.Symbol(n.name, integer=True, positive=True)
    g = f.xreplace({n: ni})
    changed = False

    def fix(node):
        nonlocal changed
        u = node.args[0]
        try:
            c = sp.limit(u / (sp.pi * ni), ni, sp.oo)
        except Exception:
            return node
        if c.is_Integer and c != 0:
            w = sp.simplify(u - c * sp.pi * ni)
            if w.has(ni) and w != u:
                changed = True
                sign = (-1) ** (c * ni) if not isinstance(node, sp.tan) else 1
                return sign * node.func(w)
        return node

    g = g.replace(lambda s: isinstance(s, (sp.sin, sp.cos, sp.tan)) and s.args[0].has(ni), fix)
    if not changed:
        return None
    g = sp.powsimp(g, force=True)
    return g.xreplace({ni: n})


def _forms(f, x, seq):
    """Kolejne postacie wyrażenia do policzenia granicy: (wyrażenie, opis lub None)."""
    out = [(f, None)]
    if f.has(sp.factorial, sp.binomial, sp.gamma):
        try:
            g = sp.combsimp(sp.expand_func(f))
            if g != f:
                out.insert(0, (g, "Rozpisz silnie / symbole Newtona i skróć"))
        except Exception:
            pass
    base = list(out)
    for g, how in base:
        c = conjugate_form(g)
        if c != g:
            out.append((c, "Pomnóż i podziel przez sprzężenie: $a - b = \\frac{a^2 - b^2}{a + b}$"))
        if g.has(sp.sin, sp.cos):
            try:
                t = TR9(g)
                if t != g:
                    out.append((t, "Zamień różnicę funkcji trygonometrycznych na iloczyn: "
                                   "$\\sin\\alpha - \\sin\\beta = 2\\cos\\frac{\\alpha+\\beta}{2}\\sin\\frac{\\alpha-\\beta}{2}$"))
                    tc = conjugate_form(t)
                    if tc != t:
                        out.append((tc, "Zamień różnicę sinusów na iloczyn i pomnóż przez sprzężenie"))
            except Exception:
                pass
    if seq and f.has(sp.sin, sp.cos, sp.tan):
        p = seq_periodic_form(f, x)
        if p is not None:
            note = ("$n$ jest liczbą naturalną, więc $\\sin(t + k\\pi n) = (-1)^{kn}\\sin t$ "
                    "— wydziel z argumentu wielokrotność $\\pi n$")
            out.append((p, note))
            pc = conjugate_form(p)
            if pc != p:
                out.append((pc, note + ", a resztę pomnóż przez sprzężenie"))
    return out


def _safe_limit(g, x, a, d):
    try:
        r = sp.limit(g, x, a, d)
    except Exception:
        return None
    if isinstance(r, sp.Limit) or r.has(sp.Limit):
        return None
    return r


def _identify(v):
    """Rozpoznaje „ładną” wartość liczby z numeryki (0, ±∞, ułamki, π, e, ln 2 …)."""
    if abs(v) < 1e-7:
        return sp.Integer(0)
    try:
        g = sp.nsimplify(sp.Float(mpmath.nstr(v, 40), 40), [sp.pi, sp.E, sp.log(2), sp.log(3)],
                         tolerance=1e-15, rational=False)
        if g.is_number and abs(sp.N(g, 50) - sp.Float(mpmath.nstr(v, 40), 40)) < 1e-15 * max(1, abs(v)) \
                and len(str(g)) < 25:
            return g
    except Exception:
        pass
    return None


def one_sided(f, x, a, side, seq=False):
    """Granica jednostronna (side=±1) w punkcie skończonym albo w ±∞ (side ignorowane)."""
    inf = a in (sp.oo, -sp.oo)
    vals = profile(f, x, a, side, seq)
    tried = []
    for g, how in _forms(f, x, seq):
        if inf:
            cands = [_safe_limit(g, x, a, "-" if a == sp.oo else "+")]
        else:
            t = sp.Dummy("t", positive=True)
            cands = [_safe_limit(g.subs(x, a + side * t), t, 0, "+"),
                     _safe_limit(g, x, a, "+" if side > 0 else "-")]
        for r in cands:
            if r is None or r is sp.nan:
                continue
            tried.append(r)
            if consistent(r, vals):
                if isinstance(r, sp.AccumBounds) or r.has(sp.AccumBounds) or r == sp.zoo:
                    return Outcome(DNE, "osc", g, how)
                return Outcome(r, "exact", g, how)
    # Żaden wynik symboliczny nie zgadza się z numeryką. Numeryka bywa zawodna (np. 1 + 3^{-n}
    # zaokrągla się do 1), więc nie narzucamy jej wyniku wbrew SymPy — chyba że SymPy nie dał
    # żadnej konkretnej wartości (przedział oscylacji, ∞̃, błąd).
    definite = [r for r in tried if not (isinstance(r, sp.AccumBounds) or r.has(sp.AccumBounds) or r == sp.zoo)]
    if definite:
        return Outcome(definite[0], "exact", f, None)
    kind, v = classify(vals) if vals else ("unclear", None)
    if kind == "conv":
        ident = _identify(v)
        if ident is not None:
            return Outcome(ident, "numeric")
        return Outcome(sp.Float(mpmath.nstr(v, 15), 15), "numeric")
    if kind == "inf":
        return Outcome(sp.oo if v > 0 else -sp.oo, "numeric")
    if kind == "osc" and any(isinstance(r, sp.AccumBounds) or r.has(sp.AccumBounds) for r in tried):
        return Outcome(DNE, "osc")
    if vals is None and tried:
        r = tried[0]
        if isinstance(r, sp.AccumBounds) or r.has(sp.AccumBounds) or r == sp.zoo:
            return Outcome(DNE, "osc")
        return Outcome(r, "exact")
    return Outcome(None)


def squeeze_sum(f, n):
    """lim Σ_{k=a(n)}^{b(n)} g(n,k) z twierdzenia o trzech ciągach (g monotoniczne względem k)."""
    s = [s for s in sp.preorder_traversal(f) if isinstance(s, sp.Sum)]
    if len(s) != 1 or f != s[0]:
        return None
    s = s[0]
    k, lo, hi = s.limits[0]
    g = s.function
    cnt = sp.simplify(hi - lo + 1)
    g_lo, g_hi = g.subs(k, lo), g.subs(k, hi)
    try:
        A = sp.limit(cnt * g_lo, n, sp.oo)
        B = sp.limit(cnt * g_hi, n, sp.oo)
    except Exception:
        return None
    if A != B or not A.is_finite:
        return None
    # kontrola monotoniczności względem k (numerycznie dla kilku n)
    try:
        for nv in (10, 57, 300):
            vals = [float(g.subs({n: nv, k: kv})) for kv in range(int(lo.subs(n, nv)), int(hi.subs(n, nv)) + 1)]
            if not (all(vals[i] >= vals[i + 1] for i in range(len(vals) - 1)) or
                    all(vals[i] <= vals[i + 1] for i in range(len(vals) - 1))):
                return None
    except Exception:
        return None
    small, big = (cnt * g_hi, cnt * g_lo) if sp.simplify(g_lo - g_hi).is_nonnegative is not False else (cnt * g_lo, cnt * g_hi)
    steps = [
        step("Wszystkie składniki sumy leżą między najmniejszym a największym — oszacuj sumę z obu stron",
             f"{L(sp.simplify(small))} \\le {L(s)} \\le {L(sp.simplify(big))}"),
        step("Oba ograniczenia mają tę samą granicę — z twierdzenia o trzech ciągach",
             f"\\lim_{{{L(n)} \\to \\infty}} {L(sp.simplify(small))} = \\lim_{{{L(n)} \\to \\infty}} {L(sp.simplify(big))} = {L(A)}"),
    ]
    return A, steps
