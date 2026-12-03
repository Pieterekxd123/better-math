"""Wspólne narzędzia: drukowanie LaTeX po polsku, budowanie kroków, porządek zmiennych."""
from __future__ import annotations

import re

import sympy as sp
from sympy.printing.latex import LatexPrinter


class SolveError(Exception):
    """Błąd zrozumiały dla użytkownika (komunikat po polsku)."""


# ---------------------------------------------------------------- drukowanie

class PLPrinter(LatexPrinter):
    """Drukarka LaTeX z polskimi konwencjami (tg, ctg, log_b, ln)."""

    def _print_Mul(self, expr):
        # log(a)/log(b)  ->  log_b(a)
        args = list(expr.args)
        logs = [a for a in args if isinstance(a, sp.log)]
        invs = [a for a in args if a.is_Pow and a.exp == -1 and isinstance(a.base, sp.log)
                and a.base.args[0].is_number and a.base.args[0].is_positive and a.base.args[0] != sp.E]
        if len(logs) == 1 and len(invs) == 1:
            rest = [a for a in args if a is not logs[0] and a is not invs[0]]
            if all(r.is_number and r.is_Rational for r in rest):
                coeff = sp.Mul(*rest)
                base = invs[0].base.args[0]
                inner = self._print(logs[0].args[0])
                b = "" if base == 10 else "_{%s}" % self._print(base)
                core = r"\log%s{\left(%s \right)}" % (b, inner)
                if coeff == 1:
                    return core
                if coeff == -1:
                    return "- " + core
                return self._print(coeff) + " " + core
        # 2·3^{-n}·π  ->  \frac{2π}{3^n}
        negp = [a for a in args if a.is_Pow and not a.exp.is_number and a.exp.could_extract_minus_sign()]
        if negp:
            num = sp.Mul(*[a for a in args if a not in negp])
            den = sp.Mul(*[sp.Pow(a.base, -a.exp) for a in negp])
            sign = ""
            if num.could_extract_minus_sign():
                sign, num = "- ", -num
            return r"%s\frac{%s}{%s}" % (sign, self._print(num), self._print(den))
        return super()._print_Mul(expr)


_TRIG_PL = [
    (r"\operatorname{acot}", r"\operatorname{arcctg}"),
    (r"\operatorname{acot}", r"\operatorname{arcctg}"),
    (r"\arctan", r"\operatorname{arctg}"),
    (r"\tan", r"\operatorname{tg}"),
    (r"\cot", r"\operatorname{ctg}"),
    (r"\operatorname{arccot}", r"\operatorname{arcctg}"),
]


def L(e, raw: bool = False) -> str:
    """LaTeX wyrażenia. raw=True zachowuje kolejność składników (dla kroków)."""
    if isinstance(e, str):
        return e
    if isinstance(e, (list, tuple)):
        return r",\ ".join(L(a, raw) for a in e)
    if e is True or e == sp.true:
        return r"\text{prawda}"
    if e is False or e == sp.false:
        return r"\text{fałsz}"
    settings = dict(ln_notation=True, inv_trig_style="full")
    if raw:
        settings["order"] = "none"
    try:
        s = PLPrinter(settings).doprint(e)
    except Exception:
        s = sp.latex(e)
    for a, b in _TRIG_PL:
        s = s.replace(a, b)
    s = s.replace(r"\operatorname{arctg}", r"\operatorname{arctg}")
    return s


def num_paren(v) -> str:
    """Liczba w nawiasie, jeśli ujemna (do podstawiania we wzory)."""
    s = L(v)
    v = sp.sympify(v)
    if (v.is_number and v.is_extended_real and v.is_negative) or (v.is_Add):
        return r"\left(%s\right)" % s
    return s


def step(text: str, latex=None, substeps=None, raw: bool = False) -> dict:
    d = {"text": text}
    if latex is not None:
        d["latex"] = latex if isinstance(latex, str) else L(latex, raw)
    if substeps:
        d["substeps"] = [s for s in substeps if s]
    return d


def eq_latex(lhs, rhs, op: str = "=", raw: bool = True) -> str:
    ops = {"=": "=", "<": "<", ">": ">", "<=": r"\le", ">=": r"\ge", "!=": r"\ne"}
    return f"{L(lhs, raw)} {ops[op]} {L(rhs, raw)}"


# ---------------------------------------------------------------- zmienne

VAR_PRIORITY = ["x", "y", "z", "t", "a", "b", "n", "k", "u", "v", "w"]


def sort_vars(symbols) -> list:
    syms = list(symbols)

    def key(s):
        n = s.name
        return (VAR_PRIORITY.index(n) if n in VAR_PRIORITY else 50, n)

    return sorted(syms, key=key)


def main_var(expr):
    fs = [s for s in expr.free_symbols if isinstance(s, sp.Symbol)]
    if not fs:
        return None
    return sort_vars(fs)[0]


# ---------------------------------------------------------------- ewaluacja

CALC_TYPES = (sp.Integral, sp.Derivative, sp.Limit, sp.Sum, sp.Product)


def evaluate(e):
    """Przebudowuje drzewo z evaluate=True (nie liczy całek/pochodnych/granic)."""
    if isinstance(e, sp.MatrixBase):
        return e
    if not isinstance(e, sp.Basic) or e.is_Atom:
        return e
    args = [evaluate(a) for a in e.args]
    if isinstance(e, sp.core.relational.Relational):
        return e.func(*args, evaluate=False)
    try:
        return e.func(*args)
    except Exception:
        return e


def nice(e):
    """Ładna postać wyniku: racjonalizacja mianownika i drobne uproszczenia."""
    try:
        e = sp.sympify(e)
        if e.is_number:
            r = sp.radsimp(sp.nsimplify(e, rational=False)) if e.has(sp.Float) is False else e
            r = sp.simplify(r) if sp.count_ops(r) > 12 else r
            return r
        return e
    except Exception:
        return e


def approx(e, digits: int = 10):
    try:
        v = sp.N(e, digits)
        if v.is_number:
            if v.is_real is False and abs(sp.im(v)) > 1e-12:
                return v
            v = sp.re(v) if abs(sp.im(v)) < 1e-12 else v
            return v
    except Exception:
        pass
    return None


def approx_latex(e, digits: int = 10) -> str | None:
    v = approx(e, digits)
    if v is None:
        return None
    s = L(v)
    s = re.sub(r"(\d+\.\d*?)0+(?!\d)", r"\1", s)
    s = re.sub(r"(\d+)\.(?!\d)", r"\1", s)
    return s


def is_nice_number(e) -> bool:
    return e.is_Integer or (e.is_Rational and abs(e.q) < 10**6)


# ---------------------------------------------------------------- zbiory / przedziały po polsku

def interval_latex(s) -> str:
    """Przedziały w polskiej notacji: domknięte ⟨ ⟩."""
    if s == sp.S.Reals:
        return r"\mathbb{R}"
    if s == sp.S.EmptySet:
        return r"\varnothing"
    if isinstance(s, sp.Interval):
        lo = "(" if (s.left_open or s.left == -sp.oo) else r"\langle "
        ro = ")" if (s.right_open or s.right == sp.oo) else r"\rangle"
        return r"\left%s%s,\ %s\right%s" % (
            "(" if lo == "(" else r"\langle", L(s.left), L(s.right), ")" if ro == ")" else r"\rangle")
    if isinstance(s, sp.Union):
        return r" \cup ".join(interval_latex(a) for a in s.args)
    if isinstance(s, sp.FiniteSet):
        return r"\left\{" + r",\ ".join(L(a) for a in sorted_solutions(list(s))) + r"\right\}"
    if isinstance(s, sp.Complement):
        a, b = s.args
        return interval_latex(a) + r" \setminus " + interval_latex(b)
    return L(s)


def sorted_solutions(sols):
    def key(v):
        try:
            n = complex(sp.N(v))
            return (0, n.real, n.imag)
        except Exception:
            return (1, 0, 0)
    uniq = []
    for s in sols:
        if not any(sp.simplify(s - u) == 0 if (s.is_number and u.is_number) else s == u for u in uniq):
            uniq.append(s)
    return sorted(uniq, key=key)


def is_real_value(v) -> bool:
    try:
        if v.is_real:
            return True
        if v.is_real is False:
            return False
        c = complex(sp.N(v))
        return abs(c.imag) < 1e-10
    except Exception:
        return True
