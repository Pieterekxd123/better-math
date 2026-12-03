"""Upraszczanie, rozwijanie i rozkład na czynniki — z krokami."""
from __future__ import annotations

import sympy as sp

from .util import L, step, num_paren, evaluate, main_var


def _expand_terms_raw(e):
    """Rozwija każdy składnik osobno, bez redukcji wyrazów podobnych."""
    pieces = []
    for t in sp.Add.make_args(e):
        ex = sp.expand(t)
        pieces.extend(sp.Add.make_args(ex))
    if len(pieces) == 1:
        return pieces[0]
    return sp.Add(*pieces, evaluate=False)


def _formula_note(e):
    """Wzory skróconego mnożenia w wyrażeniu."""
    notes = []
    for p in sp.preorder_traversal(e):
        if p.is_Pow and p.base.is_Add and len(p.base.args) == 2 and p.exp in (2, 3):
            a, b = p.base.args
            if p.exp == 2:
                sign = "-" if b.could_extract_minus_sign() else "+"
                bb = -b if sign == "-" else b
                notes.append(step(
                    f"Wzór skróconego mnożenia: $(a {sign} b)^2 = a^2 {sign} 2ab + b^2$",
                    f"{L(p)} = {L(sp.expand(p))}"))
            else:
                notes.append(step("Wzór na sześcian sumy/różnicy", f"{L(p)} = {L(sp.expand(p))}"))
        elif p.is_Mul and len(p.args) == 2 and all(a.is_Add and len(a.args) == 2 for a in p.args):
            a1, a2 = p.args
            if sp.expand(a1.args[0] - a2.args[0]) == 0 and sp.expand(a1.args[1] + a2.args[1]) == 0 or \
                    sp.expand(a1.args[1] - a2.args[1]) == 0 and sp.expand(a1.args[0] + a2.args[0]) == 0:
                notes.append(step("Wzór skróconego mnożenia: $(a+b)(a-b) = a^2 - b^2$",
                                  f"{L(p)} = {L(sp.expand(p))}"))
    return notes[:4]


def expand_steps(expr):
    steps = []
    e = evaluate(expr)
    raw = _expand_terms_raw(e)
    full = sp.expand(e)
    if L(raw, True) != L(e) and L(raw, True) != L(full):
        steps.append(step("Rozwiń nawiasy (wymnóż każdy iloczyn)", L(raw, True), _formula_note(e)))
    if full != e:
        steps.append(step("Zredukuj wyrazy podobne i uporządkuj", full))
    return full, steps


def simplify_steps(expr):
    steps = []
    e = evaluate(expr)
    if L(expr, True) != L(e):
        steps.append(step("Uporządkuj wyrażenie i zredukuj wyrazy podobne", e))
    cur = e
    x = main_var(cur)

    # wyrażenia wymierne
    num, den = sp.fraction(sp.together(cur))
    if den.free_symbols and den != 1:
        t = sp.together(cur)
        if t != cur:
            steps.append(step("Sprowadź do wspólnego mianownika", t))
        n2, d2 = sp.fraction(t)
        fn, fd = sp.factor(n2), sp.factor(d2)
        if fn != n2 or fd != d2:
            shown = sp.Mul(fn, sp.Pow(fd, -1, evaluate=False), evaluate=False)
            steps.append(step("Rozłóż licznik i mianownik na czynniki", L(shown, True)))
        c = sp.cancel(t)
        g = sp.gcd(fn, fd)
        if c != t and sp.simplify(g) != 1:
            steps.append(step(f"Skróć wspólny czynnik ${L(g)}$", sp.factor(c) if sp.count_ops(sp.factor(c)) <= sp.count_ops(c) else c))
            cur = c
        else:
            cur = t
    else:
        ex = sp.expand(cur)
        if ex != cur and sp.count_ops(ex) <= sp.count_ops(cur) * 2 + 4 and not cur.has(sp.Abs):
            raw = _expand_terms_raw(cur)
            if L(raw, True) != L(ex) and L(raw, True) != L(cur):
                steps.append(step("Rozwiń nawiasy", L(raw, True), _formula_note(cur)))
                steps.append(step("Zredukuj wyrazy podobne", ex))
            else:
                steps.append(step("Rozwiń nawiasy i zredukuj wyrazy podobne", ex, _formula_note(cur)))
            cur = ex

    if cur.has(sp.sin, sp.cos, sp.tan, sp.cot):
        t = sp.trigsimp(cur)
        if t != cur and sp.count_ops(t) < sp.count_ops(cur):
            steps.append(step("Zastosuj tożsamości trygonometryczne (np. $\\sin^2 x + \\cos^2 x = 1$)", t))
            cur = t
    if cur.has(sp.log):
        t = sp.logcombine(cur, force=True)
        if t != cur and sp.count_ops(t) < sp.count_ops(cur):
            steps.append(step("Zastosuj własności logarytmów", t))
            cur = t
    if cur.has(sp.Pow, sp.exp):
        t = sp.powsimp(cur)
        if t != cur and sp.count_ops(t) < sp.count_ops(cur):
            steps.append(step("Zastosuj własności potęg", t))
            cur = t
    try:
        s = sp.simplify(cur)
        if s != cur and sp.count_ops(s) < sp.count_ops(cur):
            steps.append(step("Uprość", s))
            cur = s
    except Exception:
        pass
    return cur, steps


# -------------------------------------------------------------- rozkład na czynniki

def _quad_factor_steps(p, x):
    """Rozkład trójmianu ax^2+bx+c. Zwraca (postać, kroki) lub None."""
    a, b, c = sp.Poly(p, x).all_coeffs()
    steps = []
    if b == 0 and a.is_number and c.is_number and (a > 0) != (c > 0):
        sa, sc = sp.sqrt(abs(a)), sp.sqrt(abs(c))
        if a > 0:
            res = (sa * x - sc) * (sa * x + sc)
            steps.append(step("Zastosuj wzór na różnicę kwadratów $a^2 - b^2 = (a-b)(a+b)$",
                              f"({L(sa * x)})^2 - ({L(sc)})^2 = {L(res)}"))
            return res, steps
    delta = b ** 2 - 4 * a * c
    if not delta.is_number:
        return None
    steps.append(step("Oblicz wyróżnik $\\Delta = b^2 - 4ac$",
                      f"\\Delta = {num_paren(b)}^2 - 4 \\cdot {num_paren(a)} \\cdot {num_paren(c)} = {L(delta)}"))
    if delta < 0:
        steps.append(step("$\\Delta < 0$ — trójmian nie rozkłada się na czynniki liniowe nad $\\mathbb{R}$"))
        return p, steps
    if delta == 0:
        x0 = -b / (2 * a)
        steps.append(step("$\\Delta = 0$, więc trójmian ma jeden pierwiastek podwójny",
                          f"x_0 = \\frac{{-b}}{{2a}} = {L(x0)}"))
        res = a * (x - x0) ** 2 if a != 1 else (x - x0) ** 2
        steps.append(step("Zapisz postać iloczynową $a(x - x_0)^2$", L(sp.Mul(a, (x - x0) ** 2, evaluate=False) if a != 1 else (x - x0) ** 2)))
        return res, steps
    sd = sp.sqrt(delta)
    x1 = sp.radsimp((-b - sd) / (2 * a))
    x2 = sp.radsimp((-b + sd) / (2 * a))
    steps.append(step("Oblicz pierwiastki trójmianu",
                      f"x_1 = \\frac{{-b - \\sqrt{{\\Delta}}}}{{2a}} = {L(x1)},\\quad x_2 = \\frac{{-b + \\sqrt{{\\Delta}}}}{{2a}} = {L(x2)}"))
    f1, f2 = sp.Add(x, -x1, evaluate=True), sp.Add(x, -x2, evaluate=True)
    shown = sp.Mul(f1, f2, evaluate=False) if a == 1 else sp.Mul(a, f1, f2, evaluate=False)
    steps.append(step("Zapisz postać iloczynową $a(x - x_1)(x - x_2)$", L(shown, True)))
    return shown, steps


def factor_steps(expr):
    e = sp.expand(evaluate(expr))
    x = main_var(e)
    steps = []
    if x is None:
        f = sp.factorint(e) if e.is_Integer else None
        return (sp.factor(e), steps)
    syms = e.free_symbols
    if len(syms) > 1 or not e.is_polynomial(x):
        f = sp.factor(e)
        if f != e:
            steps.append(step("Rozłóż wyrażenie na czynniki", f))
        return f, steps
    poly = sp.Poly(e, x)
    # wspólny czynnik
    cont, prim = poly.primitive()
    lowest = min(m[0] for m in prim.monoms())
    common = cont * x ** lowest
    if prim.LC() < 0 and prim.length() >= 1:
        common = -common
    rest = sp.expand(e / common) if common != 1 else e
    if common != 1:
        shown = sp.Mul(common, rest, evaluate=False)
        steps.append(step(f"Wyłącz wspólny czynnik ${L(common)}$ przed nawias", L(shown, True)))
    rp = sp.Poly(rest, x)
    deg = rp.degree()
    out_factor = rest
    if deg == 2:
        r = _quad_factor_steps(rest, x)
        if r:
            out_factor, sub = r
            steps.append(step(f"Rozłóż trójmian kwadratowy ${L(rest)}$", L(out_factor, True), sub))
    elif deg >= 3:
        fr = sp.factor(rest)
        if fr != rest:
            # spróbuj pokazać pierwiastek wymierny
            sub = []
            rr = [r for r in sp.roots(rp, filter="Q")] if deg <= 6 else []
            if rr:
                r0 = sorted(rr, key=lambda v: (abs(v), v))[0]
                q, _ = sp.div(rest, x - r0)
                sub.append(step(f"Sprawdź dzielniki wyrazu wolnego: $W({L(r0)}) = 0$, więc ${L(r0)}$ jest pierwiastkiem",
                                f"W({L(r0)}) = {L(rest.subs(x, r0))}"))
                sub.append(step(f"Podziel wielomian przez $({L(x - r0)})$", f"{L(rest)} = ({L(x - r0)})({L(q)})"))
            elif deg == 4 and all(m[0] % 2 == 0 for m in rp.monoms()):
                sub.append(step("Wielomian dwukwadratowy — podstaw $t = x^2$ i rozłóż trójmian"))
            else:
                sub.append(step("Pogrupuj wyrazy lub zastosuj wzory skróconego mnożenia"))
            steps.append(step("Rozłóż wielomian na czynniki", fr, sub))
            out_factor = fr
    if common != 1:
        final = sp.Mul(common, out_factor, evaluate=False)
    else:
        final = out_factor
    full = sp.factor(e)
    # jeśli sympy rozłożyło lepiej (np. dalsze czynniki) — dodaj krok
    try:
        if sp.expand(evaluate(final) - e) != 0:
            final = full
    except Exception:
        final = full
    if not steps and full != e:
        steps.append(step("Rozłóż na czynniki", full))
        final = full
    return final, steps
