"""Macierze i liczby całkowite."""
from __future__ import annotations

import sympy as sp

from .util import L, step


def ML(M, kind="pmatrix"):
    rows = [" & ".join(L(c) for c in M.row(i)) for i in range(M.rows)]
    return f"\\begin{{{kind}}}" + " \\\\ ".join(rows) + f"\\end{{{kind}}}"


def det_steps(M):
    n = M.rows
    steps = []
    if n == 1:
        return M[0, 0], steps
    if n == 2:
        a, b, c, d = M[0, 0], M[0, 1], M[1, 0], M[1, 1]
        val = sp.simplify(a * d - b * c)
        steps.append(step("Wyznacznik macierzy $2\\times2$: $ad - bc$",
                          f"{ML(M, 'vmatrix')} = {L(a)} \\cdot {L(d)} - {L(b)} \\cdot {L(c)} = {L(val)}"))
        return val, steps
    if n == 3:
        m = M
        plus = [m[0, 0] * m[1, 1] * m[2, 2], m[0, 1] * m[1, 2] * m[2, 0], m[0, 2] * m[1, 0] * m[2, 1]]
        minus = [m[0, 2] * m[1, 1] * m[2, 0], m[0, 0] * m[1, 2] * m[2, 1], m[0, 1] * m[1, 0] * m[2, 2]]
        val = sp.simplify(sum(plus) - sum(minus))
        steps.append(step("Zastosuj regułę Sarrusa: dopisz dwie pierwsze kolumny i odejmij iloczyny przekątnych",
                          f"({' + '.join(L(p) for p in plus)}) - ({' + '.join(L(p) for p in minus)}) = {L(val)}"))
        return val, steps
    # rozwinięcie Laplace'a wzdłuż pierwszego wiersza
    terms = []
    subs = []
    total = 0
    for j in range(n):
        if M[0, j] == 0:
            continue
        minor = M.minor_submatrix(0, j)
        md, mst = det_steps(minor)
        sign = (-1) ** j
        total += sign * M[0, j] * md
        terms.append(f"{'+' if sign > 0 else '-'} {L(M[0, j])} \\cdot {L(md)}")
        subs.append(step(f"Minor $M_{{1{j + 1}}}$", f"{ML(minor, 'vmatrix')} = {L(md)}", mst))
    val = sp.simplify(total)
    steps.append(step("Rozwinięcie Laplace'a względem pierwszego wiersza", " ".join(terms) + f" = {L(val)}", subs))
    return val, steps


def inverse_steps(M):
    d, dst = det_steps(M)
    steps = [step("Oblicz wyznacznik", f"\\det A = {L(d)}", dst)]
    if d == 0:
        steps.append(step("Wyznacznik jest równy $0$ — macierz nie ma odwrotności"))
        return None, steps
    adj = M.adjugate()
    inv = sp.simplify(M.inv())
    steps.append(step("Wyznacz macierz dołączoną (transponowana macierz dopełnień algebraicznych)", ML(adj)))
    steps.append(step("$A^{-1} = \\frac{1}{\\det A} \\cdot A^D$", f"\\frac{{1}}{{{L(d)}}}{ML(adj)} = {ML(inv)}"))
    return inv, steps


def matrix_info(M):
    pods = [{"title": "Macierz", "latex": ML(M)},
            {"title": "Wymiar", "latex": f"{M.rows} \\times {M.cols}"},
            {"title": "Transpozycja", "latex": ML(M.T)},
            {"title": "Rząd", "latex": L(M.rank())}]
    try:
        pods.append({"title": "Postać schodkowa zredukowana", "latex": ML(M.rref()[0])})
    except Exception:
        pass
    if M.is_square:
        try:
            pods.append({"title": "Ślad", "latex": L(M.trace())})
            ev = M.eigenvals()
            pods.append({"title": "Wartości własne",
                         "latex": ",\\ ".join(f"\\lambda = {L(k)}" + (f"\\ (\\times {v})" if v > 1 else "")
                                              for k, v in ev.items())})
            lam = sp.Symbol("lambda")
            pods.append({"title": "Wielomian charakterystyczny", "latex": L(sp.factor(M.charpoly(lam).as_expr()))})
        except Exception:
            pass
    return pods


def matrix_solve(M):
    """Pojedyncza macierz: wyznacznik + odwrotność."""
    out = {"title": "Macierz", "steps": [], "answer": []}
    if M.is_square:
        d, st = det_steps(M)
        out["title"] = "Wyznacznik macierzy"
        out["answer"] = [f"\\det A = {L(d)}"]
        out["steps"] = st
        if d != 0 and M.rows <= 4:
            inv, ist = inverse_steps(M)
            out["methods"] = [{"name": "Wyznacznik", "steps": st},
                              {"name": "Macierz odwrotna", "steps": ist}]
    else:
        out["answer"] = [ML(M)]
        out["steps"] = [step("Macierz nie jest kwadratowa — wyznaczono jej rząd", f"\\operatorname{{rz}} A = {M.rank()}")]
    return out


# ============================================================ liczby całkowite

def factor_ladder(n: int):
    steps = []
    m = n
    rows = []
    for p, e in sorted(sp.factorint(n).items()):
        for _ in range(e):
            rows.append(f"{m} & {p}")
            m //= p
    rows.append("1 &")
    steps.append(step("Dziel liczbę przez kolejne liczby pierwsze (rozkład „w słupku”)",
                      "\\begin{array}{r|l}" + " \\\\ ".join(rows) + "\\end{array}"))
    return steps


def factor_latex(n: int) -> str:
    f = sp.factorint(n)
    return " \\cdot ".join(f"{p}^{{{e}}}" if e > 1 else str(p) for p, e in sorted(f.items()))


def roman(n: int):
    if not 0 < n < 4000:
        return None
    vals = [(1000, "M"), (900, "CM"), (500, "D"), (400, "CD"), (100, "C"), (90, "XC"), (50, "L"), (40, "XL"),
            (10, "X"), (9, "IX"), (5, "V"), (4, "IV"), (1, "I")]
    s = ""
    for v, r in vals:
        while n >= v:
            s += r
            n -= v
    return s


def integer_info(n: int):
    pods = []
    an = abs(n)
    if an > 1 and an < 10 ** 30:
        pods.append({"title": "Rozkład na czynniki pierwsze", "latex": ("-" if n < 0 else "") + factor_latex(an)})
        pods.append({"title": "Czy liczba pierwsza?", "text": "tak" if sp.isprime(an) else "nie"})
        if an < 10 ** 12:
            divs = sp.divisors(an)
            if len(divs) <= 60:
                pods.append({"title": f"Dzielniki ({len(divs)})", "latex": ",\\ ".join(map(str, divs))})
            else:
                pods.append({"title": "Liczba dzielników", "latex": str(len(divs))})
    pods.append({"title": "Zapis dwójkowy", "latex": f"{bin(n).replace('0b', '')}_{{2}}"})
    pods.append({"title": "Zapis szesnastkowy", "latex": f"\\mathtt{{{hex(n).replace('0x', '').upper()}}}_{{16}}"})
    r = roman(n)
    if r:
        pods.append({"title": "Zapis rzymski", "latex": f"\\mathrm{{{r}}}"})
    if 0 <= n <= 170:
        pods.append({"title": f"{n}!", "latex": L(sp.factorial(n))})
    return pods
