"""Obliczenia liczbowe krok po kroku (kolejność działań)."""
from __future__ import annotations

import sympy as sp

from .util import L, step, num_paren, CALC_TYPES


def is_canon(e) -> bool:
    if not isinstance(e, sp.Basic) or e.is_Atom:
        return True
    if isinstance(e, CALC_TYPES):
        return False
    if not all(is_canon(a) for a in e.args):
        return False
    try:
        return e.func(*e.args) == e
    except Exception:
        return True


def is_val(e) -> bool:
    """Wartość gotowa (albo ułamek 1/n jako mianownik)."""
    if is_canon(e):
        return True
    return e.is_Pow and e.exp == -1 and e.base.is_Integer


def rebuild(e, mapping):
    if e in mapping:
        return mapping[e]
    if not isinstance(e, sp.Basic) or e.is_Atom:
        return e
    args = [rebuild(a, mapping) for a in e.args]
    if all(a is b for a, b in zip(args, e.args)):
        return e
    try:
        return e.func(*args, evaluate=False)
    except TypeError:
        return e.func(*args)


def ready_nodes(e, out):
    if not isinstance(e, sp.Basic) or e.is_Atom or is_canon(e):
        return
    if e.is_Pow and e.exp == -1 and e.base.is_Integer:
        return
    if all(is_val(a) for a in e.args):
        out.append(e)
        return
    for a in e.args:
        ready_nodes(a, out)


def _root_parts(a: int, n: int):
    """a = k^n * m, zwraca (k, m) z największym k."""
    k, m = 1, a
    for p, mult in sp.factorint(a).items():
        q = mult // n
        k *= p ** q
        m //= p ** (q * n)
    return k, m


def eval_node(n):
    """Zwraca (wartość, rodzaj, podkroki)."""
    val = n.func(*n.args)
    subs = []
    kind = "calc"
    if n.is_Add:
        args = n.args
        kind = "sub" if any(a.could_extract_minus_sign() for a in args[1:]) else "add"
        rats = [a for a in args if a.is_Rational]
        if len(rats) == len(args) and any(not a.is_Integer for a in args):
            lcd = sp.ilcm(*[a.q for a in args])
            kind = "frac_add"
            parts = []
            for a in args:
                parts.append(r"\frac{%s}{%d}" % (L(a.p * (lcd // a.q)), lcd))
            joined = " + ".join(parts).replace("+ \\frac{-", "- \\frac{")
            subs.append(step(f"Sprowadź ułamki do wspólnego mianownika ${lcd}$", joined))
            numer = sum(a.p * (lcd // a.q) for a in args)
            subs.append(step("Dodaj liczniki", r"\frac{%s}{%d}" % (numer, lcd)))
            if sp.Rational(numer, lcd).q != lcd:
                subs.append(step(f"Skróć ułamek przez ${sp.gcd(numer, lcd)}$", val))
    elif n.is_Mul:
        args = n.args
        if len(args) == 2 and args[0] == -1 and args[1].is_number:
            kind = "silent"
        elif len(args) == 2 and args[0].is_Integer and args[1].is_Pow and args[1].exp == -1 and args[1].base.is_Integer:
            a, b = int(args[0]), int(args[1].base)
            if b == 0:
                kind = "div0"
            else:
                g = sp.igcd(a, b)
                kind = "reduce" if g > 1 and b != 1 and abs(b) != g else "divide"
                if kind == "reduce":
                    subs.append(step(f"Podziel licznik i mianownik przez NWD$({abs(a)}, {abs(b)}) = {g}$",
                                     r"\frac{%d : %d}{%d : %d}" % (a, g, b, g)))
        elif any(a.is_Pow and a.exp == -1 for a in args):
            kind = "divide"
        else:
            kind = "mul"
            rats = [a for a in args if a.is_Rational and not a.is_Integer]
            if rats and all(a.is_Rational for a in args):
                nums = sp.Mul(*[a.p for a in args])
                dens = sp.Mul(*[a.q for a in args])
                subs.append(step("Pomnóż liczniki przez liczniki i mianowniki przez mianowniki",
                                 r"\frac{%s}{%s}" % (r" \cdot ".join(num_paren(a.p) for a in args),
                                                     r" \cdot ".join(str(a.q) for a in args))))
                subs.append(step("Oblicz", r"\frac{%s}{%s}" % (nums, dens)))
    elif n.is_Pow:
        b, e = n.args
        if e == -1:
            kind = "recip"
            if b.is_Rational:
                subs.append(step("Dzielenie przez ułamek to mnożenie przez jego odwrotność", val))
            if b == 0:
                kind = "div0"
        elif e.is_Rational and not e.is_Integer and e.p == 1:
            kind = "root"
            if b.is_Integer and b > 0:
                k, m = _root_parts(int(b), int(e.q))
                root = (lambda x: r"\sqrt{%s}" % x) if e.q == 2 else (lambda x: r"\sqrt[%d]{%s}" % (e.q, x))
                if k > 1 and m > 1:
                    subs.append(step(f"Rozłóż liczbę pod pierwiastkiem tak, by wyłączyć potęgę ${e.q}$. stopnia",
                                     root(r"%d^{%d} \cdot %d" % (k, e.q, m))))
                    subs.append(step("Wyłącz czynnik przed pierwiastek", val))
                elif k > 1:
                    subs.append(step(f"Zauważ, że ${b} = {k}^{{{e.q}}}$", root(r"%d^{%d}" % (k, e.q)) + f" = {k}"))
        elif e.is_Integer and e < 0:
            kind = "negpow"
            subs.append(step("Potęga o wykładniku ujemnym to odwrotność potęgi",
                             r"\frac{1}{%s^{%s}}" % (num_paren(b), L(-e))))
        elif e.is_Integer and 1 < e <= 5 and b.is_Rational:
            kind = "pow"
            subs.append(step("Pomnóż podstawę przez siebie", r" \cdot ".join([num_paren(b)] * int(e))))
        else:
            kind = "pow"
    elif isinstance(n, sp.factorial):
        kind = "fact"
        k = n.args[0]
        if k.is_Integer and 1 < k <= 12:
            subs.append(step("Silnia to iloczyn kolejnych liczb naturalnych",
                             r" \cdot ".join(str(i) for i in range(1, int(k) + 1))))
    elif isinstance(n, sp.Abs):
        kind = "abs"
    elif isinstance(n, sp.Function):
        kind = "func"
    return val, kind, subs


TEXTS = {
    "add": "Dodaj liczby",
    "sub": "Oblicz",
    "frac_add": "Dodaj ułamki",
    "mul": "Pomnóż",
    "divide": "Podziel",
    "reduce": "Skróć ułamek",
    "recip": "Zamień dzielenie na mnożenie przez odwrotność",
    "root": "Oblicz pierwiastek",
    "negpow": "Oblicz potęgę o wykładniku ujemnym",
    "pow": "Oblicz potęgę",
    "fact": "Oblicz silnię",
    "abs": "Oblicz wartość bezwzględną",
    "func": "Oblicz wartość funkcji",
    "calc": "Oblicz",
}


def eval_steps(expr, max_steps: int = 60):
    steps = []
    cur = expr
    for _ in range(max_steps):
        if is_canon(cur):
            break
        nodes = []
        ready_nodes(cur, nodes)
        if not nodes:
            cur = cur.func(*cur.args) if isinstance(cur, sp.Basic) else cur
            break
        mapping, kinds, subs = {}, [], []
        for n in nodes:
            if n in mapping:
                continue
            v, k, s = eval_node(n)
            if k == "div0":
                return sp.zoo, steps + [step("Dzielenie przez zero jest niewykonalne — wyrażenie jest nieokreślone")]
            mapping[n] = v
            kinds.append(k)
            if s:
                if len(nodes) > 1:
                    subs.append(step(f"${L(n, True)} = {L(v)}$", None, s))
                else:
                    subs.extend(s)
        new = rebuild(cur, mapping)
        real = [k for k in kinds if k != "silent"]
        if not real:
            cur = new
            if steps:
                steps[-1]["latex"] = L(cur, True)
            continue
        if len(set(real)) == 1:
            text = TEXTS.get(real[0], "Oblicz")
        else:
            text = "Wykonaj działania zgodnie z kolejnością działań"
        if len(nodes) > 1 and not subs:
            subs = [step(f"${L(n, True)} = {L(mapping[n])}$") for n in nodes if n in mapping and
                    kinds[list(mapping).index(n)] != "silent"]
            if len(subs) < 2:
                subs = []
        steps.append(step(text, L(new, True), subs))
        cur = new
    cur = sp.sympify(cur)
    # ładniejsza postać
    try:
        if cur.is_number and cur.has(sp.Pow) and not cur.is_Rational:
            r = sp.radsimp(cur)
            if r != cur and sp.count_ops(r) <= sp.count_ops(cur) + 2:
                steps.append(step("Usuń niewymierność z mianownika", r))
                cur = r
    except Exception:
        pass
    return cur, steps
