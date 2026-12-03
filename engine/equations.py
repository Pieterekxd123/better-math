"""Równania i nierówności jednej zmiennej — rozwiązania krok po kroku."""
from __future__ import annotations

from dataclasses import dataclass, field

import sympy as sp

from .util import (L, step, eq_latex, num_paren, evaluate, sorted_solutions, interval_latex,
                   is_real_value, approx_latex)

K = sp.Symbol("k", integer=True)
FLIP = {"<": ">", ">": "<", "<=": ">=", ">=": "<=", "=": "=", "!=": "!="}
OPS = {"<": "<", ">": ">", "<=": r"\le", ">=": r"\ge", "=": "=", "!=": r"\ne"}


@dataclass
class Sol:
    solutions: list = field(default_factory=list)   # rozwiązania rzeczywiste
    steps: list = field(default_factory=list)
    kind: str = "finite"          # finite | all | none | general | numeric | set
    families: list = field(default_factory=list)  # rozwiązania ogólne (z k)
    complex: list = field(default_factory=list)
    set: object = None            # dla nierówności / zbiorów
    note: str = ""
    domain_note: str = ""


def rel(op, a, b):
    cls = {"=": sp.Eq, "<": sp.StrictLessThan, ">": sp.StrictGreaterThan, "<=": sp.LessThan,
           ">=": sp.GreaterThan, "!=": sp.Ne}[op]
    return cls(a, b, evaluate=False)


def _add(terms):
    terms = [t for t in terms if t != 0]
    if not terms:
        return sp.Integer(0)
    if len(terms) == 1:
        return terms[0]
    return sp.Add(*terms, evaluate=False)


def _num(v):
    try:
        return float(sp.N(v))
    except Exception:
        return None


def check_solution(lhs, rhs, x, v) -> bool:
    try:
        d = sp.N((lhs - rhs).subs(x, v), 30)
        if d.has(sp.zoo, sp.nan, sp.oo, -sp.oo):
            return False
        c = complex(d)
        scale = 1 + abs(complex(sp.N(lhs.subs(x, v)))) if lhs.subs(x, v).is_finite is not False else 1
        return abs(c) < 1e-7 * scale
    except Exception:
        return True


def _defined(expr, x, v) -> bool:
    try:
        r = expr.subs(x, v)
        if r.has(sp.zoo, sp.nan):
            return False
        c = complex(sp.N(r))
        return abs(c.imag) < 1e-9
    except Exception:
        return True


# ============================================================ liniowe

def linear_steps(lhs, rhs, x, op="="):
    """Zwraca (rozwiązanie|None, op, kroki, status) status: ok/all/none."""
    steps = []
    lhs, rhs = evaluate(lhs), evaluate(rhs)
    terms = list(sp.Add.make_args(sp.expand(lhs))) + list(sp.Add.make_args(sp.expand(rhs)))
    dens = [sp.fraction(sp.together(t))[1] for t in terms]
    if all(d.is_Integer for d in dens):
        lcd = sp.ilcm(*[int(d) for d in dens]) if dens else 1
        if lcd > 1:
            nl, nr = sp.expand(lhs * lcd), sp.expand(rhs * lcd)
            steps.append(step(f"Pomnóż obie strony przez ${lcd}$, aby pozbyć się ułamków",
                              eq_latex(nl, nr, op, raw=False),
                              [step("Mnożymy każdy wyraz po obu stronach",
                                    f"{lcd} \\cdot \\left({L(lhs)}\\right) {OPS[op]} {lcd} \\cdot \\left({L(rhs)}\\right)")]))
            lhs, rhs = nl, nr
    el, er = sp.expand(lhs), sp.expand(rhs)
    if el != lhs or er != rhs:
        steps.append(step("Rozwiń nawiasy", eq_latex(el, er, op, raw=False)))
        lhs, rhs = el, er

    Lx = [t for t in sp.Add.make_args(lhs) if t.has(x)]
    Lc = [t for t in sp.Add.make_args(lhs) if not t.has(x) and t != 0]
    Rx = [t for t in sp.Add.make_args(rhs) if t.has(x)]
    Rc = [t for t in sp.Add.make_args(rhs) if not t.has(x) and t != 0]
    new_l = Lx + [-t for t in Rx]
    new_r = Rc + [-t for t in Lc]
    if Rx or Lc:
        txt = "Przenieś wyrazy z niewiadomą na lewą stronę, a liczby na prawą (zmieniając znak)"
        steps.append(step(txt, f"{L(_add(new_l), True)} {OPS[op]} {L(_add(new_r), True)}"))
    a = sp.simplify(sp.expand(sum(new_l, sp.Integer(0))).coeff(x, 1))
    b = sp.simplify(sum(new_r, sp.Integer(0)))
    if len(new_l) > 1 or len(new_r) > 1:
        steps.append(step("Zredukuj wyrazy podobne", f"{L(sp.Mul(a, x) if a != 0 else 0)} {OPS[op]} {L(b)}"))
    if a == 0:
        truth = sp.sympify(rel(op, 0, b).doit()) if op != "=" else sp.Eq(0, b)
        if truth == sp.true:
            steps.append(step("Otrzymano zdanie prawdziwe — równanie spełnia każda liczba rzeczywista"))
            return None, op, steps, "all"
        steps.append(step("Otrzymano zdanie fałszywe — brak rozwiązań"))
        return None, op, steps, "none"
    sol = sp.simplify(b / a)
    new_op = op
    if a != 1:
        if a == -1 and op == "=":
            steps.append(step("Pomnóż obie strony przez $-1$", eq_latex(x, sol, op, raw=False)))
            return sol, op, steps, "ok"
        sub = [step("Dzielimy obie strony przez współczynnik przy niewiadomej",
                    f"\\frac{{{L(a * x)}}}{{{L(a)}}} {OPS[op]} \\frac{{{L(b)}}}{{{L(a)}}}")]
        text = f"Podziel obie strony przez ${L(a)}$"
        if op not in ("=", "!="):
            if a.is_number and a < 0:
                new_op = FLIP[op]
                text += " — dzielimy przez liczbę ujemną, więc zmieniamy zwrot nierówności"
            elif not a.is_number:
                text += f" (zakładając ${L(a)} > 0$)"
        elif not a.is_number:
            text += f" (zakładając ${L(a)} \\neq 0$)"
        steps.append(step(text, f"{L(x)} {OPS[new_op]} {L(sol)}", sub))
    return sol, new_op, steps, "ok"


# ============================================================ kwadratowe

def quadratic_steps(lhs, rhs, x):
    sol = Sol()
    steps = sol.steps
    f = sp.expand(lhs - rhs)
    if rhs != 0 or sp.expand(lhs) != lhs:
        if rhs != 0:
            steps.append(step("Przenieś wszystkie wyrazy na lewą stronę",
                              f"{L(_add(list(sp.Add.make_args(lhs)) + [-t for t in sp.Add.make_args(rhs)]), True)} = 0"))
        steps.append(step("Uporządkuj do postaci ogólnej $ax^2 + bx + c = 0$", f"{L(f)} = 0"))
    a, b, c = sp.Poly(f, x).all_coeffs()
    numeric = all(v.is_number for v in (a, b, c))
    if c == 0:
        inner = sp.expand(f / x)
        steps.append(step("Wyłącz $x$ przed nawias", f"{L(x)}\\left({L(inner)}\\right) = 0"))
        steps.append(step("Iloczyn jest równy zero, gdy którykolwiek czynnik jest równy zero",
                          f"{L(x)} = 0 \\quad \\lor \\quad {L(inner)} = 0"))
        s2, _, st, status = linear_steps(inner, sp.Integer(0), x)
        steps.append(step(f"Rozwiąż ${L(inner)} = 0$", f"{L(x)} = {L(s2)}", st))
        sol.solutions = [sp.Integer(0), s2]
        return sol
    if b == 0 and numeric:
        v = sp.simplify(-c / a)
        steps.append(step("Przenieś wyraz wolny na prawą stronę i podziel przez $a$", f"{L(x)}^2 = {L(v)}"))
        if v < 0:
            steps.append(step("Kwadrat liczby rzeczywistej nie może być ujemny — brak rozwiązań rzeczywistych"))
            sol.kind = "none"
            sol.complex = [sp.I * sp.sqrt(-v), -sp.I * sp.sqrt(-v)]
            return sol
        r = sp.radsimp(sp.sqrt(v))
        steps.append(step("Wyciągnij pierwiastek z obu stron (pamiętaj o $\\pm$)", f"{L(x)} = \\pm {L(r)}"))
        sol.solutions = [-r, r]
        return sol
    steps.append(step("Odczytaj współczynniki", f"a = {L(a)},\\quad b = {L(b)},\\quad c = {L(c)}"))
    delta = sp.expand(b ** 2 - 4 * a * c)
    steps.append(step("Oblicz wyróżnik $\\Delta = b^2 - 4ac$",
                      f"\\Delta = {num_paren(b)}^2 - 4 \\cdot {num_paren(a)} \\cdot {num_paren(c)} = {L(delta)}"))
    if numeric and delta < 0:
        steps.append(step("$\\Delta < 0$ — równanie nie ma rozwiązań rzeczywistych"))
        sol.kind = "none"
        sd = sp.sqrt(-delta)
        sol.complex = [sp.simplify((-b - sp.I * sd) / (2 * a)), sp.simplify((-b + sp.I * sd) / (2 * a))]
        steps.append(step("Rozwiązania zespolone", f"x = \\frac{{-b \\pm i\\sqrt{{-\\Delta}}}}{{2a}} = {L(sol.complex[0])},\\ {L(sol.complex[1])}"))
        return sol
    if numeric and delta == 0:
        x0 = sp.simplify(-b / (2 * a))
        steps.append(step("$\\Delta = 0$ — równanie ma jedno rozwiązanie (podwójne)",
                          f"x_0 = \\frac{{-b}}{{2a}} = \\frac{{{L(-b)}}}{{2 \\cdot {num_paren(a)}}} = {L(x0)}"))
        sol.solutions = [x0]
        return sol
    sd = sp.sqrt(delta)
    if numeric:
        sds = sp.radsimp(sd)
        steps.append(step("$\\Delta > 0$ — równanie ma dwa rozwiązania. Oblicz $\\sqrt{\\Delta}$",
                          f"\\sqrt{{\\Delta}} = \\sqrt{{{L(delta)}}} = {L(sds)}"))
    else:
        sds = sd
    x1 = sp.radsimp(sp.simplify((-b - sds) / (2 * a)))
    x2 = sp.radsimp(sp.simplify((-b + sds) / (2 * a)))
    if numeric and x1.has(sp.sqrt(delta).func) and not x1.is_Rational:
        x1, x2 = sp.together(x1), sp.together(x2)
    steps.append(step("Oblicz $x_1$",
                      f"x_1 = \\frac{{-b - \\sqrt{{\\Delta}}}}{{2a}} = \\frac{{{L(-b)} - {L(sds)}}}{{2 \\cdot {num_paren(a)}}} = {L(x1)}"))
    steps.append(step("Oblicz $x_2$",
                      f"x_2 = \\frac{{-b + \\sqrt{{\\Delta}}}}{{2a}} = \\frac{{{L(-b)} + {L(sds)}}}{{2 \\cdot {num_paren(a)}}} = {L(x2)}"))
    sol.solutions = [x1, x2]
    return sol


# ============================================================ wielomiany st. >= 3

def poly_steps(lhs, rhs, x, depth):
    sol = Sol()
    steps = sol.steps
    f = sp.expand(lhs - rhs)
    if rhs != 0:
        steps.append(step("Przenieś wszystkie wyrazy na lewą stronę i uporządkuj", f"{L(f)} = 0"))
    poly = sp.Poly(f, x)
    # dwukwadratowe
    if poly.degree() == 4 and all(m[0] % 2 == 0 for m in poly.monoms()):
        t = sp.Symbol("t")
        g = f.subs(x ** 4, t ** 2).subs(x ** 2, t)
        steps.append(step("Równanie dwukwadratowe — podstaw $t = x^2$, $t \\ge 0$", f"{L(g)} = 0"))
        sub = solve_eq(g, sp.Integer(0), t, depth + 1)
        steps.append(step("Rozwiąż równanie kwadratowe względem $t$", f"t \\in \\{{{L(sub.solutions)}\\}}" if sub.solutions else None, sub.steps))
        res = []
        back = []
        for tv in sub.solutions:
            if is_real_value(tv) and sp.N(tv) >= 0:
                r = sp.radsimp(sp.sqrt(tv))
                res += [-r, r] if r != 0 else [r]
                back.append(step(f"$x^2 = {L(tv)}$", f"x = \\pm {L(r)}" if r != 0 else "x = 0"))
            else:
                back.append(step(f"$x^2 = {L(tv)}$ — sprzeczne, bo $x^2 \\ge 0$"))
        steps.append(step("Wróć do zmiennej $x$", None, back))
        sol.solutions = res
        if not res:
            sol.kind = "none"
        return sol
    from .algebra import factor_steps
    fac, fsteps = factor_steps(f)
    fe = sp.factor(f)
    factors = [a for a in sp.Mul.make_args(fe) if a.has(x)]
    bases = []
    for fc in factors:
        b = fc.base if fc.is_Pow and fc.exp.is_Integer else fc
        if b not in bases:
            bases.append(b)
    if len(bases) > 1 or (len(bases) == 1 and sp.Poly(bases[0], x).degree() < poly.degree()):
        steps.append(step("Rozłóż lewą stronę na czynniki", f"{L(fe)} = 0", fsteps))
        steps.append(step("Iloczyn jest równy zero, gdy któryś z czynników jest równy zero",
                          " \\quad \\lor \\quad ".join(f"{L(b)} = 0" for b in bases)))
        res = []
        for b in bases:
            sub = solve_eq(b, sp.Integer(0), x, depth + 1)
            txt = f"Rozwiąż ${L(b)} = 0$"
            if sub.kind == "none":
                steps.append(step(txt + " — brak rozwiązań rzeczywistych", None, sub.steps))
                sol.complex += sub.complex
            else:
                steps.append(step(txt, ", ".join(f"x = {L(v)}" for v in sub.solutions) or None, sub.steps))
                res += sub.solutions
                sol.complex += sub.complex
        sol.solutions = res
        if not res:
            sol.kind = "none"
        return sol
    # brak rozkładu — pierwiastki dokładne lub numeryczne
    try:
        exact = [r for r in sp.roots(poly, cubics=True, quartics=False)]
    except Exception:
        exact = []
    exact_real = [r for r in exact if is_real_value(r)]
    if exact and len(exact) == poly.degree() and all(sp.count_ops(r) < 40 for r in exact_real):
        steps.append(step("Wielomian nie rozkłada się nad liczbami wymiernymi — użyj wzorów Cardana/metod dokładnych"))
        sol.solutions = [sp.simplify(r) for r in exact_real]
        sol.complex = [r for r in exact if not is_real_value(r)]
        return sol
    nr = [r for r in sp.Poly(f, x).nroots(n=12)]
    real = [sp.Float(sp.re(r), 10) for r in nr if abs(sp.im(r)) < 1e-10]
    steps.append(step("Wielomian nie ma pierwiastków wymiernych — wyznacz pierwiastki numerycznie"))
    sol.solutions = real
    sol.complex = [r for r in nr if abs(sp.im(r)) >= 1e-10]
    sol.kind = "numeric" if real else "none"
    return sol


# ============================================================ wymierne

def _denominators(expr, x):
    dens = set()
    for t in sp.preorder_traversal(expr):
        if t.is_Pow and t.exp.is_negative and t.base.has(x):
            dens.add(t.base)
    return dens


def rational_steps(lhs, rhs, x, depth):
    sol = Sol()
    steps = sol.steps
    dens = _denominators(lhs, x) | _denominators(rhs, x)
    excluded = set()
    sub = []
    for d in dens:
        try:
            for r in sp.solve(sp.Eq(d, 0), x):
                if is_real_value(r):
                    excluded.add(sp.simplify(r))
            sub.append(step(f"${L(d)} \\neq 0$"))
        except Exception:
            pass
    excluded = sorted_solutions(list(excluded))
    if excluded:
        dom = r"\mathbb{R} \setminus \left\{" + ", ".join(L(v) for v in excluded) + r"\right\}"
        steps.append(step("Wyznacz dziedzinę — mianowniki muszą być różne od zera", f"D = {dom}", sub))
        sol.domain_note = dom
    lt, rt = sp.together(lhs), sp.together(rhs)
    nl, dl = sp.fraction(lt)
    nr, dr = sp.fraction(rt)
    if (len(sp.Add.make_args(lhs)) == 1 and len(sp.Add.make_args(rhs)) == 1 and dl.has(x) and dr != 1) or \
            (len(sp.Add.make_args(lhs)) == 1 and len(sp.Add.make_args(rhs)) == 1 and dr.has(x) and dl != 1):
        new_l, new_r = sp.expand(nl * dr), sp.expand(nr * dl)
        steps.append(step("Pomnóż „na krzyż” (proporcja)",
                          f"{L(sp.Mul(nl, dr, evaluate=False), True)} = {L(sp.Mul(nr, dl, evaluate=False), True)}"))
    else:
        m = sp.lcm(dl, dr)
        m = sp.factor(m)
        new_l = sp.expand(sp.cancel(lhs * m))
        new_r = sp.expand(sp.cancel(rhs * m))
        steps.append(step(f"Pomnóż obie strony przez wspólny mianownik ${L(m)}$", f"{L(new_l)} = {L(new_r)}"))
    s = solve_eq(new_l, new_r, x, depth + 1)
    steps.append(step("Rozwiąż otrzymane równanie",
                      ", ".join(f"x = {L(v)}" for v in s.solutions) if s.solutions else None, s.steps))
    good, bad = [], []
    for v in s.solutions:
        if any(sp.simplify(v - e) == 0 for e in excluded) or not _defined(lhs - rhs, x, v):
            bad.append(v)
        else:
            good.append(v)
    if bad:
        steps.append(step("Sprawdź dziedzinę — odrzuć rozwiązania spoza dziedziny",
                          ", ".join(f"x = {L(v)} \\notin D" for v in bad)))
    sol.solutions = good
    sol.complex = s.complex
    sol.kind = s.kind if s.kind in ("all",) else ("finite" if good else "none")
    if s.kind == "all":
        sol.kind = "set"
        sol.set = sp.Complement(sp.S.Reals, sp.FiniteSet(*excluded))
    return sol


# ============================================================ wartość bezwzględna

def abs_steps(lhs, rhs, x, depth):
    f = lhs - rhs
    abss = []
    for a in sp.preorder_traversal(f):
        if isinstance(a, sp.Abs) and a.has(x) and a not in abss:
            abss.append(a)
    if len(abss) != 1:
        return None
    A = abss[0].args[0]
    sol = Sol()
    steps = sol.steps
    # |A| = c, c < 0
    if lhs == abss[0] and not rhs.has(x) and rhs.is_number and rhs < 0:
        steps.append(step("Wartość bezwzględna nie może być liczbą ujemną — brak rozwiązań"))
        sol.kind = "none"
        return sol
    steps.append(step("Z definicji wartości bezwzględnej rozważ dwa przypadki",
                      f"|{L(A)}| = \\begin{{cases}} {L(A)}, & {L(A)} \\ge 0 \\\\ {L(-A)}, & {L(A)} < 0 \\end{{cases}}"))
    res = []
    for idx, (repl, cond) in enumerate(((A, ">="), (-A, "<")), 1):
        l2, r2 = lhs.subs(abss[0], repl), rhs.subs(abss[0], repl)
        sub = solve_eq(l2, r2, x, depth + 1)
        if sub.kind not in ("finite", "none", "numeric"):
            return None
        good, bad = [], []
        for v in sub.solutions:
            try:
                val = sp.N(A.subs(x, v))
                ok = bool(val >= 0) if cond == ">=" else bool(val < 0)
            except TypeError:
                ok = True
            (good if ok else bad).append(v)
        chk = []
        for v in good:
            chk.append(step(f"$x = {L(v)}$ spełnia warunek ${L(A)} {OPS[cond]} 0$"))
        for v in bad:
            chk.append(step(f"$x = {L(v)}$ nie spełnia warunku ${L(A)} {OPS[cond]} 0$ — odrzucamy"))
        steps.append(step(f"Przypadek {idx}: ${L(A)} {OPS[cond]} 0$", f"{L(l2)} = {L(r2)}", sub.steps + chk))
        res += good
    sol.solutions = res
    if not res:
        sol.kind = "none"
    return sol


# ============================================================ pierwiastki

def _radicals(expr, x):
    return [p for p in sp.preorder_traversal(expr)
            if p.is_Pow and p.exp.is_Rational and not p.exp.is_Integer and p.base.has(x)]


def radical_steps(lhs, rhs, x, depth):
    if depth > 4:
        return None
    sol = Sol()
    steps = sol.steps
    terms = list(sp.Add.make_args(lhs)) + [-t for t in sp.Add.make_args(rhs)]
    rad = [t for t in terms if _radicals(t, x)]
    other = [t for t in terms if not _radicals(t, x)]
    if not rad or len(rad) > 2:
        return None
    R = rad[0]
    O = sp.expand(-sum(other, sp.Integer(0)) - sum(rad[1:], sp.Integer(0)))
    radp = _radicals(R, x)[0]
    n = int(radp.exp.q)
    if n % 2 == 0:
        steps.append(step("Założenie: wyrażenie pod pierwiastkiem parzystego stopnia jest nieujemne",
                          f"{L(radp.base)} \\ge 0"))
    if not (sp.expand(R - lhs) == 0 and sp.expand(O - rhs) == 0):
        steps.append(step("Pozostaw pierwiastek po jednej stronie równania", f"{L(R)} = {L(O)}"))
    l2 = sp.expand(R ** n)
    r2 = sp.expand(O ** n)
    txt = "Podnieś obie strony do kwadratu" if n == 2 else f"Podnieś obie strony do potęgi ${n}$"
    steps.append(step(txt, f"{L(l2)} = {L(r2)}"))
    sub = solve_eq(l2, r2, x, depth + 1)
    steps.append(step("Rozwiąż otrzymane równanie",
                      ", ".join(f"x = {L(v)}" for v in sub.solutions) if sub.solutions else None, sub.steps))
    good, chk = [], []
    for v in sub.solutions:
        if check_solution(lhs, rhs, x, v) and _defined(lhs, x, v) and _defined(rhs, x, v):
            good.append(v)
            chk.append(step(f"$x = {L(v)}$: lewa strona $= {L(sp.nsimplify(sp.simplify(lhs.subs(x, v))))}$, "
                            f"prawa strona $= {L(sp.simplify(rhs.subs(x, v)))}$ ✓"))
        else:
            chk.append(step(f"$x = {L(v)}$ nie spełnia równania wyjściowego — odrzucamy (rozwiązanie obce)"))
    if sub.solutions:
        steps.append(step("Sprawdź rozwiązania w równaniu wyjściowym (podnoszenie do potęgi może dodać obce rozwiązania)",
                          None, chk))
    sol.solutions = good
    sol.kind = "finite" if good else "none"
    return sol


# ============================================================ wykładnicze

def _be(p):
    if isinstance(p, sp.exp):
        return sp.E, p.args[0]
    if p.is_Pow:
        return p.base, p.exp
    return None


def _is_expterm(p, x):
    be = _be(p)
    return be is not None and be[1].has(x) and not be[0].has(x)


def _single_exp(side, x):
    """side = c * a^u ? zwraca (c, a, u)."""
    c, rest = side.as_independent(x, as_Add=False)
    if _is_expterm(rest, x):
        a, u = _be(rest)
        return c, a, u
    return None


def _common_base(a, b):
    def pp(v):
        if v == sp.E:
            return sp.E, sp.Integer(1)
        if v.is_Integer and v > 1:
            r = sp.perfect_power(int(v))
            return (sp.Integer(r[0]), sp.Integer(r[1])) if r else (v, sp.Integer(1))
        if v.is_Rational and v.p == 1 and v.q > 1:
            g, m = pp(sp.Integer(v.q))
            return g, -m
        return v, sp.Integer(1)
    ga, ma = pp(a)
    gb, mb = pp(b)
    if ga == gb:
        return ga, ma, mb
    return None


def exp_steps(lhs, rhs, x, depth):
    sol = Sol()
    steps = sol.steps
    for p in sp.preorder_traversal(lhs - rhs):
        if p.is_Pow and p.base.has(x) and p.exp.has(x):
            return None
    # A: c a^u = k
    for L1, R1, swap in ((lhs, rhs, False), (rhs, lhs, True)):
        se = _single_exp(L1, x)
        if se and not R1.has(x):
            c, a, u = se
            k = R1
            if c != 1:
                k = sp.simplify(R1 / c)
                steps.append(step(f"Podziel obie strony przez ${L(c)}$", f"{L(a ** u if a != sp.E else sp.exp(u))} = {L(k)}"))
            if k.is_number and (k <= 0):
                steps.append(step("Potęga o dodatniej podstawie jest zawsze dodatnia — brak rozwiązań"))
                sol.kind = "none"
                return sol
            t = sp.nsimplify(sp.simplify(sp.log(k) / sp.log(a))) if a != sp.E else sp.simplify(sp.log(k))
            if t.is_Rational:
                steps.append(step(f"Zapisz prawą stronę jako potęgę liczby ${L(a)}$",
                                  f"{L(sp.Pow(a, u, evaluate=False))} = {L(sp.Pow(a, t, evaluate=False))}"))
                steps.append(step("Porównaj wykładniki (funkcja wykładnicza jest różnowartościowa)", f"{L(u)} = {L(t)}"))
            else:
                t = sp.log(k) if a == sp.E else sp.Mul(sp.log(k), sp.Pow(sp.log(a), -1), evaluate=False)
                steps.append(step("Zlogarytmuj obie strony" + (" (logarytm naturalny)" if a == sp.E else
                                                                  f" — logarytm o podstawie ${L(a)}$"),
                                  f"{L(u)} = {L(t)}"))
                t = evaluate(t)
            if sp.Poly(u, x).degree() <= 2 if u.is_polynomial(x) else False:
                sub = solve_eq(u, t, x, depth + 1)
                if sub.steps:
                    steps.append(step("Rozwiąż równanie względem $x$",
                                      ", ".join(f"x = {L(v)}" for v in sub.solutions) or None, sub.steps))
                sol.solutions = sub.solutions
                sol.kind = sub.kind
                return sol
            return None
    # B: c1 a^u = c2 b^w
    s1, s2 = _single_exp(lhs, x), _single_exp(rhs, x)
    if s1 and s2 and s1[0] == s2[0]:
        _, a, u = s1
        _, b, w = s2
        cb = _common_base(a, b)
        if cb:
            g, ma, mb = cb
            nu, nw = sp.expand(ma * u), sp.expand(mb * w)
            steps.append(step(f"Zapisz obie strony jako potęgi o podstawie ${L(g)}$",
                              f"{L(sp.Pow(g, nu, evaluate=False))} = {L(sp.Pow(g, nw, evaluate=False))}"))
            steps.append(step("Porównaj wykładniki", f"{L(nu)} = {L(nw)}"))
            sub = solve_eq(nu, nw, x, depth + 1)
        else:
            lu = sp.expand(u * sp.log(a))
            lw = sp.expand(w * sp.log(b))
            steps.append(step("Zlogarytmuj obie strony (logarytm naturalny)",
                              f"{L(u)} \\ln {L(a)} = {L(w)} \\ln {L(b)}"))
            sub = solve_eq(lu, lw, x, depth + 1)
        if sub.steps:
            steps.append(step("Rozwiąż otrzymane równanie", ", ".join(f"x = {L(v)}" for v in sub.solutions) or None,
                              sub.steps))
        sol.solutions = [sp.simplify(v) for v in sub.solutions]
        sol.kind = sub.kind
        return sol
    # C: podstawienie t = g^x
    f = sp.expand(lhs - rhs)
    terms = [p for p in sp.preorder_traversal(f) if _is_expterm(p, x)]
    if not terms:
        return None
    bases = []
    for p in terms:
        a, u = _be(p)
        bases.append(a)
    g = None
    for a in bases:
        cand = _common_base(a, bases[0])
        if not cand:
            return None
        g = cand[0]
    t = sp.Symbol("t", positive=True)
    gx = sp.exp(x) if g == sp.E else g ** x
    repl = {}
    for p in terms:
        a, u = _be(p)
        cb = _common_base(a, g)
        m = cb[1] if cb else 1
        if not u.is_polynomial(x) or sp.Poly(u, x).degree() != 1:
            return None
        pc, qc = sp.Poly(u, x).all_coeffs()
        power_ = m * pc
        if not power_.is_Integer:
            return None
        repl[p] = sp.Pow(g, m * qc) * t ** power_
    g2 = sp.expand(f.xreplace(repl))
    if g2.has(x) or not g2.is_polynomial(t) and not sp.together(g2).is_rational_function(t):
        return None
    g2 = sp.expand(sp.cancel(sp.together(g2)) * (t ** max(0, -min([m[0] for m in sp.Poly(sp.fraction(sp.together(g2))[0], t).monoms()] or [0]))))
    num_, den_ = sp.fraction(sp.together(g2))
    g2 = sp.expand(num_)
    steps.append(step(f"Podstaw $t = {L(gx)}$, gdzie $t > 0$", f"{L(g2)} = 0"))
    ts = sp.Symbol("t")
    sub = solve_eq(g2.subs(t, ts), sp.Integer(0), ts, depth + 1)
    steps.append(step("Rozwiąż równanie względem $t$", ", ".join(f"t = {L(v)}" for v in sub.solutions) or None, sub.steps))
    res = []
    back = []
    for tv in sub.solutions:
        if is_real_value(tv) and sp.N(tv) > 0:
            xs = sp.simplify(sp.log(tv) / sp.log(g)) if g != sp.E else sp.log(tv)
            xs = sp.nsimplify(xs) if sp.nsimplify(xs).is_Rational else xs
            res.append(xs)
            back.append(step(f"${L(gx)} = {L(tv)}$", f"x = {L(xs)}"))
        else:
            back.append(step(f"$t = {L(tv)}$ odrzucamy, bo $t > 0$"))
    steps.append(step("Wróć do zmiennej $x$", None, back))
    sol.solutions = res
    sol.kind = "finite" if res else "none"
    return sol


# ============================================================ logarytmiczne

def _log_terms(expr, x):
    return [p for p in sp.preorder_traversal(expr) if isinstance(p, sp.log) and p.has(x)]


def log_steps(lhs, rhs, x, depth):
    sol = Sol()
    steps = sol.steps
    f = sp.expand(lhs - rhs)
    logs = _log_terms(f, x)
    if not logs:
        return None
    args = []
    for lg in logs:
        if lg.args[0] not in args:
            args.append(lg.args[0])
    conds = [step(f"${L(a)} > 0$") for a in args]
    try:
        dom = sp.S.Reals
        for a in args:
            dom = dom.intersect(sp.solveset(a > 0, x, sp.S.Reals))
        steps.append(step("Wyznacz dziedzinę — liczba logarytmowana musi być dodatnia", f"D = {interval_latex(dom)}", conds))
    except Exception:
        dom = None
    # rozkład: f = sum k_i log(A_i) + C
    k_list, C = [], sp.Integer(0)
    for t in sp.Add.make_args(f):
        if t.has(x):
            k, rest = t.as_independent(x, as_Add=False)
            if not isinstance(rest, sp.log):
                return None
            k_list.append((k, rest.args[0]))
        else:
            C += t
    # wybór podstawy
    base = sp.E
    for k, _ in k_list:
        for lg in k.atoms(sp.log):
            if lg.args[0].is_number and lg.args[0] != sp.E:
                base = lg.args[0]
    ns = [sp.nsimplify(sp.simplify(k * sp.log(base))) for k, _ in k_list]
    if not all(n.is_Rational for n in ns):
        return None
    prod = sp.Mul(*[A ** n for n, (_, A) in zip(ns, k_list)])
    # sum n_i log_b(A_i) + C = 0  =>  log_b(prod) = -C
    cval = sp.simplify(-C)
    rhs_v = sp.simplify(sp.Pow(base, cval))
    rhs_v = sp.nsimplify(rhs_v) if sp.nsimplify(rhs_v).is_Rational else rhs_v
    blog = (lambda e: f"\\log_{{{L(base)}}}\\left({L(e)}\\right)") if base not in (sp.E, 10) else \
        ((lambda e: f"\\log\\left({L(e)}\\right)") if base == 10 else (lambda e: f"\\ln\\left({L(e)}\\right)"))
    if len(k_list) > 1 or ns[0] != 1:
        steps.append(step("Zastosuj własności logarytmów (suma → iloczyn, różnica → iloraz, współczynnik → potęga)",
                          f"{blog(prod)} = {L(cval)}"))
    else:
        steps.append(step("Pozostaw logarytm po jednej stronie", f"{blog(prod)} = {L(cval)}"))
    steps.append(step(f"Z definicji logarytmu: $\\log_a b = c \\iff a^c = b$",
                      f"{L(prod)} = {L(sp.Pow(base, cval, evaluate=False))} = {L(rhs_v)}"))
    nump, denp = sp.fraction(sp.together(prod))
    sub = solve_eq(prod, rhs_v, x, depth + 1)
    steps.append(step("Rozwiąż otrzymane równanie", ", ".join(f"x = {L(v)}" for v in sub.solutions) or None, sub.steps))
    good, bad = [], []
    for v in sub.solutions:
        ok = all(_num(a.subs(x, v)) is not None and _num(a.subs(x, v)) > 0 for a in args)
        (good if ok else bad).append(v)
    if bad:
        steps.append(step("Odrzuć rozwiązania spoza dziedziny", ", ".join(f"x = {L(v)} \\notin D" for v in bad)))
    sol.solutions = good
    sol.kind = "finite" if good else "none"
    return sol


# ============================================================ trygonometryczne

TRIG = (sp.sin, sp.cos, sp.tan, sp.cot)
TRIG_NAME = {sp.sin: "\\sin", sp.cos: "\\cos", sp.tan: "\\operatorname{tg}", sp.cot: "\\operatorname{ctg}"}


def _trig_atoms(expr, x):
    return [p for p in sp.preorder_traversal(expr) if isinstance(p, TRIG) and p.has(x)]


def basic_trig(func, u, c, x):
    """Rozwiązuje func(u) = c. Zwraca (rodziny, kroki) lub (None, kroki) gdy brak."""
    steps = []
    fam_u = []
    name = TRIG_NAME[func]
    if func in (sp.sin, sp.cos) and c.is_number and abs(sp.N(c)) > 1:
        steps.append(step(f"${name}$ przyjmuje wartości z przedziału $\\langle -1, 1\\rangle$ — brak rozwiązań"))
        return None, steps
    if func == sp.sin:
        if c == 0:
            fam_u = [K * sp.pi]
        elif c == 1:
            fam_u = [sp.pi / 2 + 2 * K * sp.pi]
        elif c == -1:
            fam_u = [-sp.pi / 2 + 2 * K * sp.pi]
        else:
            a = sp.asin(c)
            fam_u = [a + 2 * K * sp.pi, sp.pi - a + 2 * K * sp.pi]
        rule = "\\sin \\alpha = c \\iff \\alpha = \\arcsin c + 2k\\pi \\ \\lor\\ \\alpha = \\pi - \\arcsin c + 2k\\pi"
    elif func == sp.cos:
        if c == 0:
            fam_u = [sp.pi / 2 + K * sp.pi]
        elif c == 1:
            fam_u = [2 * K * sp.pi]
        elif c == -1:
            fam_u = [sp.pi + 2 * K * sp.pi]
        else:
            a = sp.acos(c)
            fam_u = [a + 2 * K * sp.pi, -a + 2 * K * sp.pi]
        rule = "\\cos \\alpha = c \\iff \\alpha = \\pm\\arccos c + 2k\\pi"
    elif func == sp.tan:
        fam_u = [sp.atan(c) + K * sp.pi]
        rule = "\\operatorname{tg} \\alpha = c \\iff \\alpha = \\operatorname{arctg} c + k\\pi"
    else:
        fam_u = [sp.acot(c) + K * sp.pi] if c != 0 else [sp.pi / 2 + K * sp.pi]
        rule = "\\operatorname{ctg} \\alpha = c \\iff \\alpha = \\operatorname{arcctg} c + k\\pi"
    steps.append(step("Zastosuj wzór na rozwiązania równania trygonometrycznego", rule))
    steps.append(step(f"Wyznacz kąty, dla których ${name}$ przyjmuje wartość ${L(c)}$",
                      " \\quad \\lor \\quad ".join(f"{L(u)} = {L(fu)}" for fu in fam_u)))
    fams = []
    if u != x:
        if not (u.is_polynomial(x) and sp.Poly(u, x).degree() == 1):
            return None, steps
        for fu in fam_u:
            xs = sp.expand(sp.solve(sp.Eq(u, fu), x)[0])
            fams.append(xs)
        steps.append(step("Wyznacz $x$", " \\quad \\lor \\quad ".join(f"x = {L(f)}" for f in fams)))
    else:
        fams = fam_u
    return fams, steps


def trig_steps(lhs, rhs, x, depth):
    sol = Sol()
    steps = sol.steps
    f = sp.expand(lhs - rhs)
    atoms = list(dict.fromkeys(_trig_atoms(f, x)))
    if not atoms:
        return None
    t = sp.Symbol("t")
    if len(atoms) == 2 and {type(a) for a in atoms} == {sp.sin, sp.cos} and atoms[0].args == atoms[1].args:
        s_, c_ = sorted(atoms, key=lambda a: 0 if isinstance(a, sp.sin) else 1)
        # sin^2 -> 1 - cos^2 lub odwrotnie
        for old, new, keep in ((s_ ** 2, 1 - c_ ** 2, c_), (c_ ** 2, 1 - s_ ** 2, s_)):
            g = sp.expand(f.subs(old, new))
            if len([a for a in _trig_atoms(g, x)]) and set(map(type, _trig_atoms(g, x))) == {type(keep)}:
                steps.append(step("Skorzystaj z jedynki trygonometrycznej $\\sin^2 x + \\cos^2 x = 1$", f"{L(g)} = 0"))
                f = g
                atoms = [keep]
                break
        else:
            # a sin u + b cos u = 0
            a_ = f.coeff(s_)
            b_ = f.coeff(c_)
            if sp.expand(f - a_ * s_ - b_ * c_) == 0 and not a_.has(x) and not b_.has(x):
                u = s_.args[0]
                val = sp.simplify(-b_ / a_)
                steps.append(step(f"Podziel obie strony przez ${TRIG_NAME[sp.cos]} {L(u)}$ (≠ 0)",
                                  f"{TRIG_NAME[sp.tan]}\\left({L(u)}\\right) = {L(val)}"))
                fams, st = basic_trig(sp.tan, u, val, x)
                steps.extend(st)
                sol.families = fams or []
                sol.kind = "general" if fams else "none"
                return sol
            return None
    if len(atoms) != 1:
        return None
    T = atoms[0]
    func, u = type(T), T.args[0]
    g = f.subs(T, t)
    if g.has(x) or not g.is_polynomial(t):
        return None
    deg = sp.Poly(g, t).degree()
    name = TRIG_NAME[func]
    if deg == 1:
        c = sp.simplify(sp.solve(g, t)[0])
        if sp.expand(f - (T - c)) != 0:
            steps.append(step(f"Wyznacz ${name}\\left({L(u)}\\right)$", f"{name}\\left({L(u)}\\right) = {L(c)}"))
        fams, st = basic_trig(func, u, c, x)
        steps.extend(st)
        sol.families = fams or []
        sol.kind = "general" if fams else "none"
        return sol
    steps.append(step(f"Podstaw $t = {name}\\left({L(u)}\\right)$", f"{L(g)} = 0"))
    sub = solve_eq(g, sp.Integer(0), t, depth + 1)
    steps.append(step("Rozwiąż równanie względem $t$", ", ".join(f"t = {L(v)}" for v in sub.solutions) or None, sub.steps))
    fams = []
    for tv in sub.solutions:
        if not is_real_value(tv):
            continue
        fs, st = basic_trig(func, u, tv, x)
        steps.append(step(f"${name}\\left({L(u)}\\right) = {L(tv)}$",
                          " \\quad \\lor \\quad ".join(f"x = {L(f)}" for f in fs) if fs else None, st))
        fams += fs or []
    sol.families = fams
    sol.kind = "general" if fams else "none"
    return sol


# ============================================================ ogólne / numeryczne

def _imageset_families(s):
    fams = []
    sets = s.args if isinstance(s, sp.Union) else [s]
    for a in sets:
        if isinstance(a, sp.ImageSet):
            lam = a.lamda
            v = lam.variables[0]
            fams.append(sp.expand(lam.expr.subs(v, K)))
        else:
            return None
    return fams


def numeric_roots(f, x, lo=-50, hi=50, n=2000):
    fl = sp.lambdify(x, f, modules=["mpmath"])
    import mpmath
    roots = []
    prev_x, prev_v = None, None
    for i in range(n + 1):
        xv = lo + (hi - lo) * i / n
        try:
            v = fl(xv)
            v = float(v) if not isinstance(v, mpmath.mpc) or abs(v.imag) < 1e-12 else None
            if isinstance(v, float) and (v != v):
                v = None
        except Exception:
            v = None
        if v is not None and prev_v is not None and (v == 0 or prev_v * v < 0):
            try:
                r = sp.nsolve(f, x, (prev_x + xv) / 2, tol=1e-20, prec=30)
                r = float(r)
                if prev_x - 1e-6 <= r <= xv + 1e-6 and abs(float(fl(r))) < 1e-6:
                    if not any(abs(r - q) < 1e-7 for q in roots):
                        roots.append(r)
            except Exception:
                pass
        prev_x, prev_v = xv, v
    return [sp.Float(r, 12) for r in roots]


def generic_steps(lhs, rhs, x):
    sol = Sol()
    steps = sol.steps
    f = sp.simplify(lhs - rhs) if sp.count_ops(lhs - rhs) < 60 else lhs - rhs
    if rhs != 0:
        steps.append(step("Przenieś wszystkie wyrazy na jedną stronę", f"{L(f)} = 0"))
    xr = sp.Symbol(x.name, real=True)
    fr = f.subs(x, xr)
    s = None
    try:
        s = sp.solveset(fr, xr, sp.S.Reals)
    except Exception:
        s = None
    if isinstance(s, sp.FiniteSet):
        vals = [v.subs(xr, x) for v in s]
        steps.append(step("Rozwiąż równanie metodami algebraicznymi", ", ".join(f"x = {L(v)}" for v in vals) or None))
        sol.solutions = list(vals)
        sol.kind = "finite" if vals else "none"
    elif s == sp.S.EmptySet:
        sol.kind = "none"
        steps.append(step("Równanie nie ma rozwiązań rzeczywistych"))
        try:
            cs = sp.solveset(f, x, sp.S.Complexes)
            if isinstance(cs, sp.FiniteSet):
                sol.complex = list(cs)
        except Exception:
            pass
    elif s == sp.S.Reals:
        sol.kind = "all"
        steps.append(step("Równanie jest tożsamością — spełnia je każda liczba rzeczywista"))
    elif s is not None and _imageset_families(s):
        sol.families = _imageset_families(s)
        sol.kind = "general"
        steps.append(step("Wyznacz rozwiązanie ogólne", " \\quad \\lor \\quad ".join(f"x = {L(v)}" for v in sol.families)))
    elif s is not None and isinstance(s, (sp.Interval, sp.Union)) and not isinstance(s, sp.ConditionSet):
        sol.kind = "set"
        sol.set = s
        steps.append(step("Wyznacz zbiór rozwiązań", f"x \\in {interval_latex(s)}"))
    else:
        roots = numeric_roots(f, x)
        steps.append(step("Równania nie da się rozwiązać algebraicznie — szukamy rozwiązań numerycznie "
                          "(metoda Newtona w przedziale $\\langle -50, 50\\rangle$)",
                          ", ".join(f"x \\approx {L(r)}" for r in roots) or None))
        exact = [_exact_root(f, x, r) for r in roots]
        if roots and all(e is not None for e in exact):
            steps.append(step("Rozpoznaj dokładne wartości i sprawdź je przez podstawienie",
                              ", ".join(f"x = {L(e)}" for e in exact)))
            sol.solutions = exact
            sol.kind = "finite"
            return sol
        sol.solutions = roots
        sol.kind = "numeric" if roots else "none"
    return sol


def _exact_root(f, x, r):
    """Pierwiastek numeryczny → dokładny (0, ułamek, e, π, ln 2 …), o ile podstawienie daje dokładnie 0."""
    try:
        cand = sp.nsimplify(r, [sp.E, sp.pi], tolerance=1e-9, rational=False)
        if len(str(cand)) > 20:
            return None
        v = f.subs(x, cand)
        if sp.simplify(v) == 0 or v.equals(0):
            return cand
    except Exception:
        pass
    return None


# ============================================================ dyspozytor równań

def solve_eq(lhs, rhs, x, depth=0) -> Sol:
    lhs, rhs = evaluate(lhs), evaluate(rhs)
    f = sp.expand(lhs - rhs) if not (lhs - rhs).has(sp.Abs) else lhs - rhs
    if not f.has(x):
        sol = Sol()
        if sp.simplify(lhs - rhs) == 0:
            sol.kind = "all"
            sol.steps.append(step("Równość jest prawdziwa dla każdej wartości zmiennej"))
        else:
            sol.kind = "none"
            sol.steps.append(step("Otrzymano sprzeczność — brak rozwiązań"))
        return sol
    if depth > 8:
        return generic_steps(lhs, rhs, x)
    res = None
    try:
        if f.has(sp.Abs):
            res = abs_steps(lhs, rhs, x, depth)
        if res is None:
            num, den = sp.fraction(sp.together(f))
            if den.has(x) and not _radicals(f, x) and not _log_terms(f, x) and not _trig_atoms(f, x) and \
                    sp.together(f).is_rational_function(x):
                res = rational_steps(lhs, rhs, x, depth)
        if res is None and f.is_polynomial(x):
            deg = sp.Poly(f, x).degree()
            if deg == 1:
                s, _, st, status = linear_steps(lhs, rhs, x)
                res = Sol(steps=st)
                if status == "ok":
                    res.solutions = [s]
                else:
                    res.kind = status
            elif deg == 2:
                res = quadratic_steps(lhs, rhs, x)
            else:
                res = poly_steps(lhs, rhs, x, depth)
        if res is None and _radicals(f, x):
            res = radical_steps(lhs, rhs, x, depth)
        if res is None and any(_is_expterm(p, x) for p in sp.preorder_traversal(f)):
            res = exp_steps(lhs, rhs, x, depth)
        if res is None and _log_terms(f, x):
            res = log_steps(lhs, rhs, x, depth)
        if res is None and _trig_atoms(f, x):
            res = trig_steps(lhs, rhs, x, depth)
    except (NotImplementedError, sp.PolynomialError, ValueError, TypeError, ZeroDivisionError, IndexError):
        res = None
    if res is None:
        res = generic_steps(lhs, rhs, x)
    # weryfikacja i porządek
    if res.kind in ("finite", "numeric"):
        good = []
        for v in res.solutions:
            if x.is_real is not False and not is_real_value(v):
                res.complex.append(v)
                continue
            if v.has(sp.Symbol) or check_solution(lhs, rhs, x, v):
                good.append(sp.nsimplify(v) if (v.is_Float and depth == 0 and sp.nsimplify(v).is_Rational
                                                and abs(sp.nsimplify(v).q) < 1000) else v)
        res.solutions = sorted_solutions(good)
        if not res.solutions and res.kind == "finite":
            res.kind = "none"
    return res


# ============================================================ nierówności

def solve_ineq(lhs, op, rhs, x):
    sol = Sol(kind="set")
    steps = sol.steps
    lhs, rhs = evaluate(lhs), evaluate(rhs)
    f = sp.expand(lhs - rhs)
    xr = sp.Symbol(x.name, real=True)
    try:
        answer = sp.solve_univariate_inequality(rel(op, f, 0).subs(x, xr), xr, relational=False)
    except Exception:
        answer = sp.reduce_inequalities(rel(op, f, 0).subs(x, xr), [xr])
        answer = answer.as_set() if hasattr(answer, "as_set") else answer
    sol.set = answer
    if f.is_polynomial(x) and sp.Poly(f, x).degree() == 1:
        s, nop, st, status = linear_steps(lhs, rhs, x, op)
        steps.extend(st)
    elif f.is_polynomial(x) and sp.Poly(f, x).degree() >= 2:
        if rhs != 0:
            steps.append(step("Przenieś wszystkie wyrazy na lewą stronę", f"{L(f)} {OPS[op]} 0"))
        deg = sp.Poly(f, x).degree()
        sub = solve_eq(f, sp.Integer(0), x, 1)
        roots = sub.solutions
        steps.append(step("Wyznacz miejsca zerowe wielomianu" + (" (rozwiąż równanie kwadratowe)" if deg == 2 else ""),
                          ", ".join(f"x = {L(v)}" for v in roots) if roots else "\\text{brak miejsc zerowych}",
                          sub.steps))
        lc = sp.Poly(f, x).LC()
        if deg == 2:
            steps.append(step(f"Współczynnik $a = {L(lc)}$ jest {'dodatni' if lc > 0 else 'ujemny'} — ramiona paraboli "
                              f"skierowane są {'w górę' if lc > 0 else 'w dół'}. Odczytaj z wykresu, gdzie parabola jest "
                              f"{'nad' if op in ('>', '>=') else 'pod'} osią $Ox$"))
        else:
            steps.append(step("Narysuj szkic wykresu wielomianu (metoda „węża”): zacznij od prawej strony "
                              f"{'nad' if lc > 0 else 'pod'} osią i zmieniaj znak w pierwiastkach nieparzystej krotności"))
    else:
        num, den = sp.fraction(sp.together(f))
        if den.has(x):
            if rhs != 0:
                steps.append(step("Przenieś wszystko na lewą stronę i sprowadź do wspólnego mianownika",
                                  f"{L(sp.together(f))} {OPS[op]} 0"))
            zs = []
            try:
                zd = [v for v in sp.solve(den, x) if is_real_value(v)]
                steps.append(step("Dziedzina: mianownik różny od zera",
                                  "x \\neq " + ",\\ ".join(L(v) for v in sorted_solutions(zd)) if zd else None))
                zs = [v for v in sp.solve(num, x) if is_real_value(v)]
            except Exception:
                pass
            steps.append(step("Iloraz ma ten sam znak co iloczyn licznika i mianownika",
                              f"\\left({L(num)}\\right)\\left({L(den)}\\right) {OPS[op]} 0"))
            if zs:
                steps.append(step("Miejsca zerowe licznika", ", ".join(f"x = {L(v)}" for v in sorted_solutions(zs))))
            steps.append(step("Odczytaj znak z tabeli znaków / szkicu wykresu, pamiętając o dziedzinie"))
        else:
            steps.append(step("Przenieś wszystko na jedną stronę", f"{L(f)} {OPS[op]} 0"))
            steps.append(step("Wyznacz zbiór, na którym nierówność jest spełniona (analiza znaku funkcji)"))
    steps.append(step("Zapisz zbiór rozwiązań", f"x \\in {interval_latex(sol.set)}"))
    return sol


def solve_chain(parts, ops, x):
    """a < f(x) < b."""
    sol = Sol(kind="set")
    conds = [rel(op, parts[i], parts[i + 1]) for i, op in enumerate(ops)]
    xr = sp.Symbol(x.name, real=True)
    total = sp.S.Reals
    for i, op in enumerate(ops):
        sub = solve_ineq(parts[i], op, parts[i + 1], x)
        sol.steps.append(step(f"Rozwiąż nierówność ${L(conds[i], True)}$", f"x \\in {interval_latex(sub.set)}", sub.steps))
        total = total.intersect(sub.set)
    sol.steps.append(step("Wyznacz część wspólną zbiorów rozwiązań", f"x \\in {interval_latex(total)}"))
    sol.set = total
    return sol


def particular_solutions(families, lo=0, hi=2 * sp.pi):
    out = []
    for fam in families:
        for k in range(-20, 21):
            v = fam.subs(K, k)
            try:
                fv = float(sp.N(v))
            except Exception:
                continue
            if float(lo) - 1e-12 <= fv < float(hi) - 1e-12:
                out.append(sp.simplify(v))
    return sorted_solutions(out)
