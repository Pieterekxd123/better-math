"""Dowody nierówności (także wielu zmiennych, z warunkami)."""
from __future__ import annotations

import random

import sympy as sp
from sympy.calculus.util import continuous_domain
from sympy.solvers.inequalities import solve_univariate_inequality

from .util import L, step, SolveError, interval_latex, sort_vars

MAX_DEPTH = 5


# ------------------------------------------------------------------ kontekst (warunki)

class Ctx:
    def __init__(self, conds, pos, vars_):
        self.conds = list(conds)
        self.pos = set(pos)
        self.vars = list(vars_)
        self.reals = {v: (sp.Dummy(v.name, positive=True) if v in self.pos else sp.Dummy(v.name, real=True))
                      for v in self.vars}

    def is_pos(self, e):
        try:
            return bool(sp.sympify(e).xreplace(self.reals).is_positive)
        except Exception:
            return False

    def is_nonneg(self, e):
        try:
            return bool(sp.sympify(e).xreplace(self.reals).is_nonnegative)
        except Exception:
            return False

    def uni_set(self, v):
        S = sp.Interval.open(0, sp.oo) if v in self.pos else sp.S.Reals
        for c in self.conds:
            if c.free_symbols == {v}:
                try:
                    S = S.intersect(sp.solveset(c, v, sp.S.Reals))
                except Exception:
                    pass
        return S

    def conditioned(self, v):
        return v in self.pos or any(c.free_symbols == {v} for c in self.conds)

    def excludes(self, sol):
        """Czy punkt (być może z parametrami) łamie warunki."""
        for v, val in sol.items():
            if val.is_extended_real is False:
                return True
            if v in self.pos and (val.is_positive is False):
                return True
        for c in self.conds:
            try:
                r = c.subs(sol)
            except Exception:
                continue
            if r in (False, sp.false):
                return True
            if isinstance(r, sp.core.relational.Relational) and len(r.free_symbols) == 1:
                w = next(iter(r.free_symbols))
                try:
                    allowed = sp.solveset(r, w, sp.S.Reals)
                    if w in self.pos:
                        allowed = allowed.intersect(sp.Interval.open(0, sp.oo))
                    if allowed is sp.S.EmptySet:
                        return True
                except Exception:
                    pass
        return False

    def nonzero(self, f):
        """f ≠ 0 przy warunkach?"""
        if self.is_pos(f) or self.is_pos(-f):
            return True
        for c in self.conds:
            if isinstance(c, sp.Ne):
                d = sp.expand(c.lhs - c.rhs)
                if sp.expand(d - f) == 0 or sp.expand(d + f) == 0:
                    return True
        syms = f.free_symbols
        if len(syms) == 1:
            v = next(iter(syms))
            try:
                z = sp.solveset(f, v, sp.S.Reals)
                return z.intersect(self.uni_set(v)) is sp.S.EmptySet
            except Exception:
                return False
        try:
            sols = sp.solve(f, list(syms), dict=True)
            return bool(sols) and all(self.excludes(s) for s in sols)
        except Exception:
            return False


class Proof:
    def __init__(self, repr_, steps, strict):
        self.repr = repr_          # latex postaci, z której widać znak
        self.steps = steps
        self.strict = strict


def _rel(strict):
    return ">" if strict else "\\ge"


# ------------------------------------------------------------------ strategie

def _uni(P, v, strict, ctx):
    C = ctx.uni_set(v)
    try:
        C = C.intersect(continuous_domain(P, v, sp.S.Reals))
    except Exception:
        pass
    rel = P > 0 if strict else P >= 0
    try:
        S = solve_univariate_inequality(rel, v, relational=False, domain=sp.S.Reals)
    except Exception:
        return None
    try:
        rest = sp.Complement(C, S)
        if rest is not sp.S.EmptySet and rest.measure == 0 and not isinstance(rest, sp.FiniteSet):
            return None
        if rest is not sp.S.EmptySet:
            return None
    except Exception:
        return None
    Pf = sp.factor(P)
    steps = []
    if C == sp.S.Reals and S == sp.S.Reals:
        steps.append(step(f"Wyrażenie jednej zmiennej — rozkład na czynniki pokazuje znak",
                          f"{L(Pf)} {_rel(strict)} 0 \\quad \\text{{dla każdego }} {L(v)} \\in \\mathbb{{R}}"))
    else:
        steps.append(step(f"Rozwiąż nierówność względem ${L(v)}$",
                          f"{L(Pf)} {_rel(strict)} 0 \\iff {L(v)} \\in {interval_latex(S)}"))
        steps.append(step(f"Zbiór dopuszczalnych ${L(v)}$ (z założeń) zawiera się w zbiorze rozwiązań",
                          f"{interval_latex(C)} \\subseteq {interval_latex(S)}"))
    return Proof(L(Pf), steps, strict)


def _positive_poly(P, strict, ctx):
    """Wielomian o dodatnich współczynnikach zmiennych dodatnich."""
    syms = list(P.free_symbols)
    if not syms or not all(s in ctx.pos for s in syms):
        return None
    try:
        poly = sp.Poly(sp.expand(P), *syms)
    except Exception:
        return None
    if all(c > 0 for c in poly.coeffs()):
        return Proof(L(P), [step(f"Wszystkie współczynniki są dodatnie, a zmienne dodatnie",
                                 f"{L(P)} > 0")], True)
    return None


def _factor_path(P, strict, ctx, depth):
    c, facs = sp.factor_list(sp.expand(P))
    if len(facs) < 2 and not (facs and facs[0][1] > 1):
        return None
    sign = 1 if c > 0 else -1
    pieces, steps, all_strict = [], [], True
    for f, e in facs:
        if e % 2 == 0:
            nz = ctx.nonzero(f)
            all_strict &= nz
            steps.append(step(f"Czynnik $\\left({L(f)}\\right)^{{{e}}}$ jest kwadratem"
                              + (", niezerowym z założeń" if nz else ""),
                              f"\\left({L(f)}\\right)^{{{e}}} {'>' if nz else chr(92) + 'ge'} 0"))
            continue
        sub = _prove(f, strict, ctx, depth + 1)
        if sub is None and strict:
            sub = _prove(f, False, ctx, depth + 1)
        if sub is None:
            subn = _prove(-f, strict, ctx, depth + 1) or (_prove(-f, False, ctx, depth + 1) if strict else None)
            if subn is None:
                return None
            sign = -sign
            sub = subn
        all_strict &= sub.strict
        steps.append(step(f"Znak czynnika ${L(f)}$", None, sub.steps))
    if sign < 0:
        return None
    if strict and not all_strict:
        return None
    Pf = sp.factor(P)
    return Proof(L(Pf), [step("Rozłóż na czynniki", f"{L(P)} = {L(Pf)}")] + steps
                 + [step("Iloczyn czynników o znanym znaku", f"{L(Pf)} {_rel(all_strict)} 0")], all_strict)


def _equality_excluded(eqs, ctx):
    try:
        syms = sorted(set().union(*[e.free_symbols for e in eqs]), key=lambda s: s.name)
        sols = sp.solve(eqs, syms, dict=True)
    except Exception:
        return False, None
    if not sols:
        return True, []
    return all(ctx.excludes(s) for s in sols), sols


def _complete_square(P, strict, ctx, depth):
    best = None
    vars_ = sorted(P.free_symbols, key=lambda s: (ctx.conditioned(s), s.name))
    for v in vars_:
        try:
            poly = sp.Poly(sp.expand(P), v)
        except Exception:
            continue
        if poly.degree() != 2:
            continue
        a, b, c = [sp.expand(poly.coeff_monomial(v ** k)) for k in (2, 1, 0)]
        if not (a.is_number and a > 0) and not ctx.is_pos(a):
            continue
        t = sp.factor(b / (2 * a))
        S = v + t
        S_l = f"{L(v)} - {L(-t)}" if t.could_extract_minus_sign() else f"{L(v)} + {L(t)}"
        R = sp.factor(sp.cancel(c - b ** 2 / (4 * a)))
        sub = _prove(R, strict, ctx, depth + 1) if strict else None
        exact = None
        if sub is None:
            sub = _prove(R, False, ctx, depth + 1)
            if sub is None:
                continue
            if strict:
                ok, sols = _equality_excluded([sp.numer(sp.together(S)), sp.numer(sp.together(R))], ctx)
                if not ok:
                    continue
                exact = sols
        a_l = "" if a == 1 else (L(a) if a.is_number else f"\\left({L(a)}\\right)")
        rep = f"{a_l}\\left({S_l}\\right)^{{2}}" + ("" if R == 0 else f" + {sub.repr}")
        steps = [step(f"Uzupełnij do pełnego kwadratu względem ${L(v)}$",
                      f"{L(P)} = {rep}")]
        if not (a.is_number):
            steps.append(step(f"Współczynnik przy ${L(v)}^2$ jest dodatni", f"{L(a)} > 0"))
        steps += sub.steps
        if exact is not None:
            pts = "; ".join("(" + ", ".join(f"{L(k)} = {L(val)}" for k, val in sorted(s.items(), key=lambda t: t[0].name)) + ")"
                            for s in exact) or "\\text{brak}"
            steps.append(step("Równość zachodzi tylko, gdy oba składniki są zerami — takie punkty łamią założenia",
                              f"{S_l} = 0 \\ \\wedge\\ {L(R)} = 0 \\Rightarrow {pts}"))
        pr = Proof(rep, steps, strict)
        if best is None or len(rep) < len(best.repr):
            best = pr
    return best


def _prove(P, strict, ctx, depth=0):
    if depth > MAX_DEPTH:
        return None
    P = sp.cancel(sp.together(P))
    if P.is_number:
        if (P > 0) if strict else (P >= 0):
            return Proof(L(P), [], strict or P > 0)
        return None
    N, D = sp.fraction(P)
    if D != 1 and not D.is_number:
        syms = P.free_symbols
        if len(syms) == 1:
            r = _uni(P, next(iter(syms)), strict, ctx)
            if r:
                return r
        if ctx.is_pos(D) or (_prove(D, True, ctx, depth + 1) is not None):
            sub = _prove(N, strict, ctx, depth + 1)
            if sub is None:
                return None
            return Proof(f"\\frac{{{sub.repr}}}{{{L(D)}}}",
                         [step("Mianownik jest dodatni — wystarczy zbadać licznik", f"{L(D)} > 0")] + sub.steps,
                         sub.strict)
        return None
    if D != 1:
        P = sp.expand(N / D)
    if ctx.is_pos(P) or (not strict and ctx.is_nonneg(P)):
        return Proof(L(P), [], ctx.is_pos(P))
    syms = P.free_symbols
    if len(syms) == 1:
        return _uni(P, next(iter(syms)), strict, ctx)
    for strat in (lambda: _positive_poly(P, strict, ctx),
                  lambda: _factor_path(P, strict, ctx, depth),
                  lambda: _complete_square(P, strict, ctx, depth)):
        r = strat()
        if r is not None and (r.strict or not strict):
            return r
    return None


# ------------------------------------------------------------------ AM-GM

def _amgm(lhs, rhs, strict, ctx):
    if strict or not lhs.free_symbols or not all(s in ctx.pos for s in lhs.free_symbols | rhs.free_symbols):
        return None
    facs = sp.Mul.make_args(lhs)
    bound, parts = sp.S.One, []
    for f in facs:
        if f.is_Add:
            ts = f.args
            if not all(ctx.is_pos(t) for t in ts):
                return None
            k = len(ts)
            g = k * sp.Mul(*ts) ** sp.Rational(1, k)
            gr = sp.powsimp(sp.powdenest(g.xreplace(ctx.reals), force=True), force=True)
            parts.append((f, gr))
            bound *= gr
        elif ctx.is_pos(f):
            bound *= f.xreplace(ctx.reals)
        else:
            return None
    if not parts:
        return None
    back = {d: v for v, d in ctx.reals.items()}
    ratio = sp.simplify(bound / rhs.xreplace(ctx.reals))
    if not (ratio.is_number and ratio >= 1):
        return None
    steps = [step("Nierówność między średnią arytmetyczną a geometryczną (AM-GM) dla każdego czynnika",
                  " \\\\ ".join(f"{L(f)} \\ge {L(sp.simplify(g).xreplace(back))}" for f, g in parts))]
    steps.append(step("Pomnóż stronami (wszystkie strony dodatnie)",
                      f"{L(lhs)} \\ge {L(sp.simplify(bound).xreplace(back))}"
                      + ("" if sp.simplify(bound.xreplace(back) - rhs) == 0 else f" \\ge {L(rhs)}")))
    return steps


# ------------------------------------------------------------------ numeryczne poszukiwanie kontrprzykładu

def _counterexample(E, strict, ctx, tries=4000):
    vars_ = sorted(E.free_symbols, key=lambda s: s.name)
    if not vars_:
        return None
    f = sp.lambdify(vars_, E, "math")
    conds = [sp.lambdify(vars_, c, "math") for c in ctx.conds]
    rnd = random.Random(7)
    for _ in range(tries):
        scale = 10 ** rnd.uniform(-2, 2)
        pt = []
        for v in vars_:
            x = rnd.uniform(-1, 1) * scale
            if v in ctx.pos:
                x = abs(x) + 1e-9
            pt.append(x)
        try:
            if not all(bool(c(*pt)) for c in conds):
                continue
            val = f(*pt)
        except Exception:
            continue
        if isinstance(val, complex):
            continue
        if val < -1e-9 * (1 + abs(scale)) or (strict and val == 0):
            return dict(zip(vars_, pt)), val
    return None


# ------------------------------------------------------------------ główna funkcja

def prove_inequality(rel, conds=(), pos=()):
    if not isinstance(rel, (sp.StrictGreaterThan, sp.GreaterThan, sp.StrictLessThan, sp.LessThan)):
        raise SolveError("Do udowodnienia potrzebna jest nierówność (>, ≥, <, ≤).")
    strict = isinstance(rel, (sp.StrictGreaterThan, sp.StrictLessThan))
    big, small = (rel.lhs, rel.rhs) if isinstance(rel, (sp.StrictGreaterThan, sp.GreaterThan)) else (rel.rhs, rel.lhs)
    conds = [c for c in conds if c not in (True, sp.true)]
    pos = set(pos)
    vars_ = sort_vars(big.free_symbols | small.free_symbols | set().union(*[c.free_symbols for c in conds] or [set()]))
    steps = []
    hyp = [L(c) for c in conds] + ([", ".join(L(v) for v in sorted(pos, key=lambda s: s.name)) + " > 0"] if pos else [])
    steps.append(step("Teza i założenia",
                      f"{L(big)} {_rel(strict)} {L(small)}" + (f"\\qquad \\text{{przy }} {', '.join(hyp)}" if hyp else "")))
    # warunki-równości: podstaw
    eqs = [c for c in conds if isinstance(c, sp.Equality)]
    conds = [c for c in conds if not isinstance(c, sp.Equality)]
    for eq in eqs:
        cand = sorted(eq.free_symbols, key=lambda s: s.name, reverse=True)
        done = False
        for v in cand:
            try:
                sols = [s for s in sp.solve(eq, v) if s.is_real is not False]
            except Exception:
                continue
            if len(sols) == 1:
                s = sols[0]
                steps.append(step(f"Z warunku ${L(eq.lhs)} = {L(eq.rhs)}$ wyznacz ${L(v)}$ i podstaw", f"{L(v)} = {L(s)}"))
                big, small = big.subs(v, s), small.subs(v, s)
                conds = [c.subs(v, s) for c in conds]
                if v in pos:
                    pos.discard(v)
                    conds.append(sp.StrictGreaterThan(s, 0))
                done = True
                break
        if not done:
            raise SolveError("Nie umiem wykorzystać warunku " + str(eq) + ".")
    conds = [c for c in conds if c not in (True, sp.true)]
    vars_ = sort_vars(big.free_symbols | small.free_symbols)
    ctx = Ctx(conds, pos, vars_)
    # AM-GM wprost na postaci wyjściowej
    am = _amgm(big, small, strict, ctx)
    if am:
        steps += am
        return _result(True, steps, rel)
    E = sp.cancel(sp.together(big - small))
    Ef = sp.factor(E)
    diff_l = L(big) if small == 0 else f"{L(big)} - \\left({L(small)}\\right)"
    if small != 0 or sp.expand(big - Ef) != 0:
        steps.append(step("Przenieś wszystko na jedną stronę", f"{diff_l} = {L(Ef)}"))
    pr = _prove(E, strict, ctx)
    if pr is not None and (pr.strict or not strict):
        steps += pr.steps
        steps.append(step("Wniosek", f"{diff_l} = {pr.repr} {_rel(strict)} 0"))
        return _result(True, steps, rel)
    ce = None
    if strict and _prove(E, False, ctx) is not None:
        # nieostra prawdziwa — sprawdź, czy równość jest osiągana przy założeniach
        try:
            num = sp.numer(sp.together(E))
            for sol in sp.solve(num, sort_vars(num.free_symbols), dict=True):
                if ctx.excludes(sol):
                    continue
                pt = {v: sol.get(v, sp.Integer(1)) for v in vars_}
                pt = {v: sp.simplify(val.subs({w: 1 for w in val.free_symbols})) for v, val in pt.items()}
                if not ctx.excludes(pt) and all(sp.simplify(c.subs(pt)) in (True, sp.true) for c in conds) \
                        and all(pt[v].is_positive for v in pos) and sp.simplify(E.subs(pt)) == 0:
                    steps.append(step("Nierówność nieostra zachodzi, ale równość jest osiągana przy założeniach",
                                      ", ".join(f"{L(k)} = {L(v)}" for k, v in pt.items())
                                      + f" \\ \\Rightarrow\\ {diff_l} = 0"))
                    return _result(False, steps, rel)
        except Exception:
            pass
    ce = _counterexample(E, strict, ctx)
    if ce:
        pt, val = ce
        steps.append(step("Kontrprzykład (znaleziony numerycznie)",
                          ", ".join(f"{L(k)} = {L(sp.Float(v, 5))}" for k, v in pt.items())
                          + f"\\ \\Rightarrow\\ {L(big)} - \\left({L(small)}\\right) \\approx {L(sp.Float(val, 5))}"))
        return _result(False, steps, rel)
    steps.append(step("Nie udało się znaleźć dowodu symbolicznego; numeryczne sprawdzenie "
                      "kilku tysięcy punktów spełniających założenia nie dało kontrprzykładu"))
    return {"title": "Dowód nierówności", "steps": steps,
            "answer": ["\\text{Nie udowodniono — prawdopodobnie prawdziwa (sprawdzenie numeryczne)}"]}


def _result(ok, steps, rel):
    if ok:
        ans = [L(rel), "\\text{Nierówność jest prawdziwa} \\ \\blacksquare"]
    else:
        ans = ["\\text{Nierówność jest fałszywa (kontrprzykład)}"]
    return {"title": "Dowód nierówności", "steps": steps, "answer": ans}
