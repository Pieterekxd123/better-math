"""Układy równań — metoda podstawiania (+ wyznaczników dla 2x2)."""
from __future__ import annotations

import sympy as sp

from .util import L, step, evaluate, sort_vars, is_real_value
from .equations import solve_eq, linear_steps, Sol


def _is_linear(eq, vars_):
    f = sp.expand(eq.lhs - eq.rhs)
    try:
        p = sp.Poly(f, *vars_)
        return p.total_degree() <= 1
    except sp.PolynomialError:
        return False


def _pick(eqs, vars_):
    """Wybiera (indeks równania, zmienna) najłatwiejsze do wyznaczenia."""
    best = None
    for i, e in enumerate(eqs):
        f = sp.expand(e.lhs - e.rhs)
        for v in vars_:
            if not f.has(v):
                continue
            try:
                p = sp.Poly(f, v)
            except sp.PolynomialError:
                continue
            if p.degree() != 1:
                continue
            coeff = p.coeff_monomial(v)
            if coeff.has(*vars_):
                continue
            score = 0 if abs(coeff) == 1 else (1 if coeff.is_Integer else 2) if coeff.is_number else 3
            score += 0 if _is_linear(e, vars_) else 0.5
            if best is None or score < best[0]:
                best = (score, i, v)
    return best


def _subst_latex(expr, v, val):
    """LaTeX wyrażenia z podstawieniem v -> (val), bez upraszczania."""
    ph = sp.Symbol("QQPH")
    s = L(expr.xreplace({v: ph}))
    inner = L(val)
    rep = inner if (val.is_Atom and not (val.is_number and val < 0)) else f"\\left({inner}\\right)"
    return s.replace("QQPH", rep)


def _subst_many(expr, mapping):
    phs = {k: sp.Symbol(f"QQPH{i}X") for i, k in enumerate(mapping)}
    s = L(expr.xreplace(phs))
    for k, ph in phs.items():
        val = mapping[k]
        inner = L(val)
        rep = inner if (val.is_Atom and not (val.is_number and val < 0)) else f"\\left({inner}\\right)"
        s = s.replace(ph.name, rep)
    return s


def substitution(eqs, vars_, depth=0):
    """Zwraca (lista rozwiązań: dict, kroki, status)."""
    steps = []
    if len(eqs) == 1 and len(vars_) == 1:
        v = vars_[0]
        s = solve_eq(eqs[0].lhs, eqs[0].rhs, v, 1)
        steps.append(step(f"Rozwiąż równanie z jedną niewiadomą ${L(v)}$",
                          ", ".join(f"{L(v)} = {L(x)}" for x in s.solutions) or None, s.steps))
        if s.kind == "all":
            return [{}], steps, "all"
        if s.kind == "general":
            return None, steps, "fail"
        return [{v: x} for x in s.solutions], steps, "ok" if s.solutions else "none"
    if not eqs:
        return [{}], steps, "all"
    pick = _pick(eqs, vars_)
    if pick is None or depth > 4:
        return None, steps, "fail"
    _, i, v = pick
    e = eqs[i]
    val = sp.solve(sp.Eq(e.lhs, e.rhs), v)[0]
    val = sp.expand(val)
    sol_l, _, st, _ = linear_steps(e.lhs, e.rhs, v)
    steps.append(step(f"Z równania ${L(e)}$ wyznacz ${L(v)}$", f"{L(v)} = {L(val)}", st))
    rest = []
    shown = []
    for j, other in enumerate(eqs):
        if j == i:
            continue
        ne = sp.Eq(sp.expand(other.lhs.subs(v, val)), sp.expand(other.rhs.subs(v, val)), evaluate=False)
        shown.append(f"{_subst_latex(other.lhs, v, val)} = {_subst_latex(other.rhs, v, val)}")
        f = sp.expand(ne.lhs - ne.rhs)
        if f == 0:
            continue
        if not f.free_symbols & set(vars_):
            steps.append(step("Po podstawieniu otrzymano sprzeczność — układ nie ma rozwiązań", f"{L(ne.lhs)} = {L(ne.rhs)}"))
            return [], steps, "none"
        rest.append(ne)
    if shown:
        steps.append(step(f"Podstaw ${L(v)} = {L(val)}$ do pozostałych równań", " \\\\ ".join(shown)))
    rem_vars = [w for w in vars_ if w != v]
    if not rest:
        steps.append(step("Pozostałe równania są tożsamościami — układ ma nieskończenie wiele rozwiązań",
                          f"{L(v)} = {L(val)}"))
        return [{v: val}], steps, "infinite"
    rem_vars = [w for w in rem_vars if any(r.has(w) for r in rest)]
    sols, st2, status = substitution(rest, rem_vars, depth + 1)
    steps.extend(st2)
    if sols is None:
        return None, steps, "fail"
    out = []
    back = []
    for s in sols:
        vv = sp.simplify(val.subs(s))
        d = dict(s)
        d[v] = vv
        out.append(d)
        if s:
            back.append(f"{L(v)} = {_subst_many(val, s)} = {L(vv)}")
    if back and status == "ok":
        steps.append(step(f"Oblicz ${L(v)}$, podstawiając znalezione wartości", " \\\\ ".join(back)))
    return out, steps, status


def cramer(eqs, vars_):
    A, b = sp.linear_eq_to_matrix([e.lhs - e.rhs for e in eqs], vars_)
    W = A.det()
    steps = [step("Zapisz układ w postaci macierzowej i oblicz wyznacznik główny",
                  f"W = {L(A).replace('matrix', 'vmatrix').replace(chr(92)+'left[', '').replace(chr(92)+'right]', '')} = {L(W)}")]
    if W == 0:
        steps.append(step("$W = 0$ — układ jest nieoznaczony lub sprzeczny"))
        return None, steps
    sol = {}
    for k, v in enumerate(vars_):
        Ak = A.copy()
        Ak[:, k] = b
        Wk = Ak.det()
        steps.append(step(f"Wyznacznik $W_{{{L(v)}}}$", f"W_{{{L(v)}}} = {L(Wk)}"))
        sol[v] = sp.simplify(Wk / W)
    steps.append(step("Wzory Cramera: $x_i = \\frac{W_i}{W}$",
                      ",\\quad ".join(f"{L(v)} = \\frac{{W_{{{L(v)}}}}}{{W}} = {L(sol[v])}" for v in vars_)))
    return sol, steps


def solve_system(eqs):
    eqs = [sp.Eq(evaluate(e.lhs), evaluate(e.rhs), evaluate=False) for e in eqs]
    vars_ = sort_vars(set().union(*[e.free_symbols for e in eqs]))
    vars_ = [v for v in vars_ if isinstance(v, sp.Symbol)]
    result = {"vars": vars_, "methods": []}
    sols, steps, status = substitution(eqs, vars_)
    if sols is None:
        steps = [step("Rozwiąż układ (metody algebraiczne)")]
        try:
            raw = sp.solve(eqs, vars_, dict=True)
        except Exception:
            raw = []
        sols = raw
        status = "ok" if raw else "none"
        if not raw:
            try:
                ns = sp.nsolve([e.lhs - e.rhs for e in eqs], vars_, [1] * len(vars_), dict=True)
                sols = ns
                status = "ok"
                steps.append(step("Rozwiązanie wyznaczono numerycznie"))
            except Exception:
                pass
    real = [s for s in sols if all(is_real_value(v) for v in s.values())]
    cplx = [s for s in sols if s not in real]
    result["status"] = status
    result["solutions"] = real
    result["complex"] = cplx
    result["methods"].append({"name": "Metoda podstawiania", "steps": steps})
    if len(eqs) == len(vars_) and all(_is_linear(e, vars_) for e in eqs) and len(vars_) in (2, 3):
        try:
            cs, csteps = cramer(eqs, vars_)
            result["methods"].append({"name": "Metoda wyznaczników", "steps": csteps})
        except Exception:
            pass
    return result
