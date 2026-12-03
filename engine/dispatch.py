"""Rozpoznanie typu zadania i złożenie odpowiedzi (JSON dla frontendu)."""
from __future__ import annotations

import re
import traceback

import sympy as sp

from .util import (L, step, SolveError, evaluate, main_var, sort_vars, approx_latex, interval_latex,
                   sorted_solutions, CALC_TYPES, is_real_value)
from .latex_parser import parse, Chain, DetMarker, ParseError
from .arith import eval_steps
from .algebra import simplify_steps, expand_steps, factor_steps
from .equations import solve_eq, solve_ineq, solve_chain, particular_solutions, K
from .systems import solve_system
from .calculus import derivative_solve, integral_solve, limit_solve, sum_solve, lim_label
from .analysis import analyze_function, expression_pods
from .matrices import matrix_solve, matrix_info, det_steps, integer_info, factor_ladder, factor_latex, ML
from .plotting import auto_range

ACTION_LABELS = {
    "evaluate": "Oblicz", "solve": "Rozwiąż", "simplify": "Uprość", "expand": "Rozwiń", "factor": "Rozłóż na czynniki",
    "derivative": "Pochodna", "integral": "Całka", "analyze": "Analiza funkcji", "check": "Sprawdź",
    "inverse": "Funkcja odwrotna", "maclaurin": "Wzór Maclaurina", "prove": "Udowodnij", "sequence": "Zbadaj ciąg",
}

KEYWORDS = [
    (r"^(znajdź|znajdz|wyznacz|oblicz)?\s*(funkcj[aęe]\s+)?(odwrotn[aąe]|inverse)\s*(funkcj[aęi]\s*)?(do|of|dla)?\s+", "inverse"),
    (r"^(napisz|wyznacz)?\s*(wz[óo]r|wzory|rozwini[ęe]cie)?\s*(maclaurina|taylora|maclaurin|taylor)\s*(dla|of|funkcji)?\s+", "maclaurin"),
    (r"^(udowodnij|udowodni[ćc]|wyka[żz]|wykaza[ćc]|prove)\s*(,?\s*[żz]e)?\s+", "prove"),
    (r"^(oszacuj|oszacowa[ćc])\s*(dok[łl]adno[śs][ćc])?\s*(wzoru|przybli[żz]enia)?\s+", None),
    (r"^(zbadaj\s+)?(monotoniczno[śs][ćc]|ograniczono[śs][ćc])(\s+i\s+(monotoniczno[śs][ćc]|ograniczono[śs][ćc]))?\s*(ciągu)?\s+", "sequence"),
    (r"^zbadaj\s+ciąg\s+", "sequence"),
    (r"^(znajdź|znajdz|wyznacz)?\s*wz[óo]r\s+og[óo]lny\s*(ciągu)?\s+", None),
    (r"^(pochodna|pochodną|derivative|differentiate|d/dx)\s*(z|of)?\s+", "derivative"),
    (r"^(całka|całkę|calka|integral|integrate|całkuj)\s*(z|of)?\s+", "integral"),
    (r"^(rozwiąż|rozwiaz|solve)\s+", "solve"),
    (r"^(uprość|uprosc|simplify)\s+", "simplify"),
    (r"^(rozłóż|rozloz|factor|faktoryzuj)\s*(na czynniki)?\s+", "factor"),
    (r"^(rozwiń|rozwin|expand|wymnóż)\s+", "expand"),
    (r"^(wykres|plot|graph|narysuj|analiza|analizuj|zbadaj)\s*(funkcji)?\s+", "analyze"),
    (r"^(oblicz|policz|calculate|compute|ile to)\s+", None),
]


def strip_keywords(text: str):
    t = text.strip()
    for pat, act in KEYWORDS:
        m = re.match(pat, t, re.I)
        if m:
            return t[m.end():], act
    return t, None


_MATH_WORDS = {"sin", "cos", "tan", "tg", "ctg", "cot", "sec", "csc", "arcsin", "arccos", "arctan", "arctg", "arcctg",
               "sinh", "cosh", "tanh", "ln", "log", "exp", "sqrt", "abs", "pi", "max", "min", "gcd", "lcm", "nwd",
               "nww", "floor", "ceil", "sgn", "dx", "dy", "dt", "lim", "int", "sum", "frac", "cdot", "left", "right"}


def looks_like_words(s: str) -> bool:
    if "\\" in s:
        s = re.sub(r"\\[a-zA-Z]+", " ", s)
    words = re.findall(r"[A-Za-zĄĆĘŁŃÓŚŹŻąćęłńóśźż]{3,}", s)
    return any(w.lower() not in _MATH_WORDS for w in words) or bool(re.search(r"[ąćęłńóśźżĄĆĘŁŃÓŚŹŻ?]", s))


# ------------------------------------------------------------------ pomocnicze

def _plot(curves, var, points=None, shade=None, xr=None):
    xs = [p["x"] for p in (points or [])]
    if shade:
        xs += [shade["a"], shade["b"]]
    lo, hi = xr or auto_range(xs)
    return {
        "curves": [{"expr": sp.srepr(c), "label": lab} for c, lab in curves],
        "var": var.name, "xmin": lo, "xmax": hi, "points": points or [], "shade": shade,
    }


def _pt(x, y, label=""):
    try:
        fx, fy = float(sp.N(x)), float(sp.N(y))
        return {"x": fx, "y": fy, "label": label}
    except Exception:
        return None


def _plottable(e, var):
    return isinstance(e, sp.Expr) and e.free_symbols <= {var} and not e.has(*CALC_TYPES) and e.free_symbols


def _actions(ids):
    return [{"id": a, "label": ACTION_LABELS.get(a.split(":")[0], a) + (
        f" ({a.split(':')[1]})" if ":" in a else "")} for a in ids]


def _interp(stmt):
    if isinstance(stmt, Chain):
        ops = {"<": "<", ">": ">", "<=": "\\le", ">=": "\\ge", "=": "=", "!=": "\\ne"}
        s = L(stmt.parts[0], True)
        for op, p in zip(stmt.ops, stmt.parts[1:]):
            s += f" {ops[op]} {L(p, True)}"
        return s
    if isinstance(stmt, DetMarker):
        return ML(stmt.matrix, "vmatrix")
    if isinstance(stmt, sp.MatrixBase):
        return ML(stmt)
    return L(stmt, True)


def _with_approx(vals, var=None, prefix=None):
    out = []
    approxes = []
    for i, v in enumerate(vals):
        name = prefix or (L(var) if var is not None else "")
        if len(vals) > 1 and var is not None and prefix is None:
            name = f"{L(var)}_{{{i + 1}}}"
        out.append(f"{name} = {L(v)}" if name else L(v))
        if v.is_number and not v.is_Rational and not v.is_Float:
            a = approx_latex(v)
            if a:
                approxes.append(f"{name} \\approx {a}" if name else f"\\approx {a}")
    return out, approxes


def fam_latex(f):
    """π/6 + 2kπ zamiast 2πk + π/6."""
    try:
        c = sp.simplify(f.subs(K, 0))
        kp = sp.expand(f - c)
        r = sp.simplify(kp / (K * sp.pi))
        if not r.is_Rational:
            return L(f)
        if r.q == 1:
            kpart = ("" if abs(r) == 1 else str(abs(r.p))) + "k\\pi"
        else:
            kpart = "\\frac{" + ("" if abs(r.p) == 1 else str(abs(r.p))) + "k\\pi}{" + str(r.q) + "}"
        if c == 0:
            return ("-" if r < 0 else "") + kpart
        return f"{L(c)} {'-' if r < 0 else '+'} {kpart}"
    except Exception:
        return L(f)


# ------------------------------------------------------------------ silniki najwyższego poziomu

def handle_arith(e, had_decimal):
    val, steps = eval_steps(e)
    if val.has(sp.I):
        ec = sp.expand_complex(sp.expand(val))
        if ec != val:
            steps.append(step("Rozwiń i uprość, pamiętając że $i^2 = -1$", ec))
            val = ec
    res = {"title": "Oblicz", "steps": steps}
    if val.has(sp.zoo, sp.nan):
        res["answer"] = ["\\text{wyrażenie nieokreślone}"]
        return res
    ans = [L(val)]
    approx = []
    if not val.is_Integer:
        a = approx_latex(val, 15)
        if a and a != L(val):
            approx.append(f"\\approx {a}")
    if had_decimal and val.is_Rational and not val.is_Integer:
        ans = [approx_latex(val, 15) or L(val)]
        approx = [L(val)] if val.q < 10 ** 6 else []
    res["answer"] = ans
    res["approx"] = approx
    return res


def handle_integer(n):
    n = int(n)
    res = {"title": "Rozkład na czynniki pierwsze", "steps": []}
    if abs(n) > 1 and abs(n) < 10 ** 18:
        res["steps"] = factor_ladder(abs(n))
        res["answer"] = [f"{n} = " + ("-" if n < 0 else "") + factor_latex(abs(n))]
        if sp.isprime(abs(n)):
            res["title"] = "Liczba pierwsza"
            res["answer"] = [f"{n}\\ \\text{{jest liczbą pierwszą}}"]
            res["steps"] = [step(f"${abs(n)}$ dzieli się tylko przez $1$ i przez siebie")]
    else:
        res["answer"] = [str(n)]
    return res


def handle_expression(e, action, had_decimal):
    """Wyrażenie bez relacji."""
    ev = evaluate(e)
    x = main_var(ev) if isinstance(ev, sp.Basic) else None
    if action == "derivative" and x is not None:
        e = sp.Derivative(e, x)
    elif action == "integral" and x is not None:
        e = sp.Integral(e, x)
    elif action == "solve" and x is not None:
        return handle_equation(sp.Eq(e, 0, evaluate=False), None)
    elif action == "analyze" and x is not None:
        return handle_analyze(ev, x)

    # operatory analizy na szczycie
    if isinstance(e, sp.Derivative):
        f = e.expr
        var, order = e.variable_count[0]
        val, steps = derivative_solve(f, var, int(order))
        lab = "\\frac{d}{d%s}" % L(var) if order == 1 else "\\frac{d^{%d}}{d%s^{%d}}" % (order, L(var), order)
        res = {"title": "Pochodna" if order == 1 else f"Pochodna rzędu {order}",
               "answer": [f"{lab}\\left[{L(evaluate(f))}\\right] = {L(val)}"], "steps": steps}
        fe = evaluate(f)
        if _plottable(fe, var):
            res["plot"] = _plot([(fe, "f(x)"), (val, "f'(x)" if order == 1 else f"f^{{({order})}}(x)")], var)
        res["actions"] = ["derivative", "simplify"]
        return res
    if isinstance(e, sp.Integral):
        val, steps, numeric = integral_solve(e)
        lim = e.limits[0]
        var = lim[0]
        res = {"title": "Całka nieoznaczona" if len(lim) == 1 else "Całka oznaczona", "steps": steps}
        fe = evaluate(e.function)
        if val is None:
            res["answer"] = ["\\text{brak postaci elementarnej}"]
        elif len(lim) == 1:
            res["answer"] = [f"\\int {L(fe)}\\,d{L(var)} = {L(val)} + C"]
        else:
            res["answer"] = [f"\\int_{{{L(lim[1])}}}^{{{L(lim[2])}}} {L(fe)}\\,d{L(var)} = {L(val)}"]
            a = approx_latex(val, 12)
            if a and a != L(val):
                res["approx"] = [f"\\approx {a}"]
        if _plottable(fe, var):
            shade = None
            if len(lim) == 3 and lim[1].is_finite and lim[2].is_finite:
                shade = {"curve": 0, "a": float(sp.N(lim[1])), "b": float(sp.N(lim[2]))}
            curves = [(fe, "f(x)")]
            if len(lim) == 1 and val is not None:
                curves.append((val, "F(x)"))
            res["plot"] = _plot(curves, var, shade=shade)
        return res
    if isinstance(e, sp.Limit):
        val, steps = limit_solve(e)
        f, var, a, d = e.args
        lab = lim_label(var, a, str(d))
        if val is sp.nan:
            res = {"title": "Granica", "steps": steps,
                   "answer": [f"{lab} {L(evaluate(f))} \\;\\text{{nie istnieje}}"]}
            return res
        eq = "\\approx" if val.is_Float else "="
        res = {"title": "Granica", "steps": steps,
               "answer": [f"{lab} {L(evaluate(f))} {eq} {L(val)}"]}
        if val.is_number and val.is_finite and not val.is_Rational and not val.is_Float:
            ap = approx_latex(val)
            if ap:
                res["approx"] = [f"\\approx {ap}"]
        fe = evaluate(f)
        if _plottable(fe, var):
            pts = [_pt(a, val, "granica")] if a.is_finite and val.is_finite else []
            xr = (float(a) - 5, float(a) + 5) if a.is_finite else (-2, 60) if a == sp.oo else (-60, 2)
            res["plot"] = _plot([(fe, "f(x)")], var, [p for p in pts if p], xr=xr)
        return res
    if isinstance(e, (sp.Sum, sp.Product)):
        val, steps = sum_solve(e)
        title = "Suma" if isinstance(e, sp.Sum) else "Iloczyn"
        ee = evaluate(e)
        if val is sp.nan:
            return {"title": title, "steps": steps, "answer": [f"{L(ee)} \\;\\text{{— szereg rozbieżny}}"]}
        if isinstance(val, (sp.Sum, sp.Product)) or val.has(sp.Sum, sp.Product):
            if any(s.get("verdict") == "conv" for s in steps):
                return {"title": title, "steps": steps, "answer": [f"{L(ee)} \\;\\text{{— szereg zbieżny}}"],
                        "note": "Szereg jest zbieżny, ale nie udało się wyznaczyć jego sumy."}
            return {"title": title, "steps": steps, "answer": [L(ee)],
                    "note": "Nie udało się wyznaczyć tej sumy ani wiarygodnie rozstrzygnąć zbieżności."}
        if val in (sp.oo, -sp.oo):
            return {"title": title, "steps": steps, "answer": [f"{L(ee)} = {L(val)}"],
                    "note": "Szereg jest rozbieżny."}
        if val.is_Float:
            return {"title": title, "steps": steps, "answer": [f"{L(ee)} \\approx {L(val)}"],
                    "note": "Szereg jest zbieżny; sumę wyznaczono numerycznie."}
        res = {"title": title, "steps": steps, "answer": [f"{L(ee)} = {L(val)}"]}
        if val.is_number and not val.is_Rational:
            ap = approx_latex(val)
            if ap:
                res["approx"] = [f"\\approx {ap}"]
        return res

    # zagnieżdżone operatory analizy -> policz każdy
    if isinstance(e, sp.Basic) and e.has(*CALC_TYPES):
        steps = []
        mapping = {}
        for node in sp.preorder_traversal(e):
            if isinstance(node, CALC_TYPES) and node not in mapping:
                sub = handle_expression(node, None, had_decimal)
                v = node.doit()
                mapping[node] = v
                steps.append(step(f"Oblicz ${L(node)}$", f"{L(node)} = {L(v)}", sub.get("steps")))
        e2 = e.xreplace(mapping)
        rest = handle_expression(e2, action, had_decimal)
        rest["steps"] = steps + rest.get("steps", [])
        return rest

    if not ev.free_symbols:
        if e.is_Integer and action in (None, "evaluate"):
            return handle_integer(e)
        if e.is_Rational and had_decimal and action in (None, "evaluate"):
            fr = sp.Rational(e)
            return {"title": "Zamiana na ułamek zwykły", "answer": [f"{approx_latex(fr, 15)} = {L(fr)}"],
                    "steps": [step("Zapisz ułamek dziesiętny jako ułamek o mianowniku będącym potęgą $10$",
                                   f"\\frac{{{fr.p * (10 ** 0)}}}{{{fr.q}}}"),
                              step("Skróć ułamek", fr)]}
        return handle_arith(e, had_decimal)

    # wyrażenie ze zmiennymi
    if action == "expand":
        val, steps = expand_steps(e)
        title = "Rozwiń wyrażenie"
    elif action == "factor":
        val, steps = factor_steps(e)
        title = "Rozłóż na czynniki"
    else:
        val, steps = simplify_steps(e)
        title = "Uprość wyrażenie"
        if not steps:
            steps = [step("Wyrażenie jest już w najprostszej postaci")]
    res = {"title": title, "steps": steps, "answer": [L(val)]}
    if x is not None and _plottable(evaluate(val), x) and len(ev.free_symbols) == 1:
        res["plot"] = _plot([(evaluate(val), L(val))], x)
    acts = ["simplify", "expand", "factor"]
    if len(ev.free_symbols) >= 1:
        acts += ["solve", "derivative", "integral"]
    if len(ev.free_symbols) == 1:
        acts.append("analyze")
    res["actions"] = acts
    return res


def handle_analyze(f, x, name="f"):
    steps, info = analyze_function(f, x, name)
    res = {"title": "Analiza funkcji", "steps": steps, "answer": [f"{name}({L(x)}) = {L(f)}"]}
    pts = [_pt(z, 0, "miejsce zerowe") for z in info["zeros"] if is_real_value(z)]
    pts += [_pt(c, y, k) for k, c, y in info["extrema"]]
    res["plot"] = _plot([(f, f"{name}({L(x)})")], x, [p for p in pts if p])
    res["actions"] = ["analyze", "derivative", "integral", "inverse", "maclaurin", "solve", "simplify"]
    return res


def _format_solution(sol, x):
    out = {}
    if sol.kind == "none":
        out["answer"] = ["\\text{brak rozwiązań rzeczywistych}"]
        if sol.complex:
            out["approx"] = [f"\\text{{zespolone: }} " + ",\\ ".join(f"{L(x)} = {L(c)}" for c in sorted_solutions(sol.complex))]
    elif sol.kind == "all":
        out["answer"] = [f"{L(x)} \\in \\mathbb{{R}}"]
    elif sol.kind == "general":
        out["answer"] = [f"{L(x)} = {fam_latex(f)}" for f in sol.families] + ["k \\in \\mathbb{Z}"]
        ps = particular_solutions(sol.families)
        if ps:
            out["approx"] = [f"\\text{{w }} \\langle 0, 2\\pi):\\ " + ",\\ ".join(L(p) for p in ps[:12])]
    elif sol.kind == "set":
        out["answer"] = [f"{L(x)} \\in {interval_latex(sol.set)}"]
    else:
        vals = sol.solutions
        if sol.kind == "numeric":
            out["answer"] = [f"{L(x)}_{{{i + 1}}} \\approx {L(v)}" if len(vals) > 1 else f"{L(x)} \\approx {L(v)}"
                             for i, v in enumerate(vals)]
        else:
            ans, approx = _with_approx(vals, x)
            out["answer"] = ans
            if approx:
                out["approx"] = approx
        if sol.domain_note:
            out["note"] = f"Dziedzina: ${sol.domain_note}$"
    return out


REL_TEX = {"=": "=", "<": "<", ">": ">", "<=": "\\leq", ">=": "\\geq", "!=": "\\neq"}
REL_NEG = {"=": "\\neq", "<": "\\geq", ">": "\\leq", "<=": ">", ">=": "<", "!=": "="}


def _calc_value(node):
    """Wartość operatora analizy (suma, całka, granica, pochodna) liczona właściwą metodą."""
    try:
        if isinstance(node, (sp.Sum, sp.Product)):
            v, st = sum_solve(node)
            return (node, []) if (v is sp.nan or v.has(sp.Sum, sp.Product)) else (v, st)
        if isinstance(node, sp.Integral):
            val, st, _ = integral_solve(node)
            return (node, []) if val is None else (val, st)
        if isinstance(node, sp.Limit):
            v, st = limit_solve(node)
            return (node, []) if v is sp.nan else (v, st)
        if isinstance(node, sp.Derivative):
            var, order = node.variable_count[0]
            return derivative_solve(node.expr, var, int(order))
    except Exception:
        traceback.print_exc()
    return node, []


def _side_value(e):
    """Liczy stronę bez niewiadomych. Zwraca (wartość, kroki)."""
    if not (isinstance(e, sp.Basic) and e.has(*CALC_TYPES)):
        return eval_steps(e)
    steps, mapping = [], {}
    for node in sp.preorder_traversal(e):
        if isinstance(node, CALC_TYPES) and not any(m.has(node) for m in mapping):
            v, st = _calc_value(node)
            mapping[node] = v
            steps.append(step(f"Oblicz ${L(node)}$", f"{L(node)} = {L(v)}", st))
    rest = e.xreplace(mapping)
    if rest.has(*CALC_TYPES):
        return evaluate(rest), steps
    if rest != e and len(mapping) == 1 and list(mapping)[0] == e:
        return evaluate(rest), steps
    val, st2 = eval_steps(rest)
    if st2:
        steps.append(step("Dokończ obliczenia", val, st2))
    return val, steps


def _mp_eval(e):
    """Wartość numeryczna (50 cyfr) i szacowany błąd. Sumy/iloczyny/całki liczone przez mpmath z oceną błędu."""
    import mpmath
    err = mpmath.mpf(0)
    mapping = {}
    with mpmath.workdps(50):
        for node in sp.preorder_traversal(e):
            if not isinstance(node, CALC_TYPES) or any(m.has(node) for m in mapping):
                continue
            if node.free_symbols:
                raise ValueError("free")
            if isinstance(node, (sp.Sum, sp.Product)) and len(node.limits) == 1:
                k, a, b = node.limits[0]
                f = sp.lambdify(k, node.function, "mpmath")
                lo = mpmath.mpf(int(a)) if a.is_Integer else (-mpmath.inf if a == -sp.oo else None)
                hi = mpmath.mpf(int(b)) if b.is_Integer else (mpmath.inf if b == sp.oo else None)
                if lo is None or hi is None:
                    raise ValueError("limits")
                op_ = mpmath.nsum if isinstance(node, sp.Sum) else mpmath.nprod
                v = op_(f, [lo, hi], method="r+s")
                if hi == mpmath.inf or lo == -mpmath.inf:
                    # błąd szacujemy różnicą dwóch niezależnych metod przyspieszania zbieżności
                    try:
                        v2 = op_(f, [lo, hi], method="e")
                    except Exception:
                        v2 = op_(f, [lo, hi], method="l")
                    er = abs(v - v2)
                else:
                    er = 0
            elif isinstance(node, sp.Integral) and len(node.limits) == 1 and len(node.limits[0]) == 3:
                k, a, b = node.limits[0]
                f = sp.lambdify(k, node.function, "mpmath")
                def _end(x):
                    if x == sp.oo:
                        return mpmath.inf
                    if x == -sp.oo:
                        return -mpmath.inf
                    return mpmath.mpf(str(sp.N(x, 55)))
                v, er = mpmath.quad(f, [_end(a), _end(b)], error=True)
            else:
                v, er = sp.N(node, 50), 0
            mapping[node] = sp.Float(mpmath.re(v), 50) + sp.I * sp.Float(mpmath.im(v), 50) \
                if isinstance(v, mpmath.mpc) else sp.Float(v, 50) if not isinstance(v, sp.Basic) else v
            err += abs(er)
    rest = e.xreplace(mapping)
    val = sp.N(rest, 50)
    # propagacja błędu: zakładamy, że wyrażenie nie wzmacnia go więcej niż 1000×
    return val, float(err) * (1 if not mapping else 1000)


def _num(e, orig):
    """(wartość numeryczna, szacowany błąd) albo (None, None)."""
    try:
        src = e if not e.has(*CALC_TYPES) else evaluate(orig)
        v, err = _mp_eval(src)
        if v.is_number and v.is_finite is not False and not v.has(*CALC_TYPES):
            return v, err
    except Exception:
        pass
    return None, None


def _decide(lv, rv, lhs, rhs, op):
    """Rozstrzyga relację między liczbami. Zwraca (True/False/None, 'exact'|'numeric', lnum, rnum)."""
    exact = not (lv.has(*CALC_TYPES) or rv.has(*CALC_TYPES))
    (lnum, lerr), (rnum, rerr) = _num(lv, lhs), _num(rv, rhs)
    if exact:
        d = sp.simplify(lv - rv)
        zero = True if d == 0 else d.equals(0)
        if op in ("=", "!="):
            if zero is not None:
                return (zero if op == "=" else not zero), "exact", lnum, rnum
        elif zero is True:
            return op in ("<=", ">="), "exact", lnum, rnum
        elif d.is_real and zero is False:
            pos = d.is_positive
            if pos is None:
                dn = sp.N(d, 60)
                pos = bool(dn > 0) if dn.is_real and abs(dn) > 10 ** -40 else None
            if pos is not None:
                return (pos if op in (">", ">=") else not pos), "exact", lnum, rnum
    if lnum is None or rnum is None:
        return None, "numeric", lnum, rnum
    diff = lnum - rnum
    scale = max(1, abs(lnum), abs(rnum))
    err = (lerr or 0) + (rerr or 0)
    tiny = abs(diff) < 10 ** -30 * scale and err < 10 ** -30 * scale
    big = abs(diff) > 10 ** -10 * scale + 100 * err
    if op in ("=", "!="):
        if tiny:
            return op == "=", "numeric", lnum, rnum
        if big:
            return op == "!=", "numeric", lnum, rnum
        return None, "numeric", lnum, rnum
    if not (lnum.is_real and rnum.is_real):
        return None, "numeric", lnum, rnum
    if tiny:
        return (op in ("<=", ">=")), "numeric", lnum, rnum
    if big:
        pos = diff > 0
        return (pos if op in (">", ">=") else not pos), "numeric", lnum, rnum
    return None, "numeric", lnum, rnum


def check_relation(lhs, rhs, op):
    """Sprawdza prawdziwość równości / nierówności bez niewiadomych."""
    lv, lsteps = _side_value(lhs)
    rv, rsteps = _side_value(rhs)
    steps = []
    if lsteps:
        steps.append(step("Oblicz lewą stronę", lv, lsteps))
    if rsteps:
        steps.append(step("Oblicz prawą stronę", rv, rsteps))
    verdict, how, lnum, rnum = _decide(lv, rv, lhs, rhs, op)
    shown = {True: REL_TEX[op], False: REL_NEG[op], None: "\\;?\\;"}[verdict]
    cmp = f"{L(lv)} {shown} {L(rv)}"
    approx = []
    for side, num in ((lv, lnum), (rv, rnum)):
        if num is not None and not side.is_Rational and not side.free_symbols:
            a = approx_latex(num, 15)
            item = f"{L(side)} \\approx {a}" if a else None
            if item and item not in approx:
                approx.append(item)
    if how == "numeric" and lnum is not None and rnum is not None:
        steps.append(step("Wartości nie dało się uprościć symbolicznie — porównaj je numerycznie (50 cyfr znaczących)",
                          f"{approx_latex(lnum, 20) or L(lnum)} \\;\\text{{vs}}\\; {approx_latex(rnum, 20) or L(rnum)}"))
    steps.append(step("Porównaj obie strony", cmp))
    res = {"title": "Sprawdź równość" if op == "=" else "Sprawdź nierówność", "steps": steps,
           "answer": [{True: "\\text{Prawda}", False: "\\text{Fałsz}",
                       None: "\\text{Nie udało się rozstrzygnąć}"}[verdict]]}
    if approx:
        res["approx"] = approx
    if verdict is not None and how == "numeric":
        same = abs(lnum - rnum) < 10 ** -30 * max(1, abs(lnum), abs(rnum))
        res["note"] = ("Obie strony są zgodne numerycznie do ok. 30 cyfr znaczących — wartości nie udało się "
                       "wyprowadzić symbolicznie." if same else
                       f"Wartości wyznaczono numerycznie; różnica wynosi ok. ${approx_latex(abs(lnum - rnum), 6)}$, "
                       "znacznie więcej niż błąd obliczeń.")
    elif verdict is None:
        res["note"] = "Nie udało się obliczyć wartości dokładnie ani wystarczająco precyzyjnie numerycznie."
    return res


def handle_equation(eq, action, func_def=None):
    lhs, rhs = eq.lhs, eq.rhs
    le, re_ = evaluate(lhs), evaluate(rhs)
    free = (le - re_).free_symbols if isinstance(le - re_, sp.Basic) else set()
    if not free:
        return check_relation(lhs, rhs, "=")
    vars_ = sort_vars([s for s in free if isinstance(s, sp.Symbol)])
    # y = f(x) -> analiza funkcji
    if action in (None, "analyze") and isinstance(le, sp.Symbol) and le.name in ("y",) and le not in re_.free_symbols \
            and len(re_.free_symbols) == 1:
        x = list(re_.free_symbols)[0]
        r = handle_analyze(re_, x, "y")
        r["answer"] = [f"y = {L(re_)}"]
        r["actions"] = ["analyze", "solve:" + x.name, "solve:y"]
        return r
    x = vars_[0]
    if action and action.startswith("solve:"):
        x = sp.Symbol(action.split(":")[1])
        if x not in vars_:
            x = vars_[0]
    if action in ("derivative", "integral", "simplify", "expand", "factor"):
        return handle_expression(sp.Add(le, -re_), action, False)
    sol = solve_eq(lhs, rhs, x)
    res = {"title": "Rozwiąż równanie" + (f" względem ${L(x)}$" if len(vars_) > 1 else ""), "steps": sol.steps}
    res.update(_format_solution(sol, x))
    if len(vars_) == 1:
        curves = []
        if _plottable(le, x) or le.is_number:
            curves.append((le, "lewa strona"))
        if (_plottable(re_, x) or re_.is_number) and re_ != 0:
            curves.append((re_, "prawa strona"))
        pts = []
        if sol.kind in ("finite", "numeric"):
            pts = [_pt(v, le.subs(x, v), f"{L(x)} = {L(v)}") for v in sol.solutions if is_real_value(v)]
        elif sol.kind == "general":
            pts = [_pt(v, le.subs(x, v), "") for v in particular_solutions(sol.families)]
        if curves:
            res["plot"] = _plot(curves, x, [p for p in pts if p])
    res["actions"] = ["solve:" + v.name for v in vars_] if len(vars_) > 1 else ["solve"]
    if len(vars_) == 1:
        res["actions"] += ["analyze"]
    return res


def handle_inequality(r, action):
    op = {sp.StrictLessThan: "<", sp.StrictGreaterThan: ">", sp.LessThan: "<=", sp.GreaterThan: ">=",
          sp.Unequality: "!="}[type(r)]
    lhs, rhs = r.lhs, r.rhs
    free = evaluate(lhs - rhs).free_symbols
    if not free:
        return check_relation(lhs, rhs, op)
    if len(free) != 1:
        raise SolveError("Obsługiwane są nierówności z jedną niewiadomą.")
    x = list(free)[0]
    if op == "!=":
        sol = solve_eq(lhs, rhs, x)
        excl = sol.solutions
        return {"title": "Rozwiąż", "steps": sol.steps,
                "answer": [f"{L(x)} \\in \\mathbb{{R}} \\setminus \\left\\{{{', '.join(L(v) for v in excl)}\\right\\}}"]}
    sol = solve_ineq(lhs, op, rhs, x)
    res = {"title": "Rozwiąż nierówność", "steps": sol.steps,
           "answer": [f"{L(x)} \\in {interval_latex(sol.set)}"]}
    try:
        relf = sol.set.as_relational(x)
        res["approx"] = [L(relf).replace("\\wedge", "\\ \\land\\ ").replace("\\vee", "\\ \\lor\\ ")]
    except Exception:
        pass
    le, re_ = evaluate(lhs), evaluate(rhs)
    curves = [(le, "lewa strona")]
    if re_ != 0 or True:
        curves.append((re_, "prawa strona"))
    pts = []
    for b in getattr(sol.set, "boundary", sp.EmptySet):
        if b.is_finite:
            p = _pt(b, le.subs(x, b))
            if p:
                pts.append(p)
    res["plot"] = _plot(curves, x, pts)
    res["actions"] = ["solve"]
    return res


def handle_chain(ch):
    free = set()
    for p in ch.parts:
        free |= evaluate(p).free_symbols
    if len(free) != 1:
        raise SolveError("Obsługiwane są nierówności podwójne z jedną niewiadomą.")
    x = list(free)[0]
    sol = solve_chain(ch.parts, ch.ops, x)
    return {"title": "Rozwiąż nierówność podwójną", "steps": sol.steps,
            "answer": [f"{L(x)} \\in {interval_latex(sol.set)}"]}


def handle_system(stmts):
    if not all(isinstance(s, sp.Eq) for s in stmts):
        # układ nierówności
        free = set()
        for s in stmts:
            free |= evaluate(s.lhs - s.rhs).free_symbols
        if len(free) == 1:
            x = list(free)[0]
            total = sp.S.Reals
            steps = []
            for s in stmts:
                if isinstance(s, sp.Eq):
                    sol = solve_eq(s.lhs, s.rhs, x)
                    st = sp.FiniteSet(*sol.solutions)
                else:
                    op = {sp.StrictLessThan: "<", sp.StrictGreaterThan: ">", sp.LessThan: "<=",
                          sp.GreaterThan: ">="}[type(s)]
                    sol = solve_ineq(s.lhs, op, s.rhs, x)
                    st = sol.set
                steps.append(step(f"Rozwiąż ${L(s, True)}$", f"{L(x)} \\in {interval_latex(st)}", sol.steps))
                total = total.intersect(st)
            steps.append(step("Wyznacz część wspólną", f"{L(x)} \\in {interval_latex(total)}"))
            return {"title": "Układ nierówności", "steps": steps, "answer": [f"{L(x)} \\in {interval_latex(total)}"]}
        raise SolveError("Układy nierówności z wieloma niewiadomymi nie są obsługiwane.")
    r = solve_system(stmts)
    vars_ = r["vars"]
    res = {"title": "Rozwiąż układ równań", "methods": r["methods"], "steps": r["methods"][0]["steps"]}
    sols = r["solutions"]
    if r["status"] == "none" or (not sols and r["status"] == "ok"):
        res["answer"] = ["\\text{układ sprzeczny — brak rozwiązań}"]
    elif r["status"] == "infinite":
        s = sols[0]
        res["answer"] = ["\\text{nieskończenie wiele rozwiązań: }" + ",\\ ".join(f"{L(k)} = {L(v)}" for k, v in s.items())]
    else:
        ans = []
        approx = []
        for s in sols:
            ans.append("\\begin{cases}" + " \\\\ ".join(f"{L(v)} = {L(s.get(v, v))}" for v in vars_) + "\\end{cases}")
            if any(not val.is_Rational and val.is_number for val in s.values()):
                approx.append(",\\ ".join(f"{L(v)} \\approx {approx_latex(s.get(v, v))}" for v in vars_))
        res["answer"] = ans or ["\\text{brak rozwiązań rzeczywistych}"]
        if approx:
            res["approx"] = approx
    # wykres dla 2 zmiennych
    if len(vars_) == 2:
        x, y = vars_
        curves = []
        for e in stmts:
            try:
                ys = sp.solve(sp.Eq(evaluate(e.lhs), evaluate(e.rhs)), y)
                for yy in ys[:2]:
                    if yy.free_symbols <= {x}:
                        curves.append((yy, L(e, True)))
            except Exception:
                pass
        pts = [_pt(s[x], s[y], f"({L(s[x])}, {L(s[y])})") for s in sols if x in s and y in s]
        if curves:
            res["plot"] = _plot(curves, x, [p for p in pts if p])
    return res


# ------------------------------------------------------------------ zadania specjalne (ciągi, odwrotne, Maclaurin, dowody)

_SPACES = [(r"\,", " "), (r"\;", " "), (r"\:", " "), (r"\!", ""), (r"\qquad", " "), (r"\quad", " "), ("\\ ", " "),
           (r"\wedge", ","), (r"\land", ","), (r"\text{ i }", ","), (r"\text{ oraz }", ","), (r"\colon", ",")]
_DOTS = re.compile(r"(\\ldots|\\dots|\\cdots|\.\.\.|…)\s*$")
_SEQ_HEAD = re.compile(r"^\s*(?:\\left\s*)?\(?\s*([a-zA-Z])_\{?\s*n\s*\}?\s*(?:\\right\s*)?\)?\s*=\s*(.*)$", re.S)
_REALS = re.compile(r"(?<![\w}^_])((?:[a-zA-Z](?:_\{?\w+\}?)?\s*,\s*)*[a-zA-Z](?:_\{?\w+\}?)?)\s*\\in\s*\\mathbb\s*\{?\s*R\s*\}?"
                    r"\s*(?:(?:\^|_)\s*\{?\s*(\+|>\s*0)\s*\}?)?\s*(\\setminus\s*\\\{\s*0\s*\\\})?")
_INTERVAL = re.compile(r"([a-zA-Z])\s*\\in\s*(?:\\left\s*)?(\[|\(|\\langle)(.+?)(?:\\right\s*)?(\]|\)|\\rangle)")


def _split_top(s):
    out, depth, cur = [], 0, ""
    for i, ch in enumerate(s):
        if ch in "{([":
            depth += 1
        elif ch in "})]":
            depth -= 1
        if ch == "," and depth <= 0 and not (0 < i < len(s) - 1 and s[i - 1].isdigit() and s[i + 1].isdigit()):
            out.append(cur)
            cur = ""
        else:
            cur += ch
    out.append(cur)
    return [p.strip() for p in out if p.strip()]


def _ev(stmt):
    if isinstance(stmt, Chain):
        return Chain([evaluate(p) for p in stmt.parts], stmt.ops)
    if isinstance(stmt, sp.core.relational.Relational):
        return stmt.func(evaluate(stmt.lhs), evaluate(stmt.rhs))
    return evaluate(stmt)


def _one(src):
    st = parse(src).statements
    if len(st) != 1:
        raise SolveError("Nie rozumiem fragmentu „" + src + "”.")
    return _ev(st[0])


def _conditions(src):
    """Oddziel warunki (x∈…, a,b∈ℝ₊, x≠y, y₀=…, ε=…) od głównego wyrażenia."""
    s = src
    for a, b in _SPACES:
        s = s.replace(a, b)
    s = re.sub(r"\\text\{\s*(dla|gdzie|przy|i|oraz|gdy)\s*\}", ",", s)
    conds, pos, params, raw = [], set(), {}, []
    dom = None

    def reals(m):
        names = [v.strip() for v in m.group(1).split(",")]
        for v in names:
            sym = sp.Symbol(v)
            if m.group(2):
                pos.add(sym)
            if m.group(3):
                conds.append(sp.Ne(sym, 0))
        return ","

    def interval(m):
        nonlocal dom
        ends = _split_top(m.group(3))
        if len(ends) != 2:
            ends = m.group(3).split(";")
        if len(ends) != 2:
            return m.group(0)
        a, b = (_one(e) for e in ends)
        lo_open = m.group(2) != "[" and m.group(2) != "\\langle" or a in (-sp.oo, sp.oo)
        hi_open = m.group(4) != "]" and m.group(4) != "\\rangle" or b in (-sp.oo, sp.oo)
        if m.group(2) == "\\langle":
            lo_open = a == -sp.oo
        if m.group(4) == "\\rangle":
            hi_open = b == sp.oo
        dom = sp.Interval(a, b, lo_open, hi_open)
        v = sp.Symbol(m.group(1))
        if a.is_finite:
            conds.append(sp.StrictGreaterThan(v, a) if lo_open else sp.GreaterThan(v, a))
        if b.is_finite:
            conds.append(sp.StrictLessThan(v, b) if hi_open else sp.LessThan(v, b))
        return ","

    s = _REALS.sub(reals, s)
    s = _INTERVAL.sub(interval, s)
    pieces = _split_top(s)
    if not pieces:
        raise SolveError("Wpisz wyrażenie.")
    main, rest = pieces[0], pieces[1:]
    pending = []
    for p in rest:
        if re.fullmatch(r"[a-zA-Z](_\{?\w+\}?)?", p):
            pending.append(sp.Symbol(p))
            continue
        st = _one(p)
        raw.append(st)
        if isinstance(st, sp.Eq) and isinstance(st.lhs, sp.Symbol) and st.lhs.name in ("y_0", "y0", "y_{0}"):
            params["y0"] = st.rhs
        elif isinstance(st, sp.Eq) and isinstance(st.lhs, sp.Symbol) and st.lhs.name in ("varepsilon", "epsilon"):
            params["eps"] = st.rhs
        elif isinstance(st, Chain):
            ops = {"<": sp.StrictLessThan, ">": sp.StrictGreaterThan, "<=": sp.LessThan, ">=": sp.GreaterThan,
                   "!=": sp.Ne, "=": sp.Eq}
            for k, op in enumerate(st.ops):
                conds.append(ops[op](st.parts[k], st.parts[k + 1]))
        elif isinstance(st, sp.core.relational.Relational):
            if isinstance(st, sp.StrictGreaterThan) and isinstance(st.lhs, sp.Symbol) and st.rhs == 0:
                pos.add(st.lhs)
                pos.update(pending)
            elif isinstance(st, sp.StrictLessThan) and isinstance(st.rhs, sp.Symbol) and st.lhs == 0:
                pos.add(st.rhs)
                pos.update(pending)
            else:
                conds.append(st)
            pending = []
        else:
            raise SolveError("Nie rozumiem warunku „" + p + "”.")
    return main, conds, pos, dom, params, raw


def _seq_terms(body):
    for a, b in _SPACES[:7]:
        body = body.replace(a, b)
    had_dots = bool(_DOTS.search(body))
    body = _DOTS.sub("", body).strip().rstrip(",").strip()
    items = [t.strip() for t in body.split(",") if t.strip()]
    if len(items) < 4 and not (had_dots and len(items) >= 3):
        return None
    vals = []
    for it in items:
        try:
            v = sp.nsimplify(_one(it))
        except Exception:
            return None
        if not (isinstance(v, sp.Expr) and v.is_number):
            return None
        vals.append(v)
    return vals


def _special(src, action):
    s0 = src.strip()
    # ---- ciąg: wyrazy → wzór ogólny; a_n = … → monotoniczność, ograniczoność, granica
    m = _SEQ_HEAD.match(s0)
    name, body = (m.group(1), m.group(2)) if m else ("a", s0)
    terms = _seq_terms(body)
    if terms is not None:
        from .sequences import guess_formula
        f, steps, alts = guess_formula(terms)
        nn = sp.Symbol("n")
        ans = [f"{name}_n = {L(f)}"] + [f"{name}_n = {L(a)}" for a in alts]
        return {"title": "Wzór ogólny ciągu", "steps": steps, "answer": ans,
                "interpretation": f"({name}_n) = " + ",\\ ".join(L(t) for t in terms) + ",\\ \\ldots"}
    n = sp.Symbol("n")
    if (m or action == "sequence") and "," not in body:
        e = _one(body)
        if isinstance(e, sp.Expr) and n in e.free_symbols and e.free_symbols == {n}:
            from .sequences import analyze_sequence
            res = analyze_sequence(e, n, name)
            res["interpretation"] = f"{name}_n = {L(e)}"
            return res
    has_cond = bool(re.search(r",|\\in\b|\\wedge|\\land|\\approx|\\varepsilon|\\epsilon", s0))
    if not has_cond and action not in ("inverse", "maclaurin", "prove"):
        try:
            st = parse(s0).statements
        except Exception:
            return None
        if not (len(st) == 1 and isinstance(st[0], sp.core.relational.Relational)
                and not isinstance(st[0], (sp.Eq, sp.Ne))):
            return None
        if len(st[0].free_symbols) < 2:
            return None
        r = _ev(st[0])
        if not isinstance(r, sp.core.relational.Relational) or len(r.free_symbols) < 2:
            return None
        from .proofs import prove_inequality
        res = prove_inequality(r)
        res["interpretation"] = L(r)
        return res
    main, conds, pos, dom, params, raw = _conditions(s0)
    # ---- dokładność przybliżenia f ≈ g na przedziale
    if "\\approx" in main:
        from .taylor import accuracy
        fl, gl = main.split("\\approx", 1)
        f, g = _one(fl), _one(gl)
        x = main_var(f) or main_var(g) or sp.Symbol("x")
        cond = next((c for c in raw if isinstance(c, (Chain, sp.core.relational.Relational))), None)
        if cond is None:
            raise SolveError("Podaj przedział, np. $\\tan x \\approx x,\\ |x| \\le \\frac{\\pi}{12}$.")
        res = accuracy(f, g, x, cond)
        res["plot"] = _plot([(f, L(f)), (g, L(g))], x, xr=res.pop("plot_range"))
        res.pop("plot_curves", None)
        res["interpretation"] = f"{L(f)} \\approx {L(g)},\\ " + ",\\ ".join(_interp(c) for c in raw)
        return res
    # ---- wartość z zadaną dokładnością
    if "eps" in params:
        from .taylor import approx_value
        e = _one(main)
        res = approx_value(e, sp.nsimplify(params["eps"]))
        res["interpretation"] = f"{L(e)},\\ \\varepsilon = {L(params['eps'])}"
        return res
    parsed = parse(main)
    if len(parsed.statements) != 1:
        return None
    stmt = _ev(parsed.statements[0])
    if parsed.func_def:
        fname, var = parsed.func_def
        x = sp.Symbol(var)
        f = stmt.lhs if isinstance(stmt, sp.Eq) else stmt
        if "y0" in params:
            from .inverse import inverse_derivative
            res = inverse_derivative(f, x, params["y0"], fname)
            res["interpretation"] = f"{fname}({var}) = {L(f)},\\ y_0 = {L(params['y0'])}"
            return res
        if action == "inverse":
            from .inverse import inverse_function
            res = inverse_function(f, x, dom, fname)
            for k in ("_finv", "_rng", "_dom"):
                res.pop(k, None)
            res["interpretation"] = f"{fname}({var}) = {L(f)}" + (f",\\ {var} \\in {interval_latex(dom)}" if dom is not None else "")
            res["actions"] = ["analyze", "derivative", "maclaurin"]
            return res
        if action == "maclaurin":
            return _maclaurin_res(f, x)
        return None
    if isinstance(stmt, sp.Expr) and action in ("inverse", "maclaurin"):
        x = main_var(stmt)
        if x is None or len(stmt.free_symbols - {sp.Symbol("a")}) > 1:
            raise SolveError("Potrzebna jest funkcja jednej zmiennej.")
        if action == "maclaurin":
            return _maclaurin_res(stmt, x)
        from .inverse import inverse_function
        res = inverse_function(stmt, x, dom)
        for k in ("_finv", "_rng", "_dom"):
            res.pop(k, None)
        res["interpretation"] = f"f({L(x)}) = {L(stmt)}"
        return res
    if isinstance(stmt, sp.core.relational.Relational) and not isinstance(stmt, (sp.Eq, sp.Ne)):
        free = stmt.lhs.free_symbols | stmt.rhs.free_symbols
        is_proof = (action == "prove" or len(free) > 1 or pos
                    or any(isinstance(c, (sp.Ne, sp.Eq)) for c in conds) or bool(re.search(r"\\in\b", s0)))
        if not is_proof:
            return None
        from .proofs import prove_inequality
        eqs = [c for c in raw if isinstance(c, sp.Eq)]
        res = prove_inequality(stmt, conds + eqs, pos)
        hyp = [L(c) for c in conds + eqs] + ([", ".join(L(v) for v in sort_vars(pos)) + " > 0"] if pos else [])
        res["interpretation"] = L(stmt) + (",\\quad " + ",\\ ".join(hyp) if hyp else "")
        return res
    return None


def _maclaurin_res(f, x):
    from .taylor import maclaurin
    res = maclaurin(f, x)
    curves = res.pop("plot_curves", None)
    if curves and f.free_symbols == {x}:
        res["plot"] = _plot(curves, x, xr=(-3, 3))
    res["interpretation"] = f"f({L(x)}) = {L(f)}"
    return res


# ------------------------------------------------------------------ główne wejście

def solve_request(latex: str, action: str | None = None, text_mode: bool = False) -> dict:
    try:
        src = latex
        src = re.sub(r"\s*z\s+dok[łl]adno[śs]ci[ąa]\s*(do\s*)?", r", \\varepsilon=", src)
        if text_mode:
            src, kw = strip_keywords(src)
            action = action or kw
            if looks_like_words(src):
                return {"ok": False, "natural": True,
                        "error": "To wygląda na pytanie w języku naturalnym, a nie na wyrażenie matematyczne. "
                                 "Takie pytania obsługuje Wolfram|Alpha — ustaw klucz WOLFRAM_APPID (patrz README)."}
        special = _special(src, action)
        if special is not None:
            special["ok"] = True
            special["actions"] = _actions(special.get("actions", []))
            special["action"] = action
            return special
        parsed = parse(src)
        stmts = parsed.statements
        if len(stmts) > 1:
            res = handle_system(stmts)
        else:
            s = stmts[0]
            if isinstance(s, DetMarker):
                d, st = det_steps(s.matrix)
                res = {"title": "Wyznacznik", "steps": st, "answer": [f"{ML(s.matrix, 'vmatrix')} = {L(d)}"]}
            elif isinstance(s, sp.MatrixBase):
                if src.count("\\begin{") > 1 or re.search(r"\^\{?(-1|T)\}?", src):
                    res = {"title": "Działania na macierzach", "answer": [ML(s)],
                           "steps": [step("Wykonaj działania na macierzach (mnożenie: wiersz × kolumna)", ML(s))]}
                else:
                    res = matrix_solve(s)
            elif isinstance(s, Chain):
                res = handle_chain(s)
            elif isinstance(s, sp.Eq):
                if parsed.func_def:
                    name, var = parsed.func_def
                    fx = evaluate(s.lhs)  # f(x)= zostało obcięte, więc s to cała reszta
                    res = handle_analyze(fx, sp.Symbol(var), name)
                else:
                    res = handle_equation(s, action)
            elif isinstance(s, sp.core.relational.Relational):
                res = handle_inequality(s, action)
            else:
                if parsed.func_def:
                    name, var = parsed.func_def
                    if action in (None, "analyze"):
                        res = handle_analyze(evaluate(s), sp.Symbol(var), name)
                    else:
                        res = handle_expression(s, action, parsed.had_decimal)
                else:
                    res = handle_expression(s, action, parsed.had_decimal)
            res["interpretation"] = _interp(s)
        if len(stmts) > 1:
            res["interpretation"] = "\\begin{cases}" + " \\\\ ".join(_interp(s) for s in stmts) + "\\end{cases}"
        res["ok"] = True
        res["actions"] = _actions(res.get("actions", []))
        res["action"] = action
        return res
    except SolveError as e:
        return {"ok": False, "error": str(e)}
    except RecursionError:
        return {"ok": False, "error": "Wyrażenie jest zbyt złożone."}
    except Exception as e:  # noqa
        traceback.print_exc()
        return {"ok": False, "error": f"Nie udało się rozwiązać tego zadania ({type(e).__name__})."}


def pods_request(latex: str, action: str | None = None, text_mode: bool = False) -> dict:
    """Dodatkowe informacje — liczone osobno, żeby nie spowalniać głównej odpowiedzi."""
    pods = []
    try:
        src = latex
        if text_mode:
            src, _ = strip_keywords(latex)
        parsed = parse(src)
        stmts = parsed.statements
        if len(stmts) != 1:
            return {"ok": True, "pods": []}
        s = stmts[0]
        if isinstance(s, sp.MatrixBase):
            return {"ok": True, "pods": matrix_info(s)}
        if isinstance(s, DetMarker):
            return {"ok": True, "pods": matrix_info(s.matrix)}
        if isinstance(s, Chain):
            return {"ok": True, "pods": []}
        if isinstance(s, sp.core.relational.Relational):
            e = evaluate(s.lhs - s.rhs)
            x = main_var(e)
            if isinstance(s, sp.Eq) and x is not None and len(e.free_symbols) == 1:
                try:
                    cs = sp.solveset(e, x, sp.S.Complexes)
                    if isinstance(cs, sp.FiniteSet) and any(not is_real_value(c) for c in cs):
                        pods.append({"title": "Rozwiązania zespolone",
                                     "latex": ",\\ ".join(f"{L(x)} = {L(c)}" for c in sorted_solutions(list(cs)))})
                except Exception:
                    pass
                f = sp.factor(e) if e.is_rational_function(x) else e
                if f != e and len(sp.Mul.make_args(f)) > 1:
                    pods.append({"title": "Postać iloczynowa", "latex": f"{L(f)} = 0"})
            if x is not None and len(e.free_symbols) > 1 and isinstance(s, sp.Eq):
                for v in sort_vars(e.free_symbols)[1:4]:
                    try:
                        sv = sp.solve(e, v)
                        if sv:
                            pods.append({"title": f"Rozwiązanie względem ${L(v)}$",
                                         "latex": ",\\ ".join(f"{L(v)} = {L(z)}" for z in sv[:3]),
                                         "action": "solve:" + v.name})
                    except Exception:
                        pass
            return {"ok": True, "pods": pods}
        e = evaluate(s)
        if isinstance(e, sp.Basic) and e.has(*CALC_TYPES):
            try:
                v = e.doit()
                if v.is_number:
                    a = approx_latex(v, 20)
                    if a:
                        pods.append({"title": "Przybliżenie dziesiętne", "latex": a})
            except Exception:
                pass
            return {"ok": True, "pods": pods}
        if not e.free_symbols:
            v = sp.nsimplify(e) if e.has(sp.Float) else e
            if v.is_number:
                a = approx_latex(v, 30)
                if a:
                    pods.append({"title": "Przybliżenie dziesiętne (30 cyfr)", "latex": a})
                if v.is_Integer:
                    pods += integer_info(int(v))
                elif v.is_Rational:
                    p, q = int(v.p), int(v.q)
                    if abs(p) > q:
                        whole = int(p / q)
                        rest = abs(p - whole * q)
                        pods.append({"title": "Liczba mieszana", "latex": f"{whole}\\tfrac{{{rest}}}{{{q}}}"})
                    pods.append({"title": "Procent", "latex": f"{approx_latex(v * 100, 10)}\\%"})
                    pods.append({"title": "Odwrotność", "latex": L(1 / v)})
                elif v.is_real:
                    if abs(v) > 0:
                        pods.append({"title": "Notacja naukowa", "latex": _sci(v)})
                    cf = None
                    try:
                        cf = sp.continued_fraction_iterator(v)
                        terms = [next(cf) for _ in range(8)]
                        pods.append({"title": "Ułamek łańcuchowy", "latex": "[" + "; ".join(map(str, terms[:1])) +
                                     "; " + ", ".join(map(str, terms[1:])) + ", \\ldots]"})
                    except Exception:
                        pass
                    if sp.N(v) > 0:
                        pods.append({"title": "Logarytm naturalny", "latex": f"\\ln = {approx_latex(sp.log(v), 12)}"})
                else:
                    try:
                        pods.append({"title": "Postać trygonometryczna",
                                     "latex": f"|z| = {L(sp.Abs(v))},\\ \\arg z = {L(sp.arg(v))}"})
                        pods.append({"title": "Część rzeczywista i urojona",
                                     "latex": f"\\operatorname{{Re}} = {L(sp.re(v))},\\ \\operatorname{{Im}} = {L(sp.im(v))}"})
                    except Exception:
                        pass
            return {"ok": True, "pods": pods}
        x = main_var(e)
        if len(e.free_symbols) == 1:
            pods += expression_pods(e, x)
        else:
            for name, fn in (("Postać rozwinięta", sp.expand), ("Postać iloczynowa", sp.factor)):
                try:
                    v = fn(e)
                    if v != e:
                        pods.append({"title": name, "latex": L(v)})
                except Exception:
                    pass
            pods.append({"title": "Pochodne cząstkowe", "latex": " \\\\ ".join(
                f"\\frac{{\\partial}}{{\\partial {L(v)}}} = {L(sp.diff(e, v))}" for v in sort_vars(e.free_symbols)[:4])})
        return {"ok": True, "pods": pods}
    except SolveError:
        return {"ok": True, "pods": []}
    except Exception:
        traceback.print_exc()
        return {"ok": True, "pods": pods}


def _sci(v):
    f = float(sp.N(v))
    if f == 0:
        return "0"
    s = f"{f:.10e}"
    m, ex = s.split("e")
    m = m.rstrip("0").rstrip(".")
    return f"{m} \\cdot 10^{{{int(ex)}}}"
