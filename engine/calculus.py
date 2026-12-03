"""Pochodne, całki, granice i sumy — z krokami."""
from __future__ import annotations

import sympy as sp
from sympy.integrals.manualintegrate import integral_steps

from .util import L, step, evaluate, approx_latex


def dd(x, f):
    return f"\\frac{{d}}{{d{L(x)}}}\\left[{L(f)}\\right]"


# ============================================================ pochodne

ELEM = {
    sp.sin: (lambda u: sp.cos(u), "(\\sin u)' = \\cos u"),
    sp.cos: (lambda u: -sp.sin(u), "(\\cos u)' = -\\sin u"),
    sp.tan: (lambda u: 1 / sp.cos(u) ** 2, "(\\operatorname{tg} u)' = \\frac{1}{\\cos^2 u}"),
    sp.cot: (lambda u: -1 / sp.sin(u) ** 2, "(\\operatorname{ctg} u)' = -\\frac{1}{\\sin^2 u}"),
    sp.sec: (lambda u: sp.sec(u) * sp.tan(u), "(\\sec u)' = \\sec u \\operatorname{tg} u"),
    sp.csc: (lambda u: -sp.csc(u) * sp.cot(u), "(\\csc u)' = -\\csc u \\operatorname{ctg} u"),
    sp.asin: (lambda u: 1 / sp.sqrt(1 - u ** 2), "(\\arcsin u)' = \\frac{1}{\\sqrt{1-u^2}}"),
    sp.acos: (lambda u: -1 / sp.sqrt(1 - u ** 2), "(\\arccos u)' = -\\frac{1}{\\sqrt{1-u^2}}"),
    sp.atan: (lambda u: 1 / (1 + u ** 2), "(\\operatorname{arctg} u)' = \\frac{1}{1+u^2}"),
    sp.acot: (lambda u: -1 / (1 + u ** 2), "(\\operatorname{arcctg} u)' = -\\frac{1}{1+u^2}"),
    sp.sinh: (lambda u: sp.cosh(u), "(\\sinh u)' = \\cosh u"),
    sp.cosh: (lambda u: sp.sinh(u), "(\\cosh u)' = \\sinh u"),
    sp.tanh: (lambda u: 1 / sp.cosh(u) ** 2, "(\\tanh u)' = \\frac{1}{\\cosh^2 u}"),
    sp.exp: (lambda u: sp.exp(u), "(e^u)' = e^u"),
    sp.log: (lambda u: 1 / u, "(\\ln u)' = \\frac{1}{u}"),
    sp.Abs: (lambda u: u / sp.Abs(u), "(|u|)' = \\frac{u}{|u|}"),
}


def diff_steps(f, x):
    """Zwraca (pochodna, krok)."""
    f = sp.sympify(f)
    if not f.has(x):
        return sp.Integer(0), step("Pochodna stałej jest równa $0$", f"{dd(x, f)} = 0")
    if f == x:
        return sp.Integer(1), step(f"Pochodna ${L(x)}$ jest równa $1$", f"{dd(x, f)} = 1")

    if f.is_Add:
        parts = [diff_steps(t, x) for t in f.args]
        res = sp.Add(*[p[0] for p in parts])
        split = " + ".join(dd(x, t) for t in f.args)
        return res, step("Pochodna sumy jest sumą pochodnych", f"{dd(x, f)} = {split} = {L(res)}",
                         [p[1] for p in parts])

    if f.is_Mul:
        c, g = f.as_independent(x, as_Add=False)
        if c != 1:
            dg, sg = diff_steps(g, x)
            res = c * dg
            return res, step("Wyłącz stałą przed pochodną: $(c\\cdot f)' = c \\cdot f'$",
                             f"{dd(x, f)} = {L(c)} \\cdot {dd(x, g)} = {L(res)}", [sg])
        num, den = sp.fraction(f)
        if den.has(x) and den != 1 and num != 1:
            dn, sn = diff_steps(num, x)
            dden, sd = diff_steps(den, x)
            res = (dn * den - num * dden) / den ** 2
            return res, step("Reguła ilorazu: $\\left(\\frac{f}{g}\\right)' = \\frac{f'g - fg'}{g^2}$",
                             f"{dd(x, f)} = \\frac{{\\left({L(dn)}\\right)\\left({L(den)}\\right) - "
                             f"\\left({L(num)}\\right)\\left({L(dden)}\\right)}}{{\\left({L(den)}\\right)^2}}",
                             [sn, sd])
        args = list(f.args)
        u = args[0]
        v = sp.Mul(*args[1:])
        du, su = diff_steps(u, x)
        dv, sv = diff_steps(v, x)
        res = du * v + u * dv
        return res, step("Reguła iloczynu: $(f \\cdot g)' = f' g + f g'$",
                         f"{dd(x, f)} = \\left({L(du)}\\right) \\cdot {L(v)} + {L(u)} \\cdot \\left({L(dv)}\\right)",
                         [su, sv])

    if f.is_Pow:
        b, e = f.args
        if not e.has(x):
            if b == x:
                res = e * x ** (e - 1)
                return res, step("Wzór na pochodną potęgi: $(x^n)' = n x^{n-1}$",
                                 f"{dd(x, f)} = {L(e)} \\cdot {L(x)}^{{{L(e - 1)}}} = {L(res)}")
            db, sb = diff_steps(b, x)
            outer = e * b ** (e - 1)
            res = outer * db
            return res, step("Reguła łańcuchowa z pochodną potęgi: $(u^n)' = n u^{n-1} \\cdot u'$",
                             f"{dd(x, f)} = {L(e)}\\left({L(b)}\\right)^{{{L(e - 1)}}} \\cdot {dd(x, b)} = {L(res)}",
                             [sb])
        if not b.has(x):
            de, se = diff_steps(e, x)
            res = f * sp.log(b) * de
            sub = [se] if e != x else []
            return res, step("Pochodna funkcji wykładniczej: $(a^u)' = a^u \\ln a \\cdot u'$",
                             f"{dd(x, f)} = {L(f)} \\ln {L(b)} \\cdot {dd(x, e)} = {L(res)}", sub)
        res = sp.diff(f, x)
        return res, step("Różniczkowanie logarytmiczne: $f = e^{g \\ln h}$", f"{dd(x, f)} = {L(res)}")

    if isinstance(f, sp.log) and len(f.args) == 1 or type(f) in ELEM:
        func = type(f)
        u = f.args[0]
        outer_fn, rule = ELEM[func]
        outer = outer_fn(u)
        if u == x:
            return outer, step(f"Pochodna funkcji elementarnej: ${rule}$", f"{dd(x, f)} = {L(outer)}")
        du, su = diff_steps(u, x)
        res = outer * du
        return res, step(f"Reguła łańcuchowa: $(f(u))' = f'(u) \\cdot u'$, gdzie ${rule}$",
                         f"{dd(x, f)} = {L(outer)} \\cdot {dd(x, u)} = {L(res)}", [su])

    res = sp.diff(f, x)
    return res, step("Oblicz pochodną", f"{dd(x, f)} = {L(res)}")


def _cot(e):
    try:
        return e.replace(lambda p: p.is_Pow and p.exp == -1 and isinstance(p.base, sp.tan),
                         lambda p: sp.cot(p.base.args[0]))
    except Exception:
        return e


def _simplest(e):
    cands = [e]
    for fn in (sp.simplify, sp.factor, sp.together, sp.expand, sp.cancel):
        try:
            cands.append(_cot(fn(e)))
        except Exception:
            pass
    return min(cands, key=lambda c: (sp.count_ops(c), len(str(c))))


def derivative_solve(f, x, order=1):
    f = evaluate(f)
    steps = []
    cur = f
    for k in range(1, order + 1):
        res, st = diff_steps(cur, x)
        if order > 1:
            steps.append(step(f"Pochodna rzędu ${k}$", f"{L(res)}", [st]))
        else:
            # pokaż najwyższy poziom rozbity na kroki
            steps.append(step(st["text"], st.get("latex"), st.get("substeps")))
        simp = _simplest(res)
        if L(simp) != L(res):
            steps.append(step("Uprość wynik", simp))
        cur = simp
    return cur, steps


# ============================================================ całki

INT_TEXT = {
    "ConstantRule": "Całka ze stałej: $\\int a\\,dx = ax$",
    "PowerRule": "Wzór na całkę z potęgi: $\\int x^n\\,dx = \\frac{x^{n+1}}{n+1}$",
    "ConstantTimesRule": "Wyłącz stałą przed całkę",
    "AddRule": "Całka sumy jest sumą całek",
    "ExpRule": "Całka z funkcji wykładniczej: $\\int a^x\\,dx = \\frac{a^x}{\\ln a}$",
    "ReciprocalRule": "Całka z $\\frac{1}{x}$: $\\int \\frac{1}{x}\\,dx = \\ln|x|$",
    "SinRule": "$\\int \\sin x\\,dx = -\\cos x$",
    "CosRule": "$\\int \\cos x\\,dx = \\sin x$",
    "Sec2Rule": "$\\int \\frac{1}{\\cos^2 x}\\,dx = \\operatorname{tg} x$",
    "Csc2Rule": "$\\int \\frac{1}{\\sin^2 x}\\,dx = -\\operatorname{ctg} x$",
    "SecTanRule": "$\\int \\sec x \\operatorname{tg} x\\,dx = \\sec x$",
    "CscCotRule": "$\\int \\csc x \\operatorname{ctg} x\\,dx = -\\csc x$",
    "ArctanRule": "Całka typu $\\int \\frac{dx}{a^2 + x^2} = \\frac{1}{a}\\operatorname{arctg}\\frac{x}{a}$",
    "ArcsinRule": "$\\int \\frac{dx}{\\sqrt{1 - x^2}} = \\arcsin x$",
    "ArcsinhRule": "$\\int \\frac{dx}{\\sqrt{1 + x^2}} = \\operatorname{arsinh} x$",
    "SinhRule": "$\\int \\sinh x\\,dx = \\cosh x$",
    "CoshRule": "$\\int \\cosh x\\,dx = \\sinh x$",
    "CyclicPartsRule": "Całkowanie przez części (całka „cykliczna” — po dwóch krokach wraca całka wyjściowa)",
    "TrigSubstitutionRule": "Podstawienie trygonometryczne",
    "DerivativeRule": "Całka z pochodnej",
    "PiecewiseRule": "Całkuj przedziałami",
    "CompleteSquareRule": "Uzupełnij do pełnego kwadratu",
    "NestedPowRule": "Całka z potęgi złożonej",
    "ErfRule": "Całka prowadząca do funkcji błędu $\\operatorname{erf}$",
    "EiRule": "Całka prowadząca do funkcji całkowo-wykładniczej $\\operatorname{Ei}$",
    "SiRule": "Całka prowadząca do sinusa całkowego $\\operatorname{Si}$",
    "CiRule": "Całka prowadząca do cosinusa całkowego $\\operatorname{Ci}$",
    "LiRule": "Całka prowadząca do logarytmu całkowego $\\operatorname{li}$",
    "ReciprocalSqrtQuadraticRule": "Całka typu $\\int \\frac{dx}{\\sqrt{ax^2+bx+c}}$",
    "SqrtQuadraticRule": "Całka typu $\\int \\sqrt{ax^2+bx+c}\\,dx$",
}


def ii(f, x):
    return f"\\int {L(f)}\\,d{L(x)}"


def _rule_children(rule):
    out = []
    for name in getattr(rule, "__dataclass_fields__", {}):
        if name in ("integrand", "variable"):
            continue
        v = getattr(rule, name)
        if hasattr(v, "eval") and hasattr(v, "integrand"):
            out.append(v)
        elif isinstance(v, (list, tuple)):
            for it in v:
                if hasattr(it, "eval") and hasattr(it, "integrand"):
                    out.append(it)
                elif isinstance(it, tuple):
                    out += [z for z in it if hasattr(z, "eval") and hasattr(z, "integrand")]
    return out


def has_dontknow(rule):
    if type(rule).__name__ == "DontKnowRule":
        return True
    if type(rule).__name__ == "AlternativeRule":
        return all(has_dontknow(a) for a in rule.alternatives)
    return any(has_dontknow(c) for c in _rule_children(rule))


def rule_to_step(rule, depth=0):
    name = type(rule).__name__
    if name == "AlternativeRule":
        for alt in rule.alternatives:
            if not has_dontknow(alt):
                return rule_to_step(alt, depth)
        return rule_to_step(rule.alternatives[0], depth)
    f, x = rule.integrand, rule.variable
    try:
        res = rule.eval()
    except Exception:
        res = sp.integrate(f, x)
    eq = f"{ii(f, x)} = {L(res)}"
    if depth > 12:
        return step("Oblicz całkę", eq)
    if name == "URule":
        u = rule.u_var
        text = f"Zastosuj podstawienie ${L(u)} = {L(rule.u_func)}$, $\\ d{L(u)} = {L(sp.diff(rule.u_func, x))}\\,d{L(x)}$"
        sub = rule_to_step(rule.substep, depth + 1)
        back = step("Wróć do zmiennej " + f"${L(x)}$", f"{L(res)}")
        return step(text, eq, [sub, back])
    if name == "PartsRule":
        text = (f"Całkowanie przez części: $\\int u\\,dv = uv - \\int v\\,du$, gdzie "
                f"$u = {L(rule.u)}$, $dv = {L(rule.dv)}\\,d{L(x)}$")
        subs = []
        try:
            v = rule.v_step.eval()
            subs.append(step(f"Oblicz $v = \\int dv$", f"v = {ii(rule.dv, x)} = {L(v)}",
                             [rule_to_step(rule.v_step, depth + 1)]))
            du = sp.diff(rule.u, x)
            subs.append(step("Oblicz $du$", f"du = {L(du)}\\,d{L(x)}"))
            subs.append(step("Podstaw do wzoru", f"{L(rule.u * v)} - {ii(v * du, x)}"))
        except Exception:
            pass
        if rule.second_step is not None:
            subs.append(rule_to_step(rule.second_step, depth + 1))
        return step(text, eq, subs)
    if name == "RewriteRule":
        rw = rule.rewritten
        txt = "Przekształć funkcję podcałkową"
        if sp.apart(f, x) == rw if f.is_rational_function(x) else False:
            txt = "Rozłóż na ułamki proste"
        return step(txt, f"{ii(f, x)} = {ii(rw, x)}", [rule_to_step(rule.substep, depth + 1)])
    if name == "DontKnowRule":
        return step("Ta całka wymaga metod zaawansowanych", eq)
    children = _rule_children(rule)
    subs = [rule_to_step(c, depth + 1) for c in children]
    text = INT_TEXT.get(name, "Oblicz całkę")
    if name == "ConstantTimesRule":
        text = f"Wyłącz stałą ${L(rule.constant)}$ przed całkę"
        subs = [rule_to_step(rule.substep, depth + 1)]
        eq = f"{ii(f, x)} = {L(rule.constant)} {ii(rule.other, x)} = {L(res)}"
    if name == "AddRule":
        eq = f"{ii(f, x)} = " + " + ".join(ii(c.integrand, x) for c in rule.substeps) + f" = {L(res)}"
    return step(text, eq, subs)


def antiderivative(f, x):
    """Zwraca (F, kroki)."""
    f = evaluate(f)
    try:
        rule = integral_steps(f, x)
        ok = not has_dontknow(rule)
    except Exception:
        rule, ok = None, False
    if ok:
        F = rule.eval()
        st = rule_to_step(rule)
        steps = [st] if type(rule).__name__ not in ("AddRule",) else \
            [step(st["text"], st["latex"])] + st.get("substeps", [])
        simp = _simplest(F)
        if L(simp) != L(F) and sp.count_ops(simp) < sp.count_ops(F):
            steps.append(step("Uprość wynik", simp))
            F = simp
        return F, steps
    F = sp.integrate(f, x)
    if isinstance(F, sp.Integral):
        return None, [step("Całka nie wyraża się przez funkcje elementarne")]
    return F, [step("Oblicz całkę (metoda algorytmiczna Rischa / tablice całek)", f"{ii(f, x)} = {L(F)}")]


def integral_solve(integral):
    f = integral.function
    lim = integral.limits[0]
    x = lim[0]
    steps = []
    if len(lim) == 1:
        F, st = antiderivative(f, x)
        steps.extend(st)
        if F is None:
            return None, steps, None
        # ln|ax+b| zamiast ln(ax+b) dla funkcji wymiernych
        if evaluate(f).is_rational_function(x):
            F = F.replace(lambda e: isinstance(e, sp.log) and e.args[0].is_polynomial(x)
                          and sp.degree(e.args[0], x) == 1, lambda e: sp.log(sp.Abs(e.args[0])))
        steps.append(step("Dodaj stałą całkowania $C$", f"{L(F)} + C"))
        return F, steps, None
    a, b = lim[1], lim[2]
    exact = sp.integrate(f, (x, a, b))
    F, st = antiderivative(f, x)
    if F is not None and a.is_finite and b.is_finite:
        steps.append(step("Wyznacz funkcję pierwotną", f"F({L(x)}) = {L(F)}", st))
        Fb, Fa = sp.simplify(F.subs(x, b)), sp.simplify(F.subs(x, a))
        val = sp.simplify(Fb - Fa)
        steps.append(step("Zastosuj wzór Newtona–Leibniza: $\\int_a^b f(x)\\,dx = F(b) - F(a)$",
                          f"\\left[{L(F)}\\right]_{{{L(a)}}}^{{{L(b)}}} = {L(Fb)} - \\left({L(Fa)}\\right) = {L(val)}"))
        if not isinstance(exact, sp.Integral) and sp.N(exact - val, 15) != 0 and abs(sp.N(exact - val)) > 1e-9:
            steps.append(step("Uwaga: funkcja podcałkowa ma osobliwość w przedziale — wartość wyznaczona jako całka niewłaściwa",
                              L(exact)))
            val = exact
    elif not isinstance(exact, sp.Integral):
        if F is not None:
            steps.append(step("Wyznacz funkcję pierwotną", f"F({L(x)}) = {L(F)}", st))
        steps.append(step("Oblicz całkę niewłaściwą jako granicę", L(exact)))
        val = exact
    else:
        val = sp.Integral(f, (x, a, b)).evalf(15)
        steps.append(step("Całka nie ma postaci elementarnej — obliczono ją numerycznie", f"\\approx {L(val)}"))
    if isinstance(exact, sp.Integral):
        return val, steps, val
    return sp.simplify(val), steps, None


# ============================================================ granice

def lim_label(x, a, dir_):
    sup = f"^{dir_}" if dir_ in ("+", "-") and a.is_finite else ""
    return f"\\lim_{{{L(x)} \\to {L(a)}{sup}}}"


def limit_solve(lim):
    """Zwraca (wartość, kroki). Wartość sp.nan oznacza, że granica nie istnieje."""
    from .limits import one_sided, DNE, squeeze_sum, SEQ_NAMES
    from .util import SolveError
    f, x, a, d = lim.args
    f = evaluate(f)
    dir_ = str(d)
    seq = x.name in SEQ_NAMES and a == sp.oo
    LIM = lim_label(x, a, dir_)
    pre = []
    if seq and isinstance(f, sp.Product) and len(f.limits) == 1 and f.limits[0][2] == x \
            and not f.limits[0][1].has(x):
        k_, lo_, hi_ = f.limits[0]
        q = one_sided(f.function.subs(k_, x + 1), x, sp.oo, 1, seq=True).value
        if q is not None and q is not DNE and q.is_number and q.is_finite and q >= 0 and q != 1:
            val = sp.Integer(0) if q < 1 else sp.oo
            return val, [step("Iloraz kolejnych wyrazów: $\\frac{a_{n+1}}{a_n}$ to nowy czynnik iloczynu",
                              f"\\lim_{{n \\to \\infty}} \\frac{{a_{{n+1}}}}{{a_n}} = \\lim_{{n \\to \\infty}} "
                              f"{L(f.function.subs(k_, x + 1))} = {L(q)}"),
                         step(f"$q = {L(q)} {'<' if q < 1 else '>'} 1$, a wyrazy są dodatnie — "
                              + ("ciąg dąży do zera (jak ciąg geometryczny o ilorazie $q$)" if q < 1 else
                                 "ciąg rośnie do nieskończoności"), f"{LIM} a_n = {L(val)}")]
    if f.has(sp.Sum):
        sq = squeeze_sum(f, x) if seq else None
        if sq is not None:
            return sq[0], sq[1]
        try:
            f = f.replace(lambda s: isinstance(s, sp.Sum) and len(s.limits) == 1 and s.limits[0][1].has(x),
                          lambda s: sp.Sum(s.function, (s.limits[0][0], 1, s.limits[0][2])).doit()
                          - sp.Sum(s.function, (s.limits[0][0], 1, s.limits[0][1] - 1)).doit())
        except Exception:
            pass
        try:
            fd = sp.simplify(f.doit())
            if not fd.has(sp.Sum) and fd != f:
                pre.append(step("Oblicz sumy w zwartej postaci", f"{LIM} {L(fd)}"))
                f = fd
        except Exception:
            pass

    if a.is_finite and dir_ not in ("+", "-"):
        right = one_sided(f, x, a, +1)
        left = one_sided(f, x, a, -1)
        if right.value is None or left.value is None:
            raise SolveError("Nie udało się wiarygodnie obliczyć tej granicy.")
        same = right.value is not DNE and left.value is not DNE and (
            right.value == left.value or (right.value.is_finite and sp.simplify(right.value - left.value) == 0))
        if not same:
            lv = "\\text{nie istnieje}" if left.value is DNE else L(left.value)
            rv = "\\text{nie istnieje}" if right.value is DNE else L(right.value)
            pre.append(step("Zbadaj granice jednostronne",
                            f"\\lim_{{{L(x)} \\to {L(a)}^-}} {L(f)} = {lv}, \\qquad "
                            f"\\lim_{{{L(x)} \\to {L(a)}^+}} {L(f)} = {rv}"))
            pre.append(step("Granice jednostronne są różne (lub któraś nie istnieje) — granica nie istnieje"))
            return DNE, pre
        out = right
    else:
        out = one_sided(f, x, a, +1 if dir_ == "+" else -1, seq)
    if out.value is None:
        raise SolveError("Nie udało się wiarygodnie obliczyć tej granicy.")
    if out.value is DNE:
        what = "ciągu" if seq else "funkcji"
        pre.append(step(f"Wartości {what} oscylują i nie zbliżają się do żadnej liczby ani do $\\pm\\infty$ "
                        "— granica nie istnieje", f"{LIM} {L(f)}"))
        return DNE, pre
    res = out.value
    steps = list(pre)
    g = out.form if out.form is not None else f
    if out.note:
        steps.append(step(out.note, f"{LIM} {L(g)}"))
    if out.how == "numeric":
        steps.append(step("Granicę wyznaczono numerycznie (wartości w punktach coraz bliższych granicy)",
                          f"{LIM} {L(f)} {'=' if res.is_Rational or not res.is_Float else '\\approx'} {L(res)}"))
        return res, steps
    try:
        steps += _limit_steps(g, x, a, dir_, res, 0)
    except Exception:
        steps.append(step("Oblicz granicę", f"{LIM} {L(g)} = {L(res)}"))
    return res, steps


def _limit_steps(f, x, a, dir_, res, depth):
    steps = []
    LIM = f"\\lim_{{{L(x)} \\to {L(a)}{'^' + dir_ if dir_ in ('+', '-') and a.is_finite else ''}}}"
    if depth > 3:
        return [step("Oblicz granicę", f"{LIM} {L(f)} = {L(res)}")]
    if a.is_finite:
        try:
            v = sp.simplify(f.subs(x, a))
        except Exception:
            v = sp.nan
        if v.is_finite and not v.has(sp.nan, sp.zoo) and sp.simplify(v - res) == 0:
            steps.append(step(f"Funkcja jest ciągła w punkcie ${L(a)}$ — podstaw ${L(x)} = {L(a)}$",
                              f"{LIM} {L(f)} = {L(f.subs(x, sp.Symbol('(' + L(a) + ')')) if False else v)}"))
            return steps
        num, den = sp.fraction(sp.together(f))
        n0, d0 = sp.simplify(num.subs(x, a)), sp.simplify(den.subs(x, a))
        if n0 == 0 and d0 == 0:
            steps.append(step("Podstawienie daje wyrażenie nieoznaczone $\\left[\\frac{0}{0}\\right]$"))
            if num.is_polynomial(x) and den.is_polynomial(x):
                fn, fd = sp.factor(num), sp.factor(den)
                c = sp.cancel(num / den)
                steps.append(step("Rozłóż licznik i mianownik na czynniki",
                                  f"{LIM} \\frac{{{L(fn)}}}{{{L(fd)}}}"))
                steps.append(step(f"Skróć czynnik $({L(x - a)})$", f"{LIM} {L(c)}"))
                return steps + _limit_steps(c, x, a, dir_, res, depth + 1)
            dn, dd_ = sp.diff(num, x), sp.diff(den, x)
            steps.append(step("Zastosuj regułę de l'Hospitala: $\\lim \\frac{f}{g} = \\lim \\frac{f'}{g'}$",
                              f"{LIM} \\frac{{{L(dn)}}}{{{L(dd_)}}}"))
            return steps + _limit_steps(dn / dd_, x, a, dir_, res, depth + 1)
        if d0 == 0 and n0 != 0:
            from .limits import one_sided
            l_ = one_sided(f, x, a, -1).value
            r_ = one_sided(f, x, a, +1).value
            steps.append(step(f"Podstawienie daje $\\left[\\frac{{{L(n0)}}}{{0}}\\right]$ — zbadaj granice jednostronne",
                              f"\\lim_{{{L(x)} \\to {L(a)}^-}} = {L(l_)},\\quad \\lim_{{{L(x)} \\to {L(a)}^+}} = {L(r_)}"))
            if l_ != r_ and dir_ not in ("+", "-"):
                steps.append(step("Granice jednostronne są różne — granica nie istnieje"))
            return steps
    else:
        num, den = sp.fraction(sp.together(f))
        if num.is_polynomial(x) and den.is_polynomial(x) and den.has(x):
            n = max(sp.degree(num, x), sp.degree(den, x))
            xn = x ** n
            steps.append(step(f"Podziel licznik i mianownik przez najwyższą potęgę mianownika lub licznika ${L(xn)}$",
                              f"{LIM} \\frac{{{L(sp.expand(num / xn))}}}{{{L(sp.expand(den / xn))}}}"))
            steps.append(step(f"Wyrazy postaci $\\frac{{c}}{{{L(x)}^k}}$ dążą do $0$", f"= {L(res)}"))
            return steps
        lf = sp.limit(num, x, a) if den != 1 else None
        if den != 1 and lf in (sp.oo, -sp.oo) and sp.limit(den, x, a) in (sp.oo, -sp.oo):
            dn, dd_ = sp.diff(num, x), sp.diff(den, x)
            steps.append(step("Wyrażenie nieoznaczone $\\left[\\frac{\\infty}{\\infty}\\right]$ — reguła de l'Hospitala",
                              f"{LIM} \\frac{{{L(dn)}}}{{{L(dd_)}}}"))
            return steps + _limit_steps(dn / dd_, x, a, dir_, res, depth + 1)
        if f.is_Pow and f.exp.has(x) and f.base.has(x):
            steps.append(step("Wyrażenie typu $1^\\infty$ — skorzystaj z $\\lim (1 + \\frac{1}{u})^u = e$ lub zapisz $f = e^{g \\ln h}$"))
    steps.append(step("Oblicz granicę", f"{LIM} {L(f)} = {L(res)}"))
    return steps


# ============================================================ sumy

def _same(u, v):
    d = sp.expand(u - v)
    if d == 0:
        return True
    try:
        d = sp.simplify(sp.powsimp(sp.expand_power_base(d, force=True), force=True))
        return d == 0
    except Exception:
        return False


def _telescope(f, n):
    """Szuka zapisu f(n) = h(n) - h(n+k). Zwraca (h, k, postać, opis) albo None."""
    from sympy.simplify.fu import TR8
    cands = [(f, None)]
    try:
        g = TR8(f)
        if g != f:
            cands.append((g, "Zamień iloczyn funkcji trygonometrycznych na sumę: "
                             "$\\sin\\alpha\\cos\\beta = \\tfrac12\\left[\\sin(\\alpha+\\beta) + \\sin(\\alpha-\\beta)\\right]$"))
    except Exception:
        pass
    try:
        if f.is_rational_function(n):
            g = sp.apart(f, n)
            if g != f:
                cands.append((g, "Rozłóż wyraz na ułamki proste"))
    except Exception:
        pass
    # pierwiastki w mianowniku: 1/(√(n+1)+√n) = √(n+1) − √n
    try:
        g = sp.radsimp(f)
        if g != f and g.has(sp.Pow):
            cands.append((g, "Usuń niewymierność z mianownika (pomnóż przez sprzężenie)"))
    except Exception:
        pass
    # logarytmy: ln(1 − 1/n²) = ln(n−1) + ln(n+1) − 2 ln n
    if f.has(sp.log):
        try:
            g = f.replace(lambda s: isinstance(s, sp.log), lambda s: sp.log(sp.factor(sp.together(s.args[0]))))
            g = sp.expand_log(g, force=True)
            if g != f:
                cands.append((g, "Rozłóż argument logarytmu na czynniki i zapisz logarytm iloczynu jako sumę logarytmów"))
        except Exception:
            pass
    # silnie: (n−1)/n! = 1/(n−1)! − 1/n!
    if f.has(sp.factorial):
        try:
            g = sp.Add(*[sp.combsimp(t) for t in sp.Add.make_args(sp.expand(f))])
            if g != f:
                cands.append((g, "Rozbij wyraz na różnicę ułamków z silniami"))
        except Exception:
            pass
    for g, how in cands:
        h = _telescope_h(g, n)
        if h is not None and _same(g, h - h.subs(n, n + 1)):
            return sp.simplify(h), 1, g, how
    return None


def _telescope_h(g, n):
    """Zapisz g(n) = Σ c_j φ(n+j) ze wspólną funkcją φ; jeśli Σ c_j = 0, to g = h(n) − h(n+1),
    gdzie h(n) = Σ_j D_j φ(n+j), D_j = c_{j_min} + … + c_j."""
    terms = sp.Add.make_args(sp.expand(g))
    if len(terms) < 2:
        return None
    _, phi = terms[0].as_coeff_Mul()
    if not phi.has(n):
        return None
    coeffs = {}
    for t in terms:
        for j in range(-4, 5):
            base = phi.subs(n, n + j)
            r = t / base
            if r.has(n):
                r = sp.simplify(sp.powsimp(r, force=True))
            if not r.has(n):
                coeffs[j] = coeffs.get(j, 0) + r
                break
        else:
            return None
    if sp.simplify(sum(coeffs.values())) != 0:
        return None
    js = sorted(coeffs)
    D, h = 0, 0
    for j in js[:-1]:
        D += coeffs[j]
        h += D * phi.subs(n, n + j)
    return h if h != 0 else None


def _telescope_steps(f, n, a, b):
    tel = _telescope(f, n)
    if tel is None:
        return None
    h, k, g, how = tel
    steps = []
    if how:
        steps.append(step(how, f"a_{{{L(n)}}} = {L(g)}"))
    hn = L(h)
    hk = L(sp.simplify(h.subs(n, n + k)))
    steps.append(step(f"Wyraz ma postać $h({L(n)}) - h({L(n)}+{k})$ — szereg teleskopowy (kolejne składniki się skracają)",
                      f"h({L(n)}) = {hn}, \\quad a_{{{L(n)}}} = {hn} - \\left({hk}\\right)"))
    N = sp.Symbol("N", integer=True, positive=True)
    top = N if b == sp.oo else b
    head = sp.Add(*[h.subs(n, a + j) for j in range(k)])
    tail = sp.Add(*[h.subs(n, top + 1 + j) for j in range(k)])
    head_l = " + ".join(f"h({L(a + j)})" for j in range(k))
    tail_l = " - ".join(f"h({L(top + 1 + j)})" for j in range(k))
    steps.append(step("Suma częściowa — zostają tylko skrajne składniki",
                      f"S_{{{L(top)}}} = {head_l} - {tail_l} = {L(sp.simplify(head))} - \\left({L(sp.simplify(tail))}\\right)"))
    if b == sp.oo:
        from .limits import one_sided, DNE
        lim = one_sided(h.subs(n, N), N, sp.oo, 1, seq=True).value
        if lim is None or lim is DNE:
            return None
        if not lim.is_finite:
            val = -lim if lim in (sp.oo, -sp.oo) else None
            if val is None:
                return None
            steps.append(step(f"Przejdź do granicy $N \\to \\infty$: $\\lim h(N) = {L(lim)}$, więc $S_N \\to {L(val)}$ "
                              "— szereg jest rozbieżny", f"\\lim_{{N \\to \\infty}} S_N = {L(val)}"))
            return val, steps
        val = sp.simplify(head - k * lim)
        steps.append(step(f"Przejdź do granicy $N \\to \\infty$: $\\lim h(N) = {L(lim)}$",
                          f"S = \\lim_{{N \\to \\infty}} S_N = {L(sp.simplify(head))} - {L(k * lim) if k * lim != 0 else '0'} = {L(val)}"))
    else:
        val = sp.simplify(head - tail)
        steps.append(step("Oblicz", f"S = {L(val)}"))
    return val, steps


def sum_solve(s):
    f, (n, a, b) = s.function, s.limits[0]
    steps = []
    is_prod = isinstance(s, sp.Product)
    if a.is_Integer and b.is_Integer and 0 <= b - a <= 12:
        terms = [f.subs(n, k) for k in range(int(a), int(b) + 1)]
        joiner = " \\cdot " if is_prod else " + "
        steps.append(step("Rozpisz kolejne wyrazy", joiner.join(L(sp.Mul(1, t, evaluate=False) if False else t) for t in terms)))
        val = sp.Mul(*terms) if is_prod else sp.Add(*terms)
        steps.append(step("Oblicz", sp.simplify(val)))
        return sp.simplify(val), steps
    conv = None
    fe = evaluate(f)
    if b == sp.oo and not is_prod and a.is_Integer:
        from .series import convergence
        try:
            conv, cst = convergence(fe, n, a)
        except Exception:
            conv, cst = None, []
        if conv in ("div+", "div-"):
            v = sp.oo if conv == "div+" else -sp.oo
            tel = _telescope_steps(fe, n, a, b)
            if tel is not None and tel[0] == v:
                return v, steps + tel[1]
            return v, steps + cst + [step("Suma szeregu", f"\\sum = {L(v)}")]
        if conv == "div":
            return sp.nan, steps + cst
        steps += cst
    if not is_prod:
        tel = _telescope_steps(fe, n, a, b)
        if tel is not None:
            v, st = tel
            return v, steps + st
    val = s.doit()
    if b == sp.oo and not is_prod and isinstance(val, sp.Sum):
        if conv == "conv":
            from .series import numeric_sum
            approx = numeric_sum(fe, n, a)
            if approx is not None:
                steps.append(step("Suma nie ma prostej postaci zamkniętej — oblicz ją numerycznie", f"\\approx {L(approx)}"))
                return approx, steps
        if conv == "conv":
            st = step("Szereg jest zbieżny, ale nie udało się wyznaczyć jego sumy")
            st["verdict"] = "conv"
            steps.append(st)
        else:
            steps.append(step("Nie udało się wyznaczyć sumy ani rozstrzygnąć zbieżności"))
        return val, steps
    if not is_prod:
        fe = sp.expand(f)
        if fe.is_polynomial(n) and sp.degree(fe, n) == 1:
            steps.append(step("Ciąg arytmetyczny: $S = \\frac{a_1 + a_n}{2} \\cdot n$"))
        elif sp.simplify(f.subs(n, n + 1) / f).is_number if f != 0 else False:
            q = sp.simplify(f.subs(n, n + 1) / f)
            steps.append(step(f"Ciąg geometryczny o ilorazie $q = {L(q)}$: " +
                              ("$S = \\frac{a_1}{1-q}$ dla $|q|<1$" if b == sp.oo else "$S_n = a_1 \\frac{1 - q^n}{1 - q}$")))
        elif fe.is_polynomial(n):
            steps.append(step("Zastosuj wzory na sumy potęg kolejnych liczb naturalnych"))
    val = sp.simplify(val)
    steps.append(step("Oblicz sumę" if not is_prod else "Oblicz iloczyn", val))
    return val, steps
