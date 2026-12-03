"""Ciągi: wzór ogólny z początkowych wyrazów, monotoniczność, ograniczoność."""
from __future__ import annotations

import itertools

import mpmath
import sympy as sp

from .util import L, step, SolveError

N_ = sp.Symbol("n", integer=True, positive=True)


# ================================================================== wzór ogólny

def _basis(n):
    return [n, n ** 2, n ** 3, n ** 4, 2 ** n, 3 ** n, 10 ** n, sp.Rational(1, 10) ** n, sp.Rational(1, 2) ** n,
            (-1) ** n, sp.factorial(n), 1 / n, (-1) ** n * n, sp.ceiling(n / 2), sp.floor(n / 2),
            n ** ((-1) ** (n + 1)), n * sp.factorial(n), sp.factorial(n + 1)]


def _fit(terms, idx, funcs):
    """Szuka a·1 + Σ c_i f_i dopasowanego do wyrazów (indeksy idx). Zwraca wyrażenie albo None."""
    n = N_
    cols = [sp.Integer(1)] + list(funcs)
    k = len(cols)
    if len(terms) < k + 1:          # co najmniej jeden wyraz do sprawdzenia
        return None
    A = sp.Matrix([[c.subs(n, i) for c in cols] for i in idx[:k]])
    if A.det() == 0:
        return None
    coef = A.LUsolve(sp.Matrix(terms[:k]))
    expr = sum(c * f for c, f in zip(coef, cols))
    if any(c == 0 for c in coef[1:]):
        return None
    for i, t in zip(idx, terms):
        if sp.simplify(expr.subs(n, i) - t) != 0:
            return None
    return expr


def _complexity(e):
    return sp.count_ops(e, visual=False) + len(str(e)) / 40


def _nice(e):
    n = N_
    cands = [e, sp.factor(e), sp.simplify(e), sp.together(e)]
    try:
        cands.append(sp.powsimp(sp.factor(e), force=True))
    except Exception:
        pass
    return min(cands, key=_complexity)


def _search(terms, idx):
    """Najprostszy wzór z bazy (do 2 funkcji + stała)."""
    best = None
    B = _basis(N_)
    for r in (1, 2):
        for combo in itertools.combinations(B, r):
            try:
                e = _fit(terms, idx, combo)
            except Exception:
                e = None
            if e is not None:
                e = _nice(e)
                if best is None or _complexity(e) < _complexity(best):
                    best = e
        if best is not None:
            return best
    # sama stała
    if all(t == terms[0] for t in terms):
        return terms[0]
    return None


def _periodic(terms):
    """Najkrótszy okres p (co najmniej dwa pełne powtórzenia)."""
    for p in range(1, len(terms) // 2 + 1):
        if all(terms[i] == terms[i % p] for i in range(len(terms))):
            return p
    return None


def guess_formula(terms):
    """terms: lista liczb (a_1, a_2, …). Zwraca (wyrażenie w n, kroki)."""
    n = N_
    terms = [sp.nsimplify(t) for t in terms]
    idx = list(range(1, len(terms) + 1))
    steps = [step("Wypisz wyrazy z numerami", ",\\quad ".join(f"a_{{{i}}} = {L(t)}" for i, t in zip(idx, terms)))]
    found, how = None, None

    p = _periodic(terms)
    if p and p > 1:
        # rozkład Fouriera na okres p: a_n = A0 + Σ A_k cos(2πkn/p) + B_k sin(2πkn/p)
        cols = [sp.Integer(1)]
        for k in range(1, p // 2 + 1):
            cols.append(sp.cos(2 * sp.pi * k * n / p))
            if 2 * k != p:
                cols.append(sp.sin(2 * sp.pi * k * n / p))
        A = sp.Matrix([[c.subs(n, i) for c in cols] for i in range(1, p + 1)])
        coef = sp.simplify(A.LUsolve(sp.Matrix(terms[:p])))
        found = sp.simplify(sum(c * f for c, f in zip(coef, cols)))
        desc = ", ".join(L(t) for t in terms[:p])
        how = f"Wyrazy powtarzają się co ${p}$: $({desc}),\\ ({desc}),\\ \\dots$ — ciąg okresowy"
        ones = [i + 1 for i, t in enumerate(terms[:p]) if t == 1]
        if set(terms[:p]) <= {0, 1} and len(ones) == 1 and ones[0] == p:
            alt = sp.floor(n / p) - sp.floor((n - 1) / p)
            steps.append(step(how, f"a_n = \\begin{{cases}} 1, & {p} \\mid n \\\\ 0, & \\text{{w przeciwnym razie}} \\end{{cases}}"))
            steps.append(step("Zapis jednym wzorem (część całkowita albo funkcje trygonometryczne)",
                              f"a_n = {L(alt)} = {L(found)}"))
            return found, steps, [alt]
    if found is None:
        found = _search(terms, idx)
        if found is not None:
            diffs = [terms[i + 1] - terms[i] for i in range(len(terms) - 1)]
            if found.is_polynomial(n):
                d = sp.degree(found, n)
                how = ("Różnice kolejnych wyrazów: $" + ", ".join(L(x) for x in diffs) + "$" +
                       (" — stałe, więc ciąg jest arytmetyczny" if d == 1 else
                        f" — ciąg jest wielomianem stopnia ${d}$ względem $n$"))
            elif found.has(sp.factorial):
                how = "Wyrazy rosną bardzo szybko — porównaj z silnią: $1, 2, 6, 24, 120, \\dots = n!$"
            elif any(isinstance(a, sp.Pow) and a.exp.has(n) and a.base.is_number and a.base != -1
                     for a in sp.preorder_traversal(found)):
                how = "Porównaj z potęgami — wyrazy zależą wykładniczo od $n$"
            else:
                how = "Dopasuj wzór do wyrazów"
            steps.append(step(how, f"a_n = {L(found)}"))
    if found is None and len(terms) >= 6:
        odd, even = terms[0::2], terms[1::2]
        fo, fe = _search(odd, idx[0::2]), _search(even, idx[1::2])
        if fo is None and all(t == odd[0] for t in odd):
            fo = odd[0]
        if fe is None and all(t == even[0] for t in even):
            fe = even[0]
        if fo is not None and fe is not None:
            steps.append(step("Wyrazy o numerach nieparzystych i parzystych tworzą osobne wzory",
                              f"a_{{2k-1}}:\\ {', '.join(L(t) for t in odd)} \\Rightarrow {L(fo)}, \\qquad "
                              f"a_{{2k}}:\\ {', '.join(L(t) for t in even)} \\Rightarrow {L(fe)}"))
            found = _nice(fo * (1 - (-1) ** n) / 2 + fe * (1 + (-1) ** n) / 2)
            steps.append(step("Połącz oba wzory: $\\frac{1-(-1)^n}{2}$ wynosi 1 dla nieparzystych $n$, "
                              "a $\\frac{1+(-1)^n}{2}$ — dla parzystych", f"a_n = {L(found)}"))
            special = [n ** ((-1) ** (n + 1)), sp.ceiling(n / 2)]
            for s in special:
                if all(sp.simplify(s.subs(n, i) - t) == 0 for i, t in zip(idx, terms)):
                    steps.append(step("Krócej", f"a_n = {L(s)}"))
                    found = s
    if found is None:
        raise SolveError("Nie udało się znaleźć prostego wzoru pasującego do tych wyrazów.")
    check = ", ".join(f"a_{{{i}}} = {L(sp.simplify(found.subs(n, i)))}" for i in idx)
    steps.append(step("Sprawdź wzór na wszystkich podanych wyrazach", check))
    return found, steps, []


# ================================================================== monotoniczność i ograniczoność

def _shift(e, n):
    """a_{n+1} z uwzględnieniem sum/iloczynów o granicach zależnych od n."""
    return e.subs(n, n + 1)


def _difference(e, n):
    """a_{n+1} − a_n w możliwie prostej postaci (sumy/iloczyny: tylko zmieniające się składniki)."""
    if isinstance(e, sp.Sum) and len(e.limits) == 1:
        k, lo, hi = e.limits[0]
        g = e.function
        dlo, dhi = sp.simplify(lo.subs(n, n + 1) - lo), sp.simplify(hi.subs(n, n + 1) - hi)
        if dlo.is_Integer and dhi.is_Integer and dlo >= 0 and dhi >= 0:
            added = sum(g.subs(k, hi + j) for j in range(1, int(dhi) + 1))
            removed = sum(g.subs(k, lo + j) for j in range(0, int(dlo)))
            return sp.simplify(sp.together(added - removed)), "sum"
    return sp.simplify(sp.together(sp.combsimp(_shift(e, n) - e))), None


def _ratio(e, n):
    if isinstance(e, sp.Product) and len(e.limits) == 1:
        k, lo, hi = e.limits[0]
        if sp.simplify(lo.subs(n, n + 1) - lo) == 0 and sp.simplify(hi.subs(n, n + 1) - hi) == 1:
            return sp.simplify(e.function.subs(k, hi + 1))
    try:
        return sp.simplify(sp.combsimp(sp.expand_func(_shift(e, n) / e)))
    except Exception:
        return None


def _num_values(e, n, upto=2000):
    try:
        if e.has(sp.Sum, sp.Product):
            vals = []
            ev = e.doit() if not e.has(sp.Product) else None
            for i in range(1, min(upto, 300) + 1):
                v = (ev if ev is not None and not ev.has(sp.Sum) else e).subs(n, i)
                vals.append(mpmath.mpf(str(sp.N(v.doit() if hasattr(v, "doit") else v, 30))))
            return vals
        fn = sp.lambdify(n, e, "mpmath")
        with mpmath.workdps(160):
            return [mpmath.mpmathify(fn(mpmath.mpf(i))) for i in range(1, upto + 1)]
    except Exception:
        return None


def _sign_from(expr, n):
    """Znak wyrażenia dla n = 1, 2, …: 'pos' | 'neg' | 'nonneg' | 'nonpos' | lista (n, znak) | None."""
    e = expr.xreplace({n: N_})
    if e.is_positive:
        return "pos"
    if e.is_negative:
        return "neg"
    if e.is_nonnegative:
        return "nonneg"
    if e.is_nonpositive:
        return "nonpos"
    return None


def monotonicity(e, n):
    """Zwraca (opis, kroki, typ). typ: 'inc' | 'dec' | 'nondec' | 'noninc' | ('from', N, 'inc'/'dec') | 'none' | None."""
    steps = []
    d, kind = _difference(e, n)
    lab = "a_{n+1} - a_n"
    if kind == "sum":
        steps.append(step("Policz różnicę kolejnych wyrazów — w sumie zmieniają się tylko skrajne składniki",
                          f"{lab} = {L(d)}"))
    else:
        steps.append(step("Policz różnicę kolejnych wyrazów", f"{lab} = {L(d)}"))
    s = _sign_from(d, n)
    pos_terms = None
    if s is None:
        # iloraz dla wyrazów dodatnich (silnie, potęgi, iloczyny)
        q = _ratio(e, n)
        vals = _num_values(e, n, 60)
        if q is not None and vals and all(v > 0 for v in vals):
            qs = _sign_from(sp.simplify(sp.together(q - 1)), n)
            if qs is not None:
                steps.append(step("Wyrazy są dodatnie — porównaj iloraz kolejnych wyrazów z 1",
                                  f"\\frac{{a_{{n+1}}}}{{a_n}} = {L(q)}, \\qquad \\frac{{a_{{n+1}}}}{{a_n}} - 1 = {L(sp.factor(sp.together(q - 1)))}"))
                s = qs
                pos_terms = True
    if s is None and d.is_rational_function(n):
        # znak funkcji wymiernej dla n ≥ 1 — przez rozwiązanie nierówności
        from sympy.solvers.inequalities import solve_univariate_inequality
        xr = sp.Symbol("x", real=True)
        dd = d.subs(n, xr)
        try:
            pos = solve_univariate_inequality(dd > 0, xr, relational=False).intersect(sp.Interval(1, sp.oo))
            neg = solve_univariate_inequality(dd < 0, xr, relational=False).intersect(sp.Interval(1, sp.oo))
            ints = range(1, 60)
            signs = ["+" if sp.Integer(i) in pos else "-" if sp.Integer(i) in neg else "0" for i in ints]
            tail_pos = sp.Interval(60, sp.oo).is_subset(pos)
            tail_neg = sp.Interval(60, sp.oo).is_subset(neg)
            s = _classify_signs(signs, tail_pos, tail_neg)
            steps.append(step("Zbadaj znak różnicy dla $n \\ge 1$",
                              f"{lab} > 0 \\iff n \\in {L(pos)}, \\qquad {lab} < 0 \\iff n \\in {L(neg)}"))
        except Exception:
            s = None
    numeric = False
    if s is None:
        vals = _num_values(e, n, 600)
        if vals is None:
            return "Nie udało się zbadać monotoniczności.", steps, None
        diffs = [vals[i + 1] - vals[i] for i in range(len(vals) - 1)]
        tol = [mpmath.mpf(10) ** -140 * max(1, abs(v)) for v in vals[1:]]
        signs = ["+" if dv > t else "-" if dv < -t else "?" for dv, t in zip(diffs, tol)]
        known = [x for x in signs if x != "?"]       # różnice poniżej precyzji pomijamy
        if not known:
            return "Nie udało się zbadać monotoniczności.", steps, None
        tail = known[-100:]
        s = _classify_signs(known, all(x == "+" for x in tail), all(x == "-" for x in tail))
        if isinstance(s, tuple):                       # numer wyrazu w pełnej numeracji
            idx_known = [i for i, x in enumerate(signs) if x != "?"]
            s = (s[0], idx_known[s[1] - 2] + 2 if s[1] - 2 < len(idx_known) else s[1], s[2])
        numeric = True
    desc, typ = _describe(s)
    if numeric:
        steps.append(step("Znak różnicy sprawdzono numerycznie dla $n = 1, \\dots, 600$ (nie dało się go wyznaczyć symbolicznie)",
                          desc_math(s)))
    else:
        steps.append(step(desc))
    return desc, steps, typ


def desc_math(s):
    if s in ("pos", "nonneg"):
        return "a_{n+1} - a_n > 0" if s == "pos" else "a_{n+1} - a_n \\ge 0"
    if s in ("neg", "nonpos"):
        return "a_{n+1} - a_n < 0" if s == "neg" else "a_{n+1} - a_n \\le 0"
    if isinstance(s, tuple):
        return f"\\text{{znak zmienia się ostatni raz przy }} n = {s[1]}"
    return None


def _classify_signs(signs, tail_pos, tail_neg):
    if all(x == "+" for x in signs) and tail_pos:
        return "pos"
    if all(x == "-" for x in signs) and tail_neg:
        return "neg"
    if all(x in "+0" for x in signs) and tail_pos:
        return "nonneg"
    if all(x in "-0" for x in signs) and tail_neg:
        return "nonpos"
    if tail_pos or tail_neg:
        want = "+" if tail_pos else "-"
        last = max((i for i, x in enumerate(signs) if x != want), default=-1)
        return ("from", last + 2, "inc" if tail_pos else "dec")
    return "osc"


def _describe(s):
    if s == "pos":
        return "$a_{n+1} - a_n > 0$ dla każdego $n$ — ciąg jest rosnący", "inc"
    if s == "neg":
        return "$a_{n+1} - a_n < 0$ dla każdego $n$ — ciąg jest malejący", "dec"
    if s == "nonneg":
        return "$a_{n+1} - a_n \\ge 0$ (czasem $= 0$) — ciąg jest niemalejący", "nondec"
    if s == "nonpos":
        return "$a_{n+1} - a_n \\le 0$ (czasem $= 0$) — ciąg jest nierosnący", "noninc"
    if isinstance(s, tuple):
        _, N, kind = s
        word = "rosnący" if kind == "inc" else "malejący"
        return (f"Ciąg nie jest monotoniczny, ale od wyrazu $a_{{{N}}}$ jest {word}", ("from", N, kind))
    return "Różnica zmienia znak nieskończenie wiele razy — ciąg nie jest monotoniczny", "none"


def boundedness(e, n, typ, lim):
    """Zwraca (opis, kroki)."""
    from .limits import DNE
    steps = []
    vals = _num_values(e, n, 300)
    a1 = sp.simplify(e.subs(n, 1).doit())
    first = [sp.simplify(e.subs(n, i).doit()) for i in range(1, 4)]
    if lim in (sp.oo, -sp.oo):
        side = "z góry" if lim == sp.oo else "z dołu"
        other = None
        if typ in ("inc", "nondec") and lim == sp.oo:
            other = f"z dołu przez $a_1 = {L(a1)}$"
        if typ in ("dec", "noninc") and lim == -sp.oo:
            other = f"z góry przez $a_1 = {L(a1)}$"
        steps.append(step(f"$\\lim a_n = {L(lim)}$, więc ciąg nie jest ograniczony {side}" +
                          (f"; jest ograniczony {other}" if other else "")))
        return f"\\text{{nieograniczony {side}}}", steps
    if lim is not None and lim is not DNE and lim.is_finite:
        if typ in ("inc", "nondec"):
            steps.append(step(f"Ciąg rosnący i zbieżny do ${L(lim)}$ — najmniejszy jest pierwszy wyraz, "
                              "a wszystkie wyrazy są mniejsze od granicy",
                              f"{L(a1)} \\le a_n < {L(lim)}"))
            return f"{L(a1)} \\le a_n < {L(lim)}", steps
        if typ in ("dec", "noninc"):
            steps.append(step(f"Ciąg malejący i zbieżny do ${L(lim)}$ — największy jest pierwszy wyraz, "
                              "a wszystkie wyrazy są większe od granicy",
                              f"{L(lim)} < a_n \\le {L(a1)}"))
            return f"{L(lim)} < a_n \\le {L(a1)}", steps
        if isinstance(typ, tuple) and vals:
            N = typ[1]
            head = [sp.simplify(e.subs(n, i).doit()) for i in range(1, N + 1)]
            lo_c, hi_c = head + [lim], head + [lim]
            m = min(lo_c, key=lambda v: float(sp.N(v)))
            M = max(hi_c, key=lambda v: float(sp.N(v)))
            steps.append(step(f"Od $a_{{{N}}}$ ciąg jest monotoniczny i zbieżny do ${L(lim)}$; "
                              f"wcześniejszych wyrazów jest skończenie wiele — ciąg jest ograniczony",
                              f"{L(m)} \\le a_n \\le {L(M)}"))
            return f"{L(m)} \\le a_n \\le {L(M)}", steps
        steps.append(step(f"Ciąg jest zbieżny (do ${L(lim)}$), a każdy ciąg zbieżny jest ograniczony"))
    # oszacowanie przedziałowe: sin, cos ∈ ⟨−1, 1⟩
    try:
        AB = sp.AccumBounds(-1, 1)
        rep = {t: AB for t in e.atoms(sp.sin, sp.cos) if t.has(n)}
        if rep and len(rep) <= 3:
            b = e.xreplace(rep)
            b = sp.simplify(b) if not isinstance(b, sp.AccumBounds) else b
            if isinstance(b, sp.AccumBounds) and b.min.is_finite and b.max.is_finite:
                steps.append(step("Oszacuj, korzystając z $-1 \\le \\sin n,\\ \\cos n \\le 1$",
                                  f"{L(b.min)} \\le a_n \\le {L(b.max)}"))
                return f"{L(b.min)} \\le a_n \\le {L(b.max)}", steps
    except Exception:
        pass
    if lim is not None and lim is not DNE and lim.is_finite:
        return "\\text{ograniczony (zbieżny)}", steps
    if lim is DNE:
        from .limits import conjugate_form
        for form in (e, conjugate_form(e)):
            try:
                ab = sp.limit(form, n, sp.oo)
            except Exception:
                continue
            if isinstance(ab, sp.AccumBounds) and ab.min.is_finite and ab.max.is_finite:
                steps.append(step("Granica nie istnieje, ale dla dużych $n$ wartości ciągu oscylują w przedziale "
                                  f"$\\left\\langle {L(ab.min)}, {L(ab.max)} \\right\\rangle$; wcześniejszych wyrazów "
                                  "jest skończenie wiele — ciąg jest ograniczony",
                                  f"{L(form)} \\to \\left\\langle {L(ab.min)}, {L(ab.max)} \\right\\rangle"))
                return "\\text{ograniczony}", steps
    if lim is DNE and vals:
        mx = max(abs(v) for v in vals)
        if mx < 1e6:
            steps.append(step("Granica nie istnieje, ale wartości pozostają w ograniczonym przedziale (sprawdzone numerycznie)"))
            return "\\text{prawdopodobnie ograniczony}", steps
    return "\\text{nie udało się rozstrzygnąć}", steps


def analyze_sequence(e, n, name="a"):
    from .calculus import limit_solve
    from .limits import DNE
    steps = []
    first = []
    for i in range(1, 6):
        try:
            first.append(f"{name}_{{{i}}} = {L(sp.simplify(e.subs(n, i).doit()))}")
        except Exception:
            pass
    steps.append(step("Wypisz kilka pierwszych wyrazów", ",\\quad ".join(first)))
    mdesc, msteps, typ = monotonicity(e, n)
    steps.append(step("Monotoniczność", None, msteps))
    try:
        lim, lsteps = limit_solve(sp.Limit(e, n, sp.oo, "-"))
    except Exception:
        lim, lsteps = None, []
    lim_txt = "\\text{nie istnieje}" if lim is DNE else (L(lim) if lim is not None else "?")
    if lim is not None:
        steps.append(step("Granica", f"\\lim_{{n \\to \\infty}} {name}_n = {lim_txt}" if lim is not DNE else
                          f"\\lim_{{n \\to \\infty}} {name}_n \\ \\text{{nie istnieje}}", lsteps))
    bdesc, bsteps = boundedness(e, n, typ, lim)
    steps.append(step("Ograniczoność", bdesc, bsteps))
    word = {"inc": "rosnący", "dec": "malejący", "nondec": "niemalejący", "noninc": "nierosnący",
            "none": "niemonotoniczny"}
    if isinstance(typ, tuple):
        mono = f"\\text{{niemonotoniczny; od }}{name}_{{{typ[1]}}}\\text{{ {('rosnący' if typ[2] == 'inc' else 'malejący')}}}"
    else:
        mono = f"\\text{{{word.get(typ, 'nie rozstrzygnięto')}}}"
    answer = [f"\\text{{monotoniczność: }}{mono}",
              f"\\text{{ograniczoność: }}{bdesc}",
              f"\\lim_{{n \\to \\infty}} {name}_n = {lim_txt}" if lim is not DNE else
              f"\\lim_{{n \\to \\infty}} {name}_n\\ \\text{{nie istnieje}}"]
    return {"title": "Badanie ciągu", "steps": steps, "answer": answer}
