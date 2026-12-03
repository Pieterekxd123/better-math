"""Parser LaTeX (z MathLive) oraz zwykłego tekstu matematycznego -> SymPy.

Parser buduje drzewa NIEobliczone (evaluate=False), żeby silnik arytmetyczny
mógł pokazać kolejne kroki. Silniki algebraiczne wywołują util.evaluate().
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field

import sympy as sp

from .util import SolveError


class ParseError(SolveError):
    pass


# ------------------------------------------------------------------ znaczniki

@dataclass
class Cases:
    """Układ równań/nierówności."""
    items: list


DEGREE = object()


# ------------------------------------------------------------------ tokeny

TOKEN_RE = re.compile(r"""
 (?P<cmd>\\[a-zA-Z]+\*?|\\[^a-zA-Z])
|(?P<num>\d+(?:\.\d+)?|\.\d+)
|(?P<letter>[a-zA-Z])
|(?P<ws>\s+)
|(?P<sym>.)
""", re.X | re.S)

GREEK = {
    "alpha", "beta", "gamma", "delta", "epsilon", "varepsilon", "zeta", "eta", "theta", "vartheta",
    "iota", "kappa", "lambda", "mu", "nu", "xi", "rho", "sigma", "tau", "upsilon", "phi", "varphi",
    "chi", "psi", "omega", "Gamma", "Delta", "Theta", "Lambda", "Xi", "Sigma", "Phi", "Psi", "Omega",
}

# nazwa -> klucz funkcji
FUNC_NAMES = {
    "sin": "sin", "cos": "cos", "tan": "tan", "tg": "tan", "cot": "cot", "ctg": "cot", "ctan": "cot",
    "sec": "sec", "csc": "csc", "cosec": "csc",
    "arcsin": "asin", "arccos": "acos", "arctan": "atan", "arctg": "atan", "arccot": "acot", "arcctg": "acot",
    "asin": "asin", "acos": "acos", "atan": "atan",
    "sinh": "sinh", "cosh": "cosh", "tanh": "tanh", "coth": "coth", "sh": "sinh", "ch": "cosh", "th": "tanh",
    "arsinh": "asinh", "arcosh": "acosh", "artanh": "atanh",
    "ln": "ln", "log": "log", "lg": "log10", "exp": "exp", "sqrt": "sqrt", "abs": "abs",
    "sgn": "sign", "sign": "sign", "floor": "floor", "ceil": "ceil",
    "max": "max", "min": "min", "gcd": "gcd", "nwd": "gcd", "NWD": "gcd", "lcm": "lcm", "nww": "lcm", "NWW": "lcm",
    "det": "det",
}
MULTI_ARG = {"max", "min", "gcd", "lcm"}

# nazwy rozpoznawane w ciągu liter (dłuższe najpierw)
LETTER_FUNCS = sorted([k for k in FUNC_NAMES if k not in ("sh", "ch", "th", "det", "sign", "lg")] + ["pi"],
                      key=len, reverse=True)

SPF = {
    "sin": sp.sin, "cos": sp.cos, "tan": sp.tan, "cot": sp.cot, "sec": sp.sec, "csc": sp.csc,
    "asin": sp.asin, "acos": sp.acos, "atan": sp.atan, "acot": sp.acot,
    "sinh": sp.sinh, "cosh": sp.cosh, "tanh": sp.tanh, "coth": sp.coth,
    "asinh": sp.asinh, "acosh": sp.acosh, "atanh": sp.atanh,
    "exp": sp.exp, "abs": sp.Abs, "sign": sp.sign, "floor": sp.floor, "ceil": sp.ceiling,
}
INVERSE = {"sin": "asin", "cos": "acos", "tan": "atan", "cot": "acot", "sinh": "asinh", "cosh": "acosh",
           "tanh": "atanh"}

RELOPS_CMD = {r"\le": "<=", r"\leq": "<=", r"\leqslant": "<=", r"\ge": ">=", r"\geq": ">=",
              r"\geqslant": ">=", r"\ne": "!=", r"\neq": "!=", r"\lt": "<", r"\gt": ">"}
MUL_CMD = {r"\cdot", r"\times", r"\ast", r"\bullet"}
DIV_CMD = {r"\div"}
ARROWS = {r"\to", r"\rightarrow", r"\longrightarrow", r"\mapsto", r"\Rightarrow"}
SKIP_CMDS = {r"\displaystyle", r"\limits", r"\nolimits", r"\!", r"\,", r"\;", r"\:", r"\ ", r"\quad",
             r"\qquad", r"\textstyle", r"\big", r"\Big", r"\bigg", r"\Bigg", r"\middle"}


@dataclass
class Tok:
    type: str
    value: str


def preprocess(s: str) -> str:
    s = s.strip()
    s = s.replace("\u2212", "-").replace("\u00b7", r"\cdot ").replace("\u00d7", r"\times ")
    s = s.replace("\u2264", r"\le ").replace("\u2265", r"\ge ").replace("\u2260", r"\ne ")
    s = s.replace("\u03c0", r"\pi ").replace("\u221e", r"\infty ").replace("\u221a", r"\sqrt ")
    s = s.replace("\u00b2", "^2").replace("\u00b3", "^3").replace("**", "^")
    s = s.replace(">=", r"\ge ").replace("<=", r"\le ").replace("!=", r"\ne ").replace("->", r"\to ")
    s = re.sub(r"\\(m|b|B|bigg|Bigg|big|Big)?left\b", r"\\left", s)
    s = re.sub(r"\\(m|b|B|bigg|Bigg|big|Big)?right\b", r"\\right", s)
    s = re.sub(r"\\(big|Big|bigg|Bigg)[lr]\b", "", s)
    s = re.sub(r"\\[dtc]frac\b", r"\\frac", s)
    s = s.replace(r"\exponentialE", "e").replace(r"\imaginaryI", "i")
    s = s.replace(r"\differentialD", r"\mathrm{d}")
    s = re.sub(r"(\d)\{,\}(\d)", r"\1.\2", s)
    s = re.sub(r"(\d),(\d)(?=\d*\b)(?![^{]*\})", r"\1.\2", s) if re.fullmatch(r"[\d,.\s+\-*/^()]+", s) else s
    if r"\placeholder" in s:
        raise ParseError("Wyrażenie zawiera puste pole — uzupełnij je.")
    s = re.sub(r"\\text\{\s*\}", "", s)
    return s


def tokenize(s: str) -> list[Tok]:
    toks = []
    for m in TOKEN_RE.finditer(s):
        kind = m.lastgroup
        val = m.group()
        if kind == "ws":
            continue
        if kind == "cmd":
            val = val.rstrip("*")
            if val in SKIP_CMDS:
                continue
        toks.append(Tok(kind, val))
    return toks


# ------------------------------------------------------------------ kontekst

@dataclass
class Ctx:
    abs_depth: int = 0
    diff_depth: int = 0
    bound: set = field(default_factory=set)
    had_decimal: bool = False
    has_matrix: bool = False


def neg(t):
    if isinstance(t, sp.MatrixBase):
        return -t
    if t.is_Number:
        return -t
    return sp.Mul(sp.S.NegativeOne, t, evaluate=False)


def is_matrix(e):
    return isinstance(e, (sp.MatrixBase,)) or (isinstance(e, sp.Basic) and e.is_Matrix)


def mul(factors):
    factors = [f for f in factors]
    if any(is_matrix(f) for f in factors):
        r = factors[0]
        for f in factors[1:]:
            if is_matrix(f) and isinstance(f, sp.Pow) and False:
                pass
            r = r * f
        return r
    if len(factors) == 1:
        return factors[0]
    # usuń jawne 1 z przodu przy dzieleniu "1/x"
    return sp.Mul(*factors, evaluate=False)


def add(terms):
    if any(is_matrix(t) for t in terms):
        r = terms[0]
        for t in terms[1:]:
            r = r + t
        return r
    if len(terms) == 1:
        return terms[0]
    return sp.Add(*terms, evaluate=False)


def power(base, exp):
    if is_matrix(base):
        if exp == sp.Symbol("T"):
            return base.T
        if exp == -1:
            if base.det() == 0:
                raise SolveError("Macierz jest osobliwa (wyznacznik = 0) — nie ma odwrotności.")
            return base.inv()
        return base ** exp
    return sp.Pow(base, exp, evaluate=False)


# ------------------------------------------------------------------ parser

class Parser:
    def __init__(self, toks: list[Tok], ctx: Ctx):
        self.t = toks
        self.i = 0
        self.ctx = ctx

    # -- nawigacja
    def peek(self, k: int = 0) -> Tok | None:
        j = self.i + k
        return self.t[j] if j < len(self.t) else None

    def next(self) -> Tok:
        tok = self.peek()
        if tok is None:
            raise ParseError("Nieoczekiwany koniec wyrażenia.")
        self.i += 1
        return tok

    def at_end(self) -> bool:
        return self.i >= len(self.t)

    def is_sym(self, v, k=0):
        tok = self.peek(k)
        return tok is not None and tok.type == "sym" and tok.value == v

    def is_cmd(self, v, k=0):
        tok = self.peek(k)
        if tok is None or tok.type != "cmd":
            return False
        return tok.value == v if isinstance(v, str) else tok.value in v

    def expect_sym(self, v):
        tok = self.next()
        if not (tok.type == "sym" and tok.value == v):
            raise ParseError(f"Oczekiwano „{v}”, a jest „{tok.value}”.")

    def sub(self, toks, fn="expr"):
        saved = self.ctx.abs_depth, self.ctx.diff_depth
        self.ctx.abs_depth = 0
        self.ctx.diff_depth = 0
        p = Parser(toks, self.ctx)
        if not toks:
            raise ParseError("Puste pole w wyrażeniu.")
        res = p.parse_relation() if fn == "relation" else p.parse_expr()
        if not p.at_end():
            raise ParseError(f"Nie rozumiem fragmentu „{p.peek().value}”.")
        self.ctx.abs_depth, self.ctx.diff_depth = saved
        return res

    def read_group(self) -> list[Tok]:
        """Czyta {...} i zwraca tokeny wewnątrz (lub pojedynczy token)."""
        tok = self.next()
        if tok.type == "sym" and tok.value == "{":
            depth = 1
            out = []
            while True:
                t = self.next()
                if t.type == "sym" and t.value == "{":
                    depth += 1
                elif t.type == "sym" and t.value == "}":
                    depth -= 1
                    if depth == 0:
                        return out
                out.append(t)
        if tok.type == "num" and len(tok.value) > 1 and "." not in tok.value:
            # \frac12 -> 1, 2
            self.t.insert(self.i, Tok("num", tok.value[1:]))
            return [Tok("num", tok.value[0])]
        return [tok]

    def read_bracket_opt(self) -> list[Tok] | None:
        if not self.is_sym("["):
            return None
        self.next()
        out = []
        depth = 1
        while True:
            t = self.next()
            if t.type == "sym" and t.value == "[":
                depth += 1
            elif t.type == "sym" and t.value == "]":
                depth -= 1
                if depth == 0:
                    return out
            out.append(t)

    # -- poziom najwyższy
    def parse_statements(self):
        stmts = []
        while not self.at_end():
            stmts.append(self.parse_relation())
            if self.at_end():
                break
            if self.is_sym(",") or self.is_sym(";") or self.is_cmd("\\\\"):
                self.next()
                continue
            raise ParseError(f"Nie rozumiem fragmentu „{self.peek().value}”.")
        if not stmts:
            raise ParseError("Wpisz wyrażenie lub równanie.")
        return stmts

    def relop(self):
        tok = self.peek()
        if tok is None:
            return None
        if tok.type == "sym" and tok.value in ("=", "<", ">"):
            return tok.value
        if tok.type == "cmd" and tok.value in RELOPS_CMD:
            return RELOPS_CMD[tok.value]
        return None

    def parse_relation(self):
        first = self.parse_expr()
        parts, ops = [first], []
        while (op := self.relop()) is not None:
            self.next()
            ops.append(op)
            parts.append(self.parse_expr())
        if not ops:
            return first
        rels = [make_rel(op, parts[k], parts[k + 1]) for k, op in enumerate(ops)]
        if len(rels) == 1:
            return rels[0]
        return Chain(parts, ops)

    def parse_expr(self):
        terms = [self.parse_term(allow_sign=True)]
        while True:
            if self.is_sym("+"):
                self.next()
                terms.append(self.parse_term())
            elif self.is_sym("-"):
                self.next()
                terms.append(neg(self.parse_term()))
            elif self.is_cmd(r"\pm") or self.is_cmd(r"\mp"):
                raise ParseError("Znak ± nie jest obsługiwany w danych wejściowych.")
            else:
                break
        return add(terms)

    def parse_term(self, allow_sign=False):
        factors = [self.parse_unary()]
        while True:
            tok = self.peek()
            if tok is None:
                break
            if (tok.type == "sym" and tok.value == "*") or (tok.type == "cmd" and tok.value in MUL_CMD):
                self.next()
                factors.append(self.parse_unary())
            elif (tok.type == "sym" and tok.value in ("/", ":")) or (tok.type == "cmd" and tok.value in DIV_CMD):
                self.next()
                d = self.parse_unary()
                if is_matrix(d):
                    raise ParseError("Nie można dzielić przez macierz.")
                factors.append(sp.Pow(d, -1, evaluate=False))
            elif self.starts_atom():
                factors.append(self.parse_power())
            else:
                break
        return mul(factors)

    def parse_unary(self):
        if self.is_sym("-"):
            self.next()
            return neg(self.parse_unary())
        if self.is_sym("+"):
            self.next()
            return self.parse_unary()
        return self.parse_power()

    # -- czy token zaczyna atom (mnożenie domyślne)
    def at_differential(self, k=0):
        if self.ctx.diff_depth <= 0:
            return False
        t0, t1 = self.peek(k), self.peek(k + 1)
        if t0 is None:
            return False
        if t0.type == "letter" and t0.value == "d" and t1 is not None and (
                t1.type == "letter" or (t1.type == "cmd" and t1.value[1:] in GREEK)):
            return True
        if t0.type == "cmd" and t0.value in (r"\mathrm", r"\operatorname", r"\text", r"\mathit"):
            t2, t3 = self.peek(k + 2), self.peek(k + 3)
            if t1 and t1.value == "{" and t2 and t2.value == "d" and t3 and t3.value == "}":
                return True
        return False

    def starts_atom(self):
        tok = self.peek()
        if tok is None:
            return False
        if self.at_differential():
            return False
        if tok.type in ("num", "letter"):
            return True
        if tok.type == "sym":
            if tok.value in ("(", "[", "{"):
                return True
            if tok.value == "|":
                return self.ctx.abs_depth == 0
            return False
        v = tok.value
        if v in (r"\vert", r"\lvert", r"\|"):
            return self.ctx.abs_depth == 0
        if v in (r"\right", r"\end", r"\rvert", r"\rfloor", r"\rceil", r"\\") or v in ARROWS:
            return False
        if v in RELOPS_CMD or v in MUL_CMD or v in DIV_CMD or v in (r"\pm", r"\mp", r"\%"):
            return False
        return True

    # -- potęgi i postfiksy
    def parse_power(self):
        base = self.parse_postfix()
        while self.is_sym("^"):
            self.next()
            exp = self.parse_exponent()
            if exp is DEGREE:
                base = sp.Mul(base, sp.pi / 180, evaluate=False)
                continue
            base = power(base, exp)
            base = self.parse_postfix_ops(base)
        if self.is_sym("_") and False:
            pass
        return base

    def parse_exponent(self):
        if self.is_sym("("):
            self.next()
            e = self.parse_expr()
            self.expect_sym(")")
            return e
        toks = self.read_group()
        if len(toks) == 1 and toks[0].type == "cmd" and toks[0].value in (r"\circ", r"\degree"):
            return DEGREE
        if len(toks) == 1 and toks[0].type == "letter" and toks[0].value == "T" and self.ctx.has_matrix:
            return sp.Symbol("T")
        if len(toks) == 1 and toks[0].type == "sym" and toks[0].value in "+-":
            raise ParseError("Nieprawidłowy wykładnik.")
        return self.sub(toks)

    def parse_postfix(self):
        a = self.parse_atom()
        return self.parse_postfix_ops(a)

    def parse_postfix_ops(self, a):
        while True:
            if self.is_sym("!"):
                self.next()
                a = sp.factorial(a, evaluate=False)
            elif self.is_cmd(r"\%") or self.is_sym("%"):
                self.next()
                a = sp.Mul(a, sp.Rational(1, 100), evaluate=False)
            elif self.is_cmd(r"\degree") or self.is_cmd(r"\circ"):
                self.next()
                a = sp.Mul(a, sp.pi / 180, evaluate=False)
            elif self.is_sym("'"):
                raise ParseError("Zapis f' nie jest obsługiwany — użyj przycisku d/dx.")
            else:
                return a

    # -- atomy
    def parse_atom(self):
        tok = self.next()
        ty, v = tok.type, tok.value

        if ty == "num":
            if "." in v:
                self.ctx.had_decimal = True
                return sp.Rational(v)
            return sp.Integer(v)

        if ty == "letter":
            return self.parse_letters(tok)

        if ty == "sym":
            if v in ("(", "["):
                close = ")" if v == "(" else "]"
                e = self.parse_expr()
                self.expect_sym(close)
                return e
            if v == "{":
                self.i -= 1
                return self.sub(self.read_group())
            if v == "|":
                return self.parse_abs_bar("|")
            raise ParseError(f"Nieoczekiwany znak „{v}”.")

        # komendy
        if v == r"\left":
            return self.parse_left()
        if v in (r"\vert", r"\lvert", r"\|"):
            return self.parse_abs_bar(v)
        if v == r"\frac":
            return self.parse_frac()
        if v == r"\sqrt":
            n = self.read_bracket_opt()
            inner = self.sub(self.read_group())
            if n is None:
                return sp.Pow(inner, sp.Rational(1, 2), evaluate=False)
            ne = self.sub(n)
            return sp.Pow(inner, sp.Pow(ne, -1), evaluate=False)
        if v == r"\binom":
            a = self.sub(self.read_group())
            b = self.sub(self.read_group())
            return sp.binomial(a, b, evaluate=False)
        if v == r"\pi":
            return sp.pi
        if v == r"\infty":
            return sp.oo
        if v[1:] in GREEK:
            return sp.Symbol(v[1:])
        if v in (r"\operatorname", r"\mathrm", r"\text", r"\mathit", r"\textrm"):
            toks = self.read_group()
            name = "".join(t.value for t in toks)
            return self.named(name, cmd=v)
        if v in (r"\mathbf", r"\boldsymbol", r"\mathbb", r"\vec", r"\overline", r"\bar"):
            return self.sub(self.read_group())
        if v[1:] in FUNC_NAMES:
            return self.parse_function(FUNC_NAMES[v[1:]])
        if v in (r"\int", r"\iint"):
            return self.parse_integral()
        if v == r"\lim":
            return self.parse_limit()
        if v in (r"\sum", r"\prod"):
            return self.parse_sum(v == r"\prod")
        if v == r"\begin":
            return self.parse_env()
        if v == r"\lfloor":
            e = self.parse_expr()
            if self.is_cmd(r"\right"):
                self.next()
            self.next()
            return sp.floor(e)
        if v == r"\lceil":
            e = self.parse_expr()
            if self.is_cmd(r"\right"):
                self.next()
            self.next()
            return sp.ceiling(e)
        if v == r"\partial":
            raise ParseError("Użyj zapisu \\frac{d}{dx} dla pochodnej.")
        if v in (r"\cdots", r"\ldots", r"\dots"):
            raise ParseError("Wielokropek nie jest obsługiwany — użyj symbolu sumy Σ.")
        raise ParseError(f"Nieznane polecenie „{v}”.")

    def named(self, name, cmd=None):
        if name == "d":
            raise ParseError("Nieoczekiwana różniczka d.")
        if name in FUNC_NAMES:
            return self.parse_function(FUNC_NAMES[name])
        if name == "e":
            return sp.E
        if name == "i" and "i" not in self.ctx.bound:
            return sp.I
        if name in GREEK:
            return sp.Symbol(name)
        if not name:
            raise ParseError("Puste pole tekstowe.")
        if len(name) == 1 or cmd == r"\operatorname":
            return sp.Symbol(name)
        # tekst złożony z liter — spróbuj jako wyrażenie
        return self.sub(tokenize(name))

    def parse_letters(self, tok):
        # szukaj nazwy funkcji w kolejnych literach
        letters = tok.value
        j = 0
        while True:
            t = self.peek(j)
            if t is None or t.type != "letter" or len(letters) >= 7:
                break
            letters += t.value
            j += 1
        for name in LETTER_FUNCS:
            if letters.startswith(name) and len(name) > 1:
                self.i += len(name) - 1
                if name == "pi":
                    return sp.pi
                return self.parse_function(FUNC_NAMES[name])
        v = tok.value
        # indeks dolny
        if self.is_sym("_"):
            self.next()
            sub = "".join(t.value for t in self.read_group())
            return sp.Symbol(f"{v}_{sub}")
        if v in self.ctx.bound:
            return sp.Symbol(v)
        if v == "e":
            return sp.E
        if v == "i":
            return sp.I
        return sp.Symbol(v)

    def parse_abs_bar(self, opener):
        self.ctx.abs_depth += 1
        e = self.parse_expr()
        self.ctx.abs_depth -= 1
        tok = self.next()
        if tok.value not in ("|", r"\vert", r"\rvert", r"\|"):
            raise ParseError("Brak zamykającej kreski wartości bezwzględnej.")
        return sp.Abs(e, evaluate=False)

    def parse_left(self):
        d = self.next()
        dv = d.value
        if dv in ("(", "["):
            e = self.parse_expr()
            self.expect_right()
            return e
        if dv in ("|", r"\vert", r"\lvert"):
            saved = self.ctx.abs_depth
            self.ctx.abs_depth = 1
            e = self.parse_expr()
            self.ctx.abs_depth = saved
            self.expect_right()
            return sp.Abs(e, evaluate=False)
        if dv == r"\lfloor":
            e = self.parse_expr()
            self.expect_right()
            return sp.floor(e)
        if dv == r"\lceil":
            e = self.parse_expr()
            self.expect_right()
            return sp.ceiling(e)
        if dv in (r"\{", r"\lbrace", "."):
            # \left\{ układ \right.
            items = []
            while True:
                items.append(self.parse_relation())
                if self.is_sym(",") or self.is_sym(";") or self.is_cmd("\\\\"):
                    self.next()
                    continue
                break
            self.expect_right()
            if len(items) == 1 and isinstance(items[0], Cases):
                return items[0]
            if all(isinstance(it, Cases) for it in items):
                return Cases([x for it in items for x in it.items])
            return Cases(items) if len(items) > 1 else items[0]
        if dv == r"\langle":
            raise ParseError("Nawiasy kątowe nie są obsługiwane w wyrażeniach.")
        raise ParseError(f"Nieznany nawias „{dv}”.")

    def expect_right(self):
        tok = self.next()
        if tok.value != r"\right":
            raise ParseError("Brak nawiasu zamykającego.")
        self.next()  # ogranicznik

    def parse_frac(self):
        num_t = self.read_group()
        den_t = self.read_group()
        d = diff_operator(num_t, den_t)
        if d is not None:
            var, order, rest = d
            if rest:
                body = self.sub(rest)
            else:
                if self.at_end() or not self.starts_atom():
                    raise ParseError("Po d/dx wpisz funkcję, którą chcesz różniczkować.")
                body = self.parse_expr_from_operator()
            return sp.Derivative(body, (var, order))
        num = self.sub(num_t)
        den = self.sub(den_t)
        if num.is_Integer and den.is_Integer and den != 0:
            if sp.gcd(num, den) == 1 or num == 0:
                return sp.Rational(num, den)
            return sp.Mul(num, sp.Pow(den, -1, evaluate=False), evaluate=False)
        if is_matrix(num) or is_matrix(den):
            return num * den ** -1
        if num == 1:
            return sp.Pow(den, -1, evaluate=False)
        return sp.Mul(num, sp.Pow(den, -1, evaluate=False), evaluate=False)

    def parse_expr_from_operator(self):
        # operator (d/dx, lim) działa na resztę wyrażenia na tym poziomie
        return self.parse_expr()

    def parse_function(self, key):
        exp = None
        base = None
        # potęga / podstawa
        for _ in range(2):
            if self.is_sym("^"):
                self.next()
                exp = self.parse_exponent()
            elif self.is_sym("_"):
                self.next()
                base = self.sub(self.read_group())
        if exp is not None and key in INVERSE and exp == -1:
            key = INVERSE[key]
            exp = None

        # argument(y)
        if key in MULTI_ARG:
            args = self.parse_paren_args()
            fn = {"max": sp.Max, "min": sp.Min, "gcd": sp.gcd, "lcm": sp.lcm}[key]
            if key in ("gcd", "lcm"):
                r = args[0]
                for a in args[1:]:
                    r = fn(sp.sympify(r), sp.sympify(a))
                res = r
            else:
                res = fn(*args)
        else:
            arg, had_paren = self.parse_func_arg()
            res = self.apply_func(key, arg, base)
            if had_paren and self.is_sym("^") and exp is None:
                self.next()
                exp = self.parse_exponent()
        if exp is not None:
            res = sp.Pow(res, exp, evaluate=False)
        return res

    def apply_func(self, key, arg, base=None):
        if key == "ln":
            return sp.log(arg, evaluate=False)
        if key in ("log", "log10"):
            b = base if base is not None else sp.Integer(10)
            if b == sp.E:
                return sp.log(arg, evaluate=False)
            return sp.Mul(sp.log(arg, evaluate=False), sp.Pow(sp.log(b), -1, evaluate=False), evaluate=False)
        if key == "sqrt":
            return sp.Pow(arg, sp.Rational(1, 2), evaluate=False)
        if key == "det":
            if not is_matrix(arg):
                raise ParseError("det wymaga macierzy.")
            return arg.det()
        f = SPF[key]
        if isinstance(f, type) and issubclass(f, sp.Function) or f in (sp.Abs,):
            try:
                return f(arg, evaluate=False)
            except TypeError:
                return f(arg)
        return f(arg)

    def parse_paren_args(self):
        if self.is_cmd(r"\left"):
            self.next()
            self.next()
            args = [self.parse_expr()]
            while self.is_sym(","):
                self.next()
                args.append(self.parse_expr())
            self.expect_right()
            return args
        if self.is_sym("("):
            self.next()
            args = [self.parse_expr()]
            while self.is_sym(","):
                self.next()
                args.append(self.parse_expr())
            self.expect_sym(")")
            return args
        if self.is_sym("{"):
            toks = self.read_group()
            return [self.sub(toks)]
        raise ParseError("Ta funkcja wymaga argumentów w nawiasie, np. max(2, 5).")

    def parse_func_arg(self):
        tok = self.peek()
        if tok is None:
            raise ParseError("Brak argumentu funkcji.")
        if (tok.type == "cmd" and tok.value == r"\left") or (tok.type == "sym" and tok.value in "([{"):
            if tok.type == "sym" and tok.value == "{":
                inner = self.sub(self.read_group())
                # sympy-owy zapis \sin{\left(x \right)}
                return inner, True
            return self.parse_atom(), True
        # bez nawiasów: sin 2x, ln x^2 — czynniki aż do operatora lub innej funkcji
        factors = [self.parse_power()]
        while self.starts_atom():
            nt = self.peek()
            if nt.type == "cmd" and (nt.value[1:] in FUNC_NAMES or nt.value in
                                     (r"\operatorname", r"\int", r"\lim", r"\sum", r"\frac", r"\left")):
                break
            if nt.type == "letter" and self._letters_func_ahead():
                break
            if nt.type == "sym" and nt.value in "([":
                break
            factors.append(self.parse_power())
        return mul(factors), False

    def _letters_func_ahead(self):
        s = ""
        j = 0
        while (t := self.peek(j)) is not None and t.type == "letter" and j < 7:
            s += t.value
            j += 1
        return any(s.startswith(n) and len(n) > 1 for n in LETTER_FUNCS)

    def parse_script_pair(self):
        lower = upper = None
        for _ in range(2):
            if self.is_sym("_"):
                self.next()
                lower = self.read_group()
            elif self.is_sym("^"):
                self.next()
                upper = self.read_group()
        return lower, upper

    def parse_integral(self):
        lower, upper = self.parse_script_pair()
        self.ctx.diff_depth += 1
        if self.at_differential():
            body = sp.Integer(1)
        else:
            body = self.parse_expr()
        var = None
        if self.at_differential():
            var = self.consume_differential()
        self.ctx.diff_depth -= 1
        if var is None:
            fs = sorted(getattr(body, "free_symbols", set()), key=lambda s: s.name)
            var = sp.Symbol("x") if (not fs or sp.Symbol("x") in fs) else fs[0]
        if (lower is None) != (upper is None):
            raise ParseError("Całka oznaczona wymaga obu granic całkowania.")
        if lower is not None:
            a = self.sub(lower)
            b = self.sub(upper)
            return sp.Integral(body, (var, a, b))
        return sp.Integral(body, var)

    def consume_differential(self):
        tok = self.next()
        if tok.type == "cmd":  # \mathrm{d}
            self.read_group()
        nt = self.next()
        if nt.type == "letter":
            return sp.Symbol(nt.value)
        return sp.Symbol(nt.value[1:])

    def parse_limit(self):
        if not self.is_sym("_"):
            raise ParseError("Granica wymaga zapisu lim_{x→a}.")
        self.next()
        toks = self.read_group()
        idx = next((k for k, t in enumerate(toks) if t.type == "cmd" and t.value in ARROWS), None)
        if idx is None:
            raise ParseError("W granicy brakuje strzałki x → a.")
        var_t = toks[:idx]
        pt = toks[idx + 1:]
        direction = "+-"
        vals = [t.value for t in pt]
        for suffix, dr in ((["^", "{", "+", "}"], "+"), (["^", "{", "-", "}"], "-"), (["^", "+"], "+"),
                           (["^", "-"], "-"), (["+"], "+"), (["-"], "-")):
            if len(vals) > len(suffix) and vals[-len(suffix):] == suffix:
                pt = pt[:-len(suffix)]
                direction = dr
                break
        if len(var_t) != 1:
            raise ParseError("Zmienna granicy powinna być pojedynczą literą.")
        var = sp.Symbol(var_t[0].value if var_t[0].type == "letter" else var_t[0].value[1:])
        point = self.sub(pt)
        body = self.parse_expr()
        if direction == "+-" and point in (sp.oo, -sp.oo):
            direction = "-" if point == sp.oo else "+"
        return sp.Limit(body, var, point, direction)

    def parse_sum(self, is_prod):
        lower, upper = self.parse_script_pair()
        if lower is None or upper is None:
            raise ParseError("Suma wymaga zapisu Σ_{n=1}^{N}.")
        eq = next((k for k, t in enumerate(lower) if t.type == "sym" and t.value == "="), None)
        if eq is None:
            raise ParseError("W dolnej granicy sumy wpisz np. n=1.")
        name = lower[0].value
        self.ctx.bound.add(name)
        var = sp.Symbol(name, integer=True)
        lo = self.sub(lower[eq + 1:])
        hi = self.sub(upper)
        body = self.parse_term()
        self.ctx.bound.discard(name)
        body = body.subs(sp.Symbol(name), var)
        cls = sp.Product if is_prod else sp.Sum
        return cls(body, (var, lo, hi))

    def parse_env(self):
        name = "".join(t.value for t in self.read_group())
        toks = []
        depth = 0
        while True:
            t = self.next()
            if t.type == "cmd" and t.value == r"\begin":
                depth += 1
            if t.type == "cmd" and t.value == r"\end":
                if depth == 0:
                    self.read_group()
                    break
                depth -= 1
            toks.append(t)
        rows = split_tokens(toks, "\\\\")
        rows = [r for r in rows if r]
        if name in ("cases", "aligned", "align", "array", "gathered", "rcases", "split"):
            items = []
            for r in rows:
                r = [t for t in r if not (t.type == "sym" and t.value == "&")]
                if r:
                    items.append(self.sub(r, "relation"))
            return Cases(items)
        cells = [[c for c in split_tokens(r, "&")] for r in rows]
        parsed = [[self.sub(c, "relation") if c else sp.Integer(0) for c in row] for row in cells]
        if any(isinstance(c, (sp.core.relational.Relational, Chain)) for row in parsed for c in row):
            return Cases([c for row in parsed for c in row])
        width = max(len(r) for r in parsed)
        parsed = [r + [sp.Integer(0)] * (width - len(r)) for r in parsed]
        self.ctx.has_matrix = True
        M = sp.ImmutableMatrix([[sp.sympify(c) for c in r] for r in parsed])
        if name in ("vmatrix", "Vmatrix"):
            if M.rows != M.cols:
                raise ParseError("Wyznacznik istnieje tylko dla macierzy kwadratowej.")
            return DetMarker(M)
        return M


@dataclass
class DetMarker:
    """|M| — wyznacznik do policzenia z krokami."""
    matrix: sp.ImmutableMatrix


@dataclass
class Chain:
    parts: list
    ops: list


def make_rel(op, a, b):
    cls = {"=": sp.Eq, "<": sp.StrictLessThan, ">": sp.StrictGreaterThan, "<=": sp.LessThan,
           ">=": sp.GreaterThan, "!=": sp.Ne}[op]
    if is_matrix(a) or is_matrix(b):
        raise ParseError("Równania macierzowe nie są obsługiwane.")
    return cls(a, b, evaluate=False)


def split_tokens(toks, sep):
    out, cur, depth = [], [], 0
    for t in toks:
        if t.type == "sym" and t.value == "{":
            depth += 1
        elif t.type == "sym" and t.value == "}":
            depth -= 1
        elif t.type == "cmd" and t.value == r"\begin":
            depth += 1
        elif t.type == "cmd" and t.value == r"\end":
            depth -= 1
        if depth == 0 and t.value == sep and (t.type == "cmd" or t.type == "sym"):
            out.append(cur)
            cur = []
            continue
        cur.append(t)
    out.append(cur)
    return out


D_MARK = {"d"}


def _strip_d(toks):
    """Zwraca (liczba tokenów znacznika d) jeśli toks zaczyna się od d / \\mathrm{d}."""
    if not toks:
        return None
    if toks[0].type == "letter" and toks[0].value == "d":
        return 1
    if toks[0].type == "cmd" and toks[0].value in (r"\mathrm", r"\operatorname", r"\text") and len(toks) >= 4 \
            and toks[1].value == "{" and toks[2].value == "d" and toks[3].value == "}":
        return 4
    if toks[0].type == "cmd" and toks[0].value == r"\partial":
        return 1
    return None


def _order(toks, k):
    """Czyta opcjonalne ^n od pozycji k. Zwraca (order, nowa pozycja)."""
    if k < len(toks) and toks[k].value == "^":
        if k + 1 < len(toks) and toks[k + 1].value == "{":
            j = k + 2
            s = ""
            while j < len(toks) and toks[j].value != "}":
                s += toks[j].value
                j += 1
            return int(s), j + 1
        return int(toks[k + 1].value[0]), k + 2
    return 1, k


def diff_operator(num, den):
    kn = _strip_d(num)
    kd = _strip_d(den)
    if kn is None or kd is None:
        return None
    try:
        order_n, pn = _order(num, kn)
        rest = num[pn:]
        if len(den) <= kd:
            return None
        vt = den[kd]
        var = sp.Symbol(vt.value if vt.type == "letter" else vt.value[1:])
        order_d, pd = _order(den, kd + 1)
        if pd != len(den):
            return None
        if vt.type not in ("letter", "cmd"):
            return None
    except (ValueError, IndexError):
        return None
    return var, max(order_n, order_d), rest


# ------------------------------------------------------------------ API

@dataclass
class Parsed:
    statements: list
    had_decimal: bool
    func_def: tuple | None = None  # (nazwa, zmienna)


FUNC_DEF_RE = re.compile(r"^\s*([fghFGHP])\s*(?:\\left)?\(\s*([a-z])\s*(?:\\right)?\)\s*=")


def parse(latex: str) -> Parsed:
    s = preprocess(latex)
    if not s:
        raise ParseError("Wpisz wyrażenie lub równanie.")
    func_def = None
    m = FUNC_DEF_RE.match(s)
    if m:
        func_def = (m.group(1), m.group(2))
        s = s[m.end():]
    ctx = Ctx()
    toks = tokenize(s)
    p = Parser(toks, ctx)
    try:
        stmts = p.parse_statements()
    except ParseError:
        raise
    except (ValueError, TypeError, IndexError, RecursionError, sp.SympifyError) as e:
        raise ParseError("Nie udało się odczytać wyrażenia — sprawdź zapis.") from e
    # spłaszcz Cases
    if len(stmts) == 1 and isinstance(stmts[0], Cases):
        stmts = stmts[0].items
    return Parsed(stmts, ctx.had_decimal, func_def)
