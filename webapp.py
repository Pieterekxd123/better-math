"""Most między silnikiem a przeglądarką (wersja bez serwera, Pyodide).

Odpowiada tym samym JSON-em co server.py: /api/solve, /api/pods, /api/plot.
"""
from __future__ import annotations

import json
import uuid
from collections import OrderedDict

import sympy as sp

from engine.dispatch import solve_request, pods_request
from engine.plotting import sample

PLOTS: "OrderedDict[str, dict]" = OrderedDict()


def _dump(obj) -> str:
    return json.dumps(obj, default=str, allow_nan=False) if _finite(obj) else json.dumps(obj, default=str)


def _finite(obj) -> bool:
    try:
        json.dumps(obj, default=str, allow_nan=False)
        return True
    except ValueError:
        return False


def _store_plot(plot: dict) -> dict:
    pid = uuid.uuid4().hex[:12]
    PLOTS[pid] = plot
    while len(PLOTS) > 100:
        PLOTS.popitem(last=False)
    out = {k: v for k, v in plot.items() if k != "curves"}
    out["curves"] = [{"label": c["label"]} for c in plot["curves"]]
    out["id"] = pid
    return out


def solve(latex: str, action=None, text: bool = False) -> str:
    if len(latex) > 4000:
        return _dump({"ok": False, "error": "Wyrażenie jest za długie."})
    res = solve_request(latex, action or None, bool(text))
    if res.get("ok") and res.get("plot"):
        res["plot"] = _store_plot(res["plot"])
    return _dump(res)


def pods(latex: str, action=None, text: bool = False) -> str:
    return _dump(pods_request(latex, action or None, bool(text)))


def plot(pid: str, xmin: float, xmax: float, n: int = 700) -> str:
    p = PLOTS.get(pid)
    if not p:
        return _dump({"ok": False, "error": "Wykres wygasł"})
    if not (xmax > xmin) or xmax - xmin > 1e7:
        return _dump({"ok": False})
    n = max(50, min(int(n), 1200))
    var = sp.Symbol(p["var"])
    series = []
    for c in p["curves"]:
        expr = sp.sympify(c["expr"])
        expr = expr.subs({s: var for s in expr.free_symbols if s.name == var.name})
        series.append(sample(expr, var, float(xmin), float(xmax), n))
    return json.dumps({"ok": True, "series": series})


def warm() -> str:
    solve_request("1+1")
    return "ok"
