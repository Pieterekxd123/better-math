// Interaktywny wykres na canvasie: przesuwanie, zoom kółkiem, podgląd współrzędnych.
(function () {
  const COLORS = ["#ef3e5c", "#3b82f6", "#10b981", "#f59e0b", "#8b5cf6"];

  function niceStep(span, target) {
    const raw = span / target;
    const p = Math.pow(10, Math.floor(Math.log10(raw)));
    const m = raw / p;
    return (m < 1.5 ? 1 : m < 3 ? 2 : m < 7 ? 5 : 10) * p;
  }
  function fmt(v, step) {
    if (Math.abs(v) < step / 1e6) return "0";
    const d = Math.max(0, -Math.floor(Math.log10(step)) + (step / Math.pow(10, Math.floor(Math.log10(step))) === 5 ? 0 : 0));
    return (+v.toFixed(Math.min(d, 8))).toString().replace(".", ",");
  }

  class Plot {
    constructor(container, spec) {
      this.spec = spec;
      this.series = [];
      this.view = { xmin: spec.xmin, xmax: spec.xmax, ymin: -10, ymax: 10 };
      this.autoY = true;
      const wrap = document.createElement("div");
      wrap.className = "plot-wrap";
      this.canvas = document.createElement("canvas");
      wrap.appendChild(this.canvas);
      const tools = document.createElement("div");
      tools.className = "plot-tools";
      tools.innerHTML = `<button title="Przybliż">+</button><button title="Oddal">−</button><button title="Resetuj">⟲</button>`;
      const [zi, zo, rs] = tools.querySelectorAll("button");
      zi.onclick = () => this.zoom(0.6);
      zo.onclick = () => this.zoom(1 / 0.6);
      rs.onclick = () => { this.view.xmin = spec.xmin; this.view.xmax = spec.xmax; this.autoY = true; this.fetch(); };
      wrap.appendChild(tools);
      this.tip = document.createElement("div");
      this.tip.className = "plot-tip hidden";
      wrap.appendChild(this.tip);
      container.appendChild(wrap);
      const legend = document.createElement("div");
      legend.className = "plot-legend";
      spec.curves.forEach((c, i) => {
        const s = document.createElement("span");
        s.className = "lg";
        s.style.setProperty("--c", COLORS[i % COLORS.length]);
        try { s.innerHTML = katex.renderToString(c.label, { throwOnError: false }); } catch { s.textContent = c.label; }
        legend.appendChild(s);
      });
      container.appendChild(legend);
      this.wrap = wrap;
      this.bind();
      new ResizeObserver(() => this.draw()).observe(wrap);
      this.fetch();
    }

    zoom(f, cx, cy) {
      const v = this.view;
      cx = cx ?? (v.xmin + v.xmax) / 2;
      cy = cy ?? (v.ymin + v.ymax) / 2;
      v.xmin = cx + (v.xmin - cx) * f; v.xmax = cx + (v.xmax - cx) * f;
      v.ymin = cy + (v.ymin - cy) * f; v.ymax = cy + (v.ymax - cy) * f;
      this.autoY = false;
      this.draw();
      this.scheduleFetch();
    }

    scheduleFetch() {
      clearTimeout(this._t);
      this._t = setTimeout(() => this.fetch(), 160);
    }

    async fetch() {
      const v = this.view;
      const w = this.canvas.clientWidth || 700;
      try {
        const j = await bmApi.plot(this.spec.id, v.xmin, v.xmax, Math.round(Math.min(bmApi.isStatic ? 700 : 1600, w * 1.2)));
        if (!j.ok) return;
        this.series = j.series;
        if (this.autoY) this.fitY();
        this.draw();
      } catch (e) { /* ignoruj */ }
    }

    fitY() {
      const ys = [];
      this.series.forEach(s => s.forEach(p => { if (p[1] !== null && isFinite(p[1])) ys.push(p[1]); }));
      (this.spec.points || []).forEach(p => ys.push(p.y));
      if (!ys.length) { this.view.ymin = -10; this.view.ymax = 10; return; }
      ys.sort((a, b) => a - b);
      let lo = ys[Math.floor(ys.length * 0.04)], hi = ys[Math.ceil(ys.length * 0.96) - 1];
      (this.spec.points || []).forEach(p => { lo = Math.min(lo, p.y); hi = Math.max(hi, p.y); });
      lo = Math.min(lo, 0); hi = Math.max(hi, 0);
      if (hi - lo < 1e-9) { lo -= 1; hi += 1; }
      const pad = (hi - lo) * 0.15;
      // zachowaj sensowne proporcje
      const xs = this.view.xmax - this.view.xmin;
      const H = this.canvas.clientHeight || 380, W = this.canvas.clientWidth || 700;
      let ymin = lo - pad, ymax = hi + pad;
      const eq = xs * H / W;
      if (ymax - ymin < eq * 0.6) { const c = (ymin + ymax) / 2; ymin = c - eq * 0.3; ymax = c + eq * 0.3; }
      this.view.ymin = ymin; this.view.ymax = ymax;
    }

    bind() {
      const c = this.canvas;
      let drag = null;
      c.addEventListener("pointerdown", e => {
        c.setPointerCapture(e.pointerId);
        drag = { x: e.clientX, y: e.clientY, v: { ...this.view } };
      });
      c.addEventListener("pointermove", e => {
        const r = c.getBoundingClientRect();
        if (drag) {
          const dx = (e.clientX - drag.x) / r.width * (drag.v.xmax - drag.v.xmin);
          const dy = (e.clientY - drag.y) / r.height * (drag.v.ymax - drag.v.ymin);
          this.view.xmin = drag.v.xmin - dx; this.view.xmax = drag.v.xmax - dx;
          this.view.ymin = drag.v.ymin + dy; this.view.ymax = drag.v.ymax + dy;
          this.autoY = false;
          this.draw();
          this.scheduleFetch();
        } else {
          this.hover(e.clientX - r.left, e.clientY - r.top, r);
        }
      });
      c.addEventListener("pointerup", () => { drag = null; });
      c.addEventListener("pointerleave", () => { this.tip.classList.add("hidden"); this.hoverPt = null; this.draw(); });
      c.addEventListener("wheel", e => {
        // zoom kółkiem tylko z Ctrl (albo gest pinch na touchpadzie) — inaczej przewijamy stronę
        if (!e.ctrlKey && !e.metaKey) return;
        e.preventDefault();
        const r = c.getBoundingClientRect();
        const v = this.view;
        const cx = v.xmin + (e.clientX - r.left) / r.width * (v.xmax - v.xmin);
        const cy = v.ymax - (e.clientY - r.top) / r.height * (v.ymax - v.ymin);
        this.zoom(e.deltaY > 0 ? 1.15 : 1 / 1.15, cx, cy);
      }, { passive: false });
    }

    hover(px, py, r) {
      const v = this.view;
      const x = v.xmin + px / r.width * (v.xmax - v.xmin);
      let best = null;
      this.series.forEach((s, i) => {
        if (!s.length) return;
        const idx = Math.round((x - s[0][0]) / (s[s.length - 1][0] - s[0][0]) * (s.length - 1));
        const p = s[Math.max(0, Math.min(s.length - 1, idx))];
        if (p && p[1] !== null) {
          const sy = (v.ymax - p[1]) / (v.ymax - v.ymin) * r.height;
          const d = Math.abs(sy - py);
          if (!best || d < best.d) best = { d, p, i, sy };
        }
      });
      if (best && best.d < 60) {
        this.hoverPt = best;
        this.tip.classList.remove("hidden");
        this.tip.textContent = `x = ${(+best.p[0].toPrecision(5)).toString().replace(".", ",")},  y = ${(+best.p[1].toPrecision(5)).toString().replace(".", ",")}`;
        this.tip.style.left = Math.min(px + 12, r.width - 170) + "px";
        this.tip.style.top = Math.max(best.sy - 34, 4) + "px";
      } else {
        this.hoverPt = null;
        this.tip.classList.add("hidden");
      }
      this.draw();
    }

    draw() {
      const c = this.canvas;
      const dpr = window.devicePixelRatio || 1;
      const W = c.clientWidth, H = c.clientHeight;
      if (!W || !H) return;
      if (c.width !== W * dpr) { c.width = W * dpr; c.height = H * dpr; }
      const g = c.getContext("2d");
      g.setTransform(dpr, 0, 0, dpr, 0, 0);
      const cs = getComputedStyle(document.documentElement);
      const lineC = cs.getPropertyValue("--line").trim(), muted = cs.getPropertyValue("--muted").trim();
      const textC = cs.getPropertyValue("--text").trim();
      g.clearRect(0, 0, W, H);
      const v = this.view;
      const X = x => (x - v.xmin) / (v.xmax - v.xmin) * W;
      const Y = y => (v.ymax - y) / (v.ymax - v.ymin) * H;

      // siatka
      const sx = niceStep(v.xmax - v.xmin, W / 90), sy = niceStep(v.ymax - v.ymin, H / 70);
      g.lineWidth = 1; g.strokeStyle = lineC; g.font = "12px Segoe UI, sans-serif"; g.fillStyle = muted;
      g.beginPath();
      for (let x = Math.ceil(v.xmin / sx) * sx; x <= v.xmax; x += sx) { g.moveTo(X(x), 0); g.lineTo(X(x), H); }
      for (let y = Math.ceil(v.ymin / sy) * sy; y <= v.ymax; y += sy) { g.moveTo(0, Y(y)); g.lineTo(W, Y(y)); }
      g.stroke();
      // osie
      g.strokeStyle = muted; g.lineWidth = 1.4;
      g.beginPath();
      const ax = Math.min(Math.max(Y(0), 0), H), ay = Math.min(Math.max(X(0), 0), W);
      g.moveTo(0, ax); g.lineTo(W, ax); g.moveTo(ay, 0); g.lineTo(ay, H);
      g.stroke();
      // opisy
      g.textAlign = "center"; g.textBaseline = "top";
      for (let x = Math.ceil(v.xmin / sx) * sx; x <= v.xmax; x += sx) {
        if (Math.abs(x) < sx / 2) continue;
        g.fillText(fmt(x, sx), X(x), Math.min(ax + 4, H - 16));
      }
      g.textAlign = "right"; g.textBaseline = "middle";
      for (let y = Math.ceil(v.ymin / sy) * sy; y <= v.ymax; y += sy) {
        if (Math.abs(y) < sy / 2) continue;
        g.fillText(fmt(y, sy), Math.max(ay - 5, 30), Y(y));
      }
      // zacieniowanie (całka oznaczona)
      const sh = this.spec.shade;
      if (sh && this.series[sh.curve]) {
        g.fillStyle = "rgba(239, 62, 92, .18)";
        g.beginPath();
        let started = false;
        for (const [x, y] of this.series[sh.curve]) {
          if (x < sh.a || x > sh.b || y === null) continue;
          if (!started) { g.moveTo(X(x), Y(0)); started = true; }
          g.lineTo(X(x), Y(y));
        }
        if (started) { g.lineTo(X(Math.min(sh.b, v.xmax)), Y(0)); g.closePath(); g.fill(); }
      }
      // krzywe
      this.series.forEach((s, i) => {
        g.strokeStyle = COLORS[i % COLORS.length];
        g.lineWidth = 2.6; g.lineJoin = "round";
        g.beginPath();
        let pen = false;
        for (const [x, y] of s) {
          if (y === null || !isFinite(y) || Math.abs(Y(y)) > 1e5) { pen = false; continue; }
          if (!pen) { g.moveTo(X(x), Y(y)); pen = true; } else g.lineTo(X(x), Y(y));
        }
        g.stroke();
      });
      // punkty
      (this.spec.points || []).forEach(p => {
        g.fillStyle = "#fff"; g.strokeStyle = COLORS[0]; g.lineWidth = 3;
        g.beginPath(); g.arc(X(p.x), Y(p.y), 5.5, 0, Math.PI * 2); g.fill(); g.stroke();
      });
      if (this.hoverPt) {
        const p = this.hoverPt.p;
        g.fillStyle = COLORS[this.hoverPt.i % COLORS.length];
        g.beginPath(); g.arc(X(p[0]), Y(p[1]), 5, 0, Math.PI * 2); g.fill();
      }
    }
  }

  window.BMPlot = Plot;
})();
