(function () {
  const $ = (s) => document.querySelector(s);
  const state = { mode: "math", last: null, action: null, busy: false };

  const EXAMPLES = [
    ["Równanie kwadratowe", "x^2-5x+6=0"],
    ["Pochodna", "\\frac{d}{dx}\\left(x^3\\sin x\\right)"],
    ["Całka", "\\int x e^{x}\\,dx"],
    ["Całka oznaczona", "\\int_{0}^{\\pi}\\sin x\\,dx"],
    ["Granica", "\\lim_{x\\to0}\\frac{\\sin x}{x}"],
    ["Układ równań", "\\begin{cases}2x+y=5\\\\x-y=1\\end{cases}"],
    ["Nierówność", "x^2-4x+3>0"],
    ["Trygonometria", "2\\sin^2x-\\sin x-1=0"],
    ["Wykładnicze", "4^x-3\\cdot2^x-4=0"],
    ["Ułamki", "\\frac{1}{2}+\\frac{2}{3}\\cdot\\frac{3}{4}"],
    ["Analiza funkcji", "f(x)=x^3-3x"],
    ["Macierz", "\\begin{pmatrix}2&1\\\\1&3\\end{pmatrix}"],
    ["Wzór ogólny ciągu", "0,\\ 1,\\ 5,\\ 23,\\ 119,\\ \\ldots"],
    ["Badanie ciągu", "a_n=\\frac{2n+1}{n+2}"],
    ["Funkcja odwrotna", "f(x)=1-3^{-x}", "inverse"],
    ["Pochodna f⁻¹", "f(x)=x+\\ln x,\\ y_0=e+1"],
    ["Wzór Maclaurina", "\\ln(x+1)", "maclaurin"],
    ["Dokładność wzoru", "\\tan x\\approx x,\\ |x|\\le\\frac{\\pi}{12}"],
    ["Z dokładnością ε", "\\frac{1}{e},\\ \\varepsilon=10^{-3}"],
    ["Dowód nierówności", "x^4+y^4>xy\\left(x^2+y^2\\right),\\ x\\ne y"],
  ];

  // ------------------------------------------------------------ renderowanie
  const esc = (s) => String(s).replace(/[&<>"]/g, c => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
  function tex(latex, display = true) {
    if (latex.includes("\\\\") && !latex.includes("\\begin")) latex = "\\begin{gathered}" + latex + "\\end{gathered}";
    try { return katex.renderToString(latex, { displayMode: display, throwOnError: false, strict: false }); }
    catch { return esc(latex); }
  }
  function richText(text) {
    return String(text).split(/(\$[^$]+\$)/g).map(part =>
      part.startsWith("$") && part.endsWith("$") && part.length > 1 ? tex(part.slice(1, -1), false) : esc(part)).join("");
  }
  const el = (tag, cls, html) => { const e = document.createElement(tag); if (cls) e.className = cls; if (html != null) e.innerHTML = html; return e; };

  // ------------------------------------------------------------ wejście
  let mf;
  function getInput() {
    if (state.mode === "text") return $("#textInput").value.trim();
    return mf.getValue("latex").trim();
  }
  function setInput(latex) {
    if (state.mode === "text") setMode("math");
    mf.setValue(latex, { silenceNotifications: false });
    updateClear();
  }
  function updateClear() {
    const empty = !getInput();
    $("#clearBtn").classList.toggle("hidden", empty);
  }

  function setMode(m) {
    state.mode = m;
    document.querySelectorAll(".mode").forEach(b => b.classList.toggle("active", b.dataset.mode === m));
    $("#mf").classList.toggle("hidden", m !== "math");
    $("#textInput").classList.toggle("hidden", m !== "text");
    $("#hint").innerHTML = m === "math"
      ? 'Pisz jak na kartce: <kbd>/</kbd> ułamek · <kbd>^</kbd> potęga · <kbd>sqrt</kbd> pierwiastek · <kbd>pi</kbd> π · <kbd>int</kbd> całka · <kbd>Enter</kbd> rozwiąż'
      : 'Wpisz zadanie zwykłym tekstem, np. <kbd>pochodna x^2*sin(x)</kbd>, <kbd>rozwiąż x^2-4=0</kbd>, <kbd>całka 1/x</kbd>. Pytania spoza matematyki trafiają do Wolfram|Alpha (jeśli ustawiono klucz).';
    (m === "math" ? mf : $("#textInput")).focus();
    updateClear();
  }

  function onKey(k) {
    if (state.mode !== "math") setMode("math");
    if (k.solve) return solve();
    if (k.clear) { mf.setValue(""); updateClear(); mf.focus(); return; }
    if (k.c) mf.executeCommand(k.c);
    else if (k.t) mf.executeCommand(["typedText", k.t]);
    else if (k.i) mf.insert(k.i, { selectionMode: "placeholder", focus: true, format: "latex" });
    mf.focus();
    updateClear();
  }

  // ------------------------------------------------------------ rozwiązywanie
  async function solve(action = null, inputOverride = null) {
    const input = inputOverride ?? getInput();
    if (!input) { (state.mode === "math" ? mf : $("#textInput")).focus(); return; }
    if (state.busy) return;
    state.busy = true;
    window.bmSetKbd && window.bmSetKbd(true, false);
    state.last = { input, text: state.mode === "text" };
    state.action = action;
    $("#welcome").classList.add("hidden");
    const res = $("#results");
    res.innerHTML = "";
    res.append(el("div", "skeleton"), el("div", "skeleton small"));
    try {
      const data = await bmApi.solve({ latex: input, action, text: state.mode === "text" });
      render(data);
      if (data.ok && !action) pushHistory(input, state.mode === "text");
    } catch (e) {
      render({ ok: false, error: bmApi.isStatic ? "Błąd silnika obliczeń — odśwież stronę."
        : "Brak połączenia z serwerem. Czy server.py jest uruchomiony?" });
    } finally {
      state.busy = false;
    }
  }

  function render(d) {
    const res = $("#results");
    res.innerHTML = "";
    if (!d.ok) {
      const c = el("div", "card error-card");
      c.append(el("div", "msg", esc(d.error || "Coś poszło nie tak.")));
      c.append(el("div", "tip", "Wskazówka: sprawdź nawiasy i znaki. Ułamek wpiszesz klawiszem <kbd>/</kbd>, potęgę <kbd>^</kbd>, a mnożenie możesz pominąć (np. <kbd>2x</kbd>)."));
      res.append(c);
      return;
    }
    if (d.wolfram) return renderWolfram(d.wolfram);

    // --- odpowiedź
    const a = el("div", "card answer-card");
    a.append(el("div", "title", esc(stripDollar(d.title))));
    if (d.interpretation) a.append(el("div", "interp", "Interpretacja: " + tex(d.interpretation, false)));
    const ans = el("div", "answer");
    (d.answer || []).forEach(x => ans.append(el("div", "", tex(x, true))));
    a.append(ans);
    if (d.approx && d.approx.length) {
      const ap = el("div", "approx");
      d.approx.forEach(x => ap.append(el("div", "", tex(x, false))));
      a.append(ap);
    }
    if (d.note) a.append(el("div", "note", richText(d.note)));
    if (d.actions && d.actions.length) {
      const acts = el("div", "actions");
      d.actions.forEach(act => {
        const b = el("button", "chip" + ((state.action === act.id) ? " active" : ""), richText(act.label));
        b.onclick = () => solve(act.id, state.last.input);
        acts.append(b);
      });
      a.append(acts);
    }
    res.append(a);

    // --- kroki
    const methods = d.methods && d.methods.length ? d.methods : [{ name: "", steps: d.steps || [] }];
    if (methods.some(m => m.steps && m.steps.length)) {
      const sc = el("div", "card");
      const head = el("div", "steps-head");
      head.append(el("h3", "", "Kroki rozwiązania"));
      const right = el("div", "method-tabs");
      const body = el("div");
      const showMethod = (i) => {
        right.querySelectorAll(".chip").forEach((b, j) => b.classList.toggle("active", i === j));
        body.innerHTML = "";
        body.append(renderSteps(methods[i].steps, false));
        if (d.answer && d.answer.length) {
          const fin = el("div", "final-step", d.answer.map(x => tex(x, false)).join("&emsp;"));
          body.append(fin);
        }
      };
      if (methods.length > 1) {
        methods.forEach((m, i) => {
          const b = el("button", "chip", esc(m.name));
          b.onclick = () => showMethod(i);
          right.append(b);
        });
      }
      const all = el("button", "link-btn", "Rozwiń wszystkie wyjaśnienia");
      all.onclick = () => {
        const open = all.dataset.open !== "1";
        body.querySelectorAll(".substeps").forEach(s => s.classList.toggle("hidden", !open));
        body.querySelectorAll(".why-btn").forEach(b => b.textContent = open ? "Ukryj ▴" : "Jak? ▾");
        all.dataset.open = open ? "1" : "0";
        all.textContent = open ? "Zwiń wyjaśnienia" : "Rozwiń wszystkie wyjaśnienia";
      };
      right.append(all);
      head.append(right);
      sc.append(head, body);
      res.append(sc);
      showMethod(0);
    }

    // --- wykres
    if (d.plot) {
      const pc = el("div", "card");
      pc.append(el("h3", "", "Wykres"));
      res.append(pc);
      new BMPlot(pc, d.plot);
    }

    // --- dodatkowe informacje
    loadPods();
  }

  function stripDollar(s) { return String(s).replace(/\$/g, ""); }

  function renderSteps(steps, sub) {
    const ol = el("ol", sub ? "substeps hidden" : "steps");
    steps.forEach(s => {
      const li = el("li", "step");
      li.append(el("div", "step-text", richText(s.text)));
      if (s.latex) li.append(el("div", "step-math", tex(s.latex, true)));
      if (s.substeps && s.substeps.length) {
        const btn = el("button", "why-btn", "Jak? ▾");
        const inner = renderSteps(s.substeps, true);
        btn.onclick = () => {
          inner.classList.toggle("hidden");
          btn.textContent = inner.classList.contains("hidden") ? "Jak? ▾" : "Ukryj ▴";
        };
        li.append(btn, inner);
      }
      ol.append(li);
    });
    return ol;
  }

  async function loadPods() {
    const res = $("#results");
    const holder = el("div");
    holder.append(el("div", "skeleton small"));
    res.append(holder);
    try {
      const d = await bmApi.pods({ latex: state.last.input, action: state.action, text: state.last.text });
      holder.innerHTML = "";
      if (!d.ok || !d.pods || !d.pods.length) return;
      holder.append(el("div", "pods-title", "Więcej informacji"));
      const grid = el("div", "pods");
      grid.style.marginTop = "10px";
      d.pods.forEach(p => {
        const c = el("div", "pod");
        c.append(el("h4", "", richText(p.title)));
        c.append(el("div", "v", p.latex ? tex(p.latex, true) : esc(p.text || "")));
        if (p.action) {
          const b = el("button", "chip go", "Pokaż kroki");
          b.onclick = () => solve(p.action, state.last.input);
          c.append(b);
        }
        grid.append(c);
      });
      holder.append(grid);
    } catch { holder.innerHTML = ""; }
  }

  function renderWolfram(pods) {
    const res = $("#results");
    res.append(el("div", "pods-title", "Wyniki z Wolfram|Alpha"));
    pods.forEach(p => {
      const c = el("div", "card wa-pod");
      c.append(el("h3", "", esc(p.title)));
      p.subpods.forEach(s => {
        if (s.img) { const im = el("img"); im.src = s.img; im.alt = s.text || p.title; c.append(im); }
        else if (s.text) c.append(el("div", "v", esc(s.text)));
      });
      res.append(c);
    });
  }

  // ------------------------------------------------------------ historia
  function getHistory() { try { return JSON.parse(localStorage.getItem("bm-history") || "[]"); } catch { return []; } }
  function pushHistory(input, text) {
    const h = getHistory().filter(x => x.input !== input);
    h.unshift({ input, text, t: Date.now() });
    localStorage.setItem("bm-history", JSON.stringify(h.slice(0, 60)));
  }
  function showHistory() {
    const list = $("#historyList");
    list.innerHTML = "";
    const h = getHistory();
    if (!h.length) list.append(el("p", "note", "Brak zapisanych zadań."));
    h.forEach(item => {
      const b = el("button", "h-item", item.text ? esc(item.input) : tex(item.input, false));
      b.onclick = () => {
        $("#historyPanel").classList.add("hidden");
        if (item.text) { setMode("text"); $("#textInput").value = item.input; }
        else { setMode("math"); mf.setValue(item.input); }
        updateClear();
        solve();
      };
      list.append(b);
    });
    $("#historyPanel").classList.remove("hidden");
  }

  // ------------------------------------------------------------ start
  async function init() {
    await customElements.whenDefined("math-field");
    mf = $("#mf");
    mf.mathVirtualKeyboardPolicy = "manual";
    mf.smartFence = true;
    mf.smartSuperscript = true;
    mf.defaultMode = "math";
    mf.placeholder = "\\text{Wpisz zadanie…}";
    try { mf.menuItems = []; } catch { }
    mf.inlineShortcuts = {
      ...mf.inlineShortcuts,
      tg: "\\operatorname{tg}", ctg: "\\operatorname{ctg}", arctg: "\\operatorname{arctg}",
      arcctg: "\\operatorname{arcctg}", ln: "\\ln", log: "\\log", sqrt: "\\sqrt{#?}", cbrt: "\\sqrt[3]{#?}",
      int: "\\int", lim: "\\lim_{x\\to #?}", inf: "\\infty", oo: "\\infty", deg: "^{\\circ}",
      ddx: "\\frac{d}{dx}", pi: "\\pi", "<=": "\\le", ">=": "\\ge", "!=": "\\ne", "->": "\\to",
    };
    window.mathVirtualKeyboard && (window.mathVirtualKeyboard.visible = false);

    mf.addEventListener("input", updateClear);
    mf.addEventListener("beforeinput", e => {
      if (e.inputType === "insertLineBreak") { e.preventDefault(); solve(); }
    });
    mf.addEventListener("keydown", e => {
      if (e.key === "Enter") { e.preventDefault(); solve(); }
    }, true);
    $("#textInput").addEventListener("keydown", e => { if (e.key === "Enter") solve(); });
    $("#textInput").addEventListener("input", updateClear);
    $("#solveBtn").onclick = () => solve();
    $("#clearBtn").onclick = () => {
      if (state.mode === "math") mf.setValue(""); else $("#textInput").value = "";
      updateClear();
      $("#results").innerHTML = "";
      $("#welcome").classList.remove("hidden");
      (state.mode === "math" ? mf : $("#textInput")).focus();
    };
    document.querySelectorAll(".mode").forEach(b => b.onclick = () => setMode(b.dataset.mode));
    $("#historyBtn").onclick = showHistory;
    $("#historyClose").onclick = () => $("#historyPanel").classList.add("hidden");
    $("#historyClear").onclick = () => { localStorage.removeItem("bm-history"); showHistory(); };

    // klawiatura
    MathKeyboard.init(onKey);
    const kbd = $("#kbd");
    const setKbd = (hidden, remember = true) => {
      kbd.classList.toggle("collapsed", hidden);
      document.body.classList.toggle("kbd-hidden", hidden);
      if (remember) localStorage.setItem("bm-kbd-hidden", hidden ? "1" : "0");
    };
    window.bmSetKbd = setKbd;
    setKbd(localStorage.getItem("bm-kbd-hidden") === "1");
    $("#kbdToggle").onclick = () => setKbd(!kbd.classList.contains("collapsed"));
    // po rozwiązaniu klawiatura się chowa; kliknięcie w pole ją przywraca
    mf.addEventListener("pointerdown", () => {
      if (localStorage.getItem("bm-kbd-hidden") !== "1") setKbd(false, false);
    });
    $("#kbdToggle").addEventListener("mousedown", e => e.preventDefault());

    // przykłady
    const ex = $("#examples");
    EXAMPLES.forEach(([name, latex, action]) => {
      const b = el("button", "example", `<small>${esc(name)}</small>${tex(latex, false)}`);
      b.onclick = () => { setMode("math"); mf.setValue(latex); updateClear(); solve(action || null); };
      ex.append(b);
    });

    // otwieranie na telefonie (przycisk widoczny tylko na komputerze, na którym działa serwer)
    const isLocal = ["localhost", "127.0.0.1", "[::1]", "::1"].includes(location.hostname);
    if (bmApi.isStatic) {
      // wersja bez serwera: silnik wczytuje się w tle; pokaż postęp
      const pill = el("div", "engine-status hidden");
      document.body.append(pill);
      let offlineMsg = "", offlineTimer = null;
      const show = (t) => { pill.textContent = t; pill.classList.toggle("hidden", !t); };
      bmApi.onStatus(t => {
        show(t || offlineMsg);
        if (!t) pill.classList.toggle("ok", offlineMsg.startsWith("✓"));
      });
      bmApi.onOffline((st, n, total) => {
        clearTimeout(offlineTimer);
        pill.classList.remove("ok");
        if (st === "downloading") offlineMsg = `Zapisuję do pracy offline… ${Math.round(100 * n / total)}%`;
        else if (st === "ready-new") {
          offlineMsg = "✓ Gotowe — działa też bez internetu";
          offlineTimer = setTimeout(() => { offlineMsg = ""; show(""); }, 5000);
        } else if (st === "missing") {
          offlineMsg = navigator.onLine ? "Nie udało się zapisać wszystkiego offline — otwórz ponownie z internetem" : "";
          offlineTimer = setTimeout(() => { offlineMsg = ""; show(""); }, 6000);
        } else offlineMsg = "";
        show(offlineMsg);
        pill.classList.toggle("ok", offlineMsg.startsWith("✓"));
      });
      bmApi.start();
      if ("serviceWorker" in navigator && location.protocol !== "file:") {
        navigator.serviceWorker.register("sw.js").catch(() => {});
      }
    }
    if (isLocal || bmApi.isStatic) {
      $("#phoneBtn").classList.remove("hidden");
      $("#phoneBtn").onclick = showPhone;
      $("#phoneClose").onclick = () => $("#phoneModal").classList.add("hidden");
      $("#phoneModal").addEventListener("click", e => { if (e.target.id === "phoneModal") $("#phoneModal").classList.add("hidden"); });
      if (new URLSearchParams(location.search).get("telefon")) showPhone();
    }

    // ?q= w adresie
    const q = new URLSearchParams(location.search).get("q");
    if (q) { mf.setValue(q); solve(); }
    mf.focus();
  }

  function loadQrLib() {
    if (window.qrcode) return Promise.resolve();
    return new Promise((ok, fail) => {
      const s = document.createElement("script");
      s.src = "https://cdn.jsdelivr.net/npm/qrcode-generator@1.4.4/qrcode.min.js";
      s.onload = ok; s.onerror = fail;
      document.head.append(s);
    });
  }

  async function showPhone() {
    const body = $("#phoneBody");
    $("#phoneModal").classList.remove("hidden");
    body.innerHTML = "<p class='phone-note'>Sprawdzam adres w sieci…</p>";
    let info;
    try { info = await bmApi.lan(); } catch { info = { lan: false, urls: [] }; }
    if (info.static) info = { lan: true, urls: [location.href.split(/[?#]/)[0]], static: true };
    if (!info.lan || !info.urls.length) {
      body.innerHTML = `<p class="phone-note">Serwer działa teraz tylko dla tego komputera.
        Zamknij go i uruchom plik <code>Better Math na telefon.bat</code>
        (albo <code>python server.py --phone</code>). Potem kliknij tę ikonę jeszcze raz — pojawi się kod QR.</p>`;
      return;
    }
    const url = info.urls[0];
    let qrHtml = "";
    try {
      await loadQrLib();
      const qr = qrcode(0, "M"); qr.addData(url); qr.make();
      qrHtml = `<div class="qr">${qr.createSvgTag({ cellSize: 5, margin: 0, scalable: true })}</div>`;
    } catch { /* bez internetu — zostaje sam adres */ }
    const others = info.urls.slice(1).map(u => `<div class="phone-url" style="font-size:14px;opacity:.7">${esc(u)}</div>`).join("");
    if (info.static) {
      body.innerHTML = `${qrHtml}<div class="phone-url">${esc(url)}</div>
        <p class="phone-note">Ta wersja liczy w samej przeglądarce — działa wszędzie, bez komputera i serwera.<br>
        Zeskanuj kod telefonem, a potem menu przeglądarki → <b>Dodaj do ekranu głównego</b>.
        Po pierwszym wczytaniu działa także bez internetu.</p>`;
      return;
    }
    body.innerHTML = `${qrHtml}<div class="phone-url">${esc(url)}</div>${others}
      <p class="phone-note">1. Telefon musi być w <b>tej samej sieci Wi-Fi</b> co komputer.<br>
      2. Zeskanuj kod aparatem albo wpisz adres w przeglądarce telefonu.<br>
      3. Żeby mieć ikonę jak aplikacja: menu przeglądarki → <b>Dodaj do ekranu głównego</b>.<br>
      Nie działa? Gdy Windows zapyta o zaporę, zezwól na <b>sieci prywatne</b>. Jeśli to możliwe, spróbuj adresu z drugiej linii.</p>`;
  }

  // za szerokie wzory (wąski ekran telefonu) — pomniejsz, żeby zmieściły się w karcie; resztę można przewinąć
  const FIT_SEL = ".answer > div, .step-math, .final-step, .interp, .approx, .pod .v";
  function fitMath(root = document) {
    root.querySelectorAll(FIT_SEL).forEach(box => {
      const k = box.querySelector(".katex-display > .katex, .katex");
      if (!k) return;
      box.style.fontSize = "";
      const avail = (box.closest(".answer") || box).clientWidth - 4;
      const need = box.scrollWidth;
      if (avail > 0 && need > avail) {
        const base = parseFloat(getComputedStyle(box).fontSize);
        box.style.fontSize = Math.max(base * 0.55, base * avail / need) + "px";
      }
    });
  }
  let fitQueued = false;
  const queueFit = () => { if (!fitQueued) { fitQueued = true; requestAnimationFrame(() => { fitQueued = false; fitMath(); }); } };
  window.addEventListener("DOMContentLoaded", () => {
    new MutationObserver(queueFit).observe($("#results"), { childList: true, subtree: true });
    window.addEventListener("resize", queueFit);
  });

  window.addEventListener("DOMContentLoaded", init);
})();
