// Klawiatura matematyczna w stylu kalkulatora. Każdy klawisz:
//  l: etykieta (LaTeX lub tekst), t: typedText, i: wstaw LaTeX (szablon MathLive), c: polecenie, cls: klasa
(function () {
  const K = (l, act, cls) => Object.assign({ l, cls }, act);

  const TABS = {
    "123": [
      K("x", { t: "x" }, "fn"), K("y", { t: "y" }, "fn"), K("(", { t: "(" }, "op"), K(")", { t: ")" }, "op"),
      K("<", { t: "<" }, "op"), K(">", { t: ">" }, "op"), K("\\le", { i: "\\le" }, "op"), K("\\ge", { i: "\\ge" }, "op"),

      K("7", { t: "7" }), K("8", { t: "8" }), K("9", { t: "9" }), K("\\div", { i: "\\div" }, "op"),
      K("\\frac{\\square}{\\square}", { i: "\\frac{#@}{#?}" }, "op"), K("\\square^2", { i: "#@^{2}" }, "op"),
      K("\\square^{\\square}", { i: "#@^{#?}" }, "op"), K("\\sqrt{\\square}", { i: "\\sqrt{#0}" }, "op"),

      K("4", { t: "4" }), K("5", { t: "5" }), K("6", { t: "6" }), K("\\times", { i: "\\cdot" }, "op"),
      K("\\pi", { i: "\\pi" }, "fn"), K("e", { i: "e" }, "fn"), K("\\left|\\square\\right|", { i: "\\left|#0\\right|" }, "op"),
      K("\\sqrt[n]{\\square}", { i: "\\sqrt[#?]{#0}" }, "op"),

      K("1", { t: "1" }), K("2", { t: "2" }), K("3", { t: "3" }), K("-", { t: "-" }, "op"),
      K("\\sin", { i: "\\sin\\left(#0\\right)" }, "fn"), K("\\cos", { i: "\\cos\\left(#0\\right)" }, "fn"),
      K("\\ln", { i: "\\ln\\left(#0\\right)" }, "fn"), K("\\log_a", { i: "\\log_{#?}\\left(#?\\right)" }, "fn"),

      K("0", { t: "0" }), K(".", { t: "." }), K("=", { t: "=" }, "op"), K("+", { t: "+" }, "op"),
      K("←", { c: "moveToPreviousChar" }, "op"), K("→", { c: "moveToNextChar" }, "op"),
      K("⌫", { c: "deleteBackward" }, "op"), K("⏎", { solve: true }, "accent"),
    ],
    "ƒ(x)": [
      K("\\sin", { i: "\\sin\\left(#0\\right)" }, "fn"), K("\\cos", { i: "\\cos\\left(#0\\right)" }, "fn"),
      K("\\operatorname{tg}", { i: "\\operatorname{tg}\\left(#0\\right)" }, "fn"), K("\\operatorname{ctg}", { i: "\\operatorname{ctg}\\left(#0\\right)" }, "fn"),
      K("\\arcsin", { i: "\\arcsin\\left(#0\\right)" }, "fn"), K("\\arccos", { i: "\\arccos\\left(#0\\right)" }, "fn"),
      K("\\operatorname{arctg}", { i: "\\operatorname{arctg}\\left(#0\\right)" }, "fn"), K("\\square^{\\circ}", { i: "#@^{\\circ}" }, "fn"),

      K("\\ln", { i: "\\ln\\left(#0\\right)" }, "fn"), K("\\log", { i: "\\log\\left(#0\\right)" }, "fn"),
      K("\\log_a", { i: "\\log_{#?}\\left(#?\\right)" }, "fn"), K("e^{\\square}", { i: "e^{#?}" }, "fn"),
      K("10^{\\square}", { i: "10^{#?}" }, "fn"), K("\\square^{-1}", { i: "#@^{-1}" }, "fn"),
      K("n!", { t: "!" }, "fn"), K("\\binom{n}{k}", { i: "\\binom{#?}{#?}" }, "fn"),

      K("\\left|\\square\\right|", { i: "\\left|#0\\right|" }, "op"), K("\\sqrt{\\square}", { i: "\\sqrt{#0}" }, "op"),
      K("\\sqrt[3]{\\square}", { i: "\\sqrt[3]{#0}" }, "op"), K("\\sqrt[n]{\\square}", { i: "\\sqrt[#?]{#0}" }, "op"),
      K("\\pi", { i: "\\pi" }, "fn"), K("\\infty", { i: "\\infty" }, "fn"), K("i", { i: "i" }, "fn"), K("\\%", { i: "\\%" }, "fn"),

      K("\\le", { i: "\\le" }, "op"), K("\\ge", { i: "\\ge" }, "op"), K("\\ne", { i: "\\ne" }, "op"),
      K("f(x)=", { i: "f\\left(x\\right)=" }, "fn"), K("y=", { i: "y=" }, "fn"),
      K(",", { t: "," }, "op"), K("x_{\\square}", { i: "#@_{#?}" }, "fn"), K("x", { t: "x" }, "fn"),

      K("←", { c: "moveToPreviousChar" }, "op"), K("→", { c: "moveToNextChar" }, "op"),
      K("(", { t: "(" }, "op"), K(")", { t: ")" }, "op"), K("=", { t: "=" }, "op"), K("AC", { clear: true }, "op"),
      K("⌫", { c: "deleteBackward" }, "op"), K("⏎", { solve: true }, "accent"),
    ],
    "∫ lim": [
      K("\\frac{d}{dx}", { i: "\\frac{d}{dx}\\left(#0\\right)" }, "fn"), K("\\frac{d^2}{dx^2}", { i: "\\frac{d^2}{dx^2}\\left(#0\\right)" }, "fn"),
      K("\\int", { i: "\\int #0\\,dx" }, "fn"), K("\\int_a^b", { i: "\\int_{#?}^{#?} #?\\,dx" }, "fn"),
      K("\\lim", { i: "\\lim_{x\\to #?} #?" }, "fn"), K("\\lim_{\\infty}", { i: "\\lim_{x\\to\\infty} #?" }, "fn"),
      K("\\sum", { i: "\\sum_{n=#?}^{#?} #?" }, "fn"), K("\\prod", { i: "\\prod_{n=#?}^{#?} #?" }, "fn"),

      K("\\begin{cases}\\cdot\\\\\\cdot\\end{cases}", { i: "\\begin{cases}#?\\\\#?\\end{cases}" }, "fn"),
      K("\\begin{cases}\\cdot\\\\\\cdot\\\\\\cdot\\end{cases}", { i: "\\begin{cases}#?\\\\#?\\\\#?\\end{cases}" }, "fn"),
      K("\\begin{pmatrix}\\cdot&\\cdot\\\\\\cdot&\\cdot\\end{pmatrix}", { i: "\\begin{pmatrix}#?&#?\\\\#?&#?\\end{pmatrix}" }, "fn"),
      K("\\begin{pmatrix}\\cdot&\\cdot&\\cdot\\\\\\cdot&\\cdot&\\cdot\\\\\\cdot&\\cdot&\\cdot\\end{pmatrix}", { i: "\\begin{pmatrix}#?&#?&#?\\\\#?&#?&#?\\\\#?&#?&#?\\end{pmatrix}" }, "fn"),
      K("\\begin{vmatrix}\\cdot&\\cdot\\\\\\cdot&\\cdot\\end{vmatrix}", { i: "\\begin{vmatrix}#?&#?\\\\#?&#?\\end{vmatrix}" }, "fn"),
      K("A^{-1}", { i: "#@^{-1}" }, "fn"), K("A^{T}", { i: "#@^{T}" }, "fn"), K("dx", { i: "\\,dx" }, "fn"),

      K("x", { t: "x" }, "fn"), K("y", { t: "y" }, "fn"), K("z", { t: "z" }, "fn"), K("n", { t: "n" }, "fn"),
      K("\\to", { i: "\\to" }, "op"), K("\\infty", { i: "\\infty" }, "fn"), K("e", { i: "e" }, "fn"), K("\\pi", { i: "\\pi" }, "fn"),

      K("\\frac{\\square}{\\square}", { i: "\\frac{#@}{#?}" }, "op"), K("\\square^{\\square}", { i: "#@^{#?}" }, "op"),
      K("\\sqrt{\\square}", { i: "\\sqrt{#0}" }, "op"), K("\\sin", { i: "\\sin\\left(#0\\right)" }, "fn"),
      K("\\cos", { i: "\\cos\\left(#0\\right)" }, "fn"), K("\\ln", { i: "\\ln\\left(#0\\right)" }, "fn"),
      K("(", { t: "(" }, "op"), K(")", { t: ")" }, "op"),

      K("←", { c: "moveToPreviousChar" }, "op"), K("→", { c: "moveToNextChar" }, "op"),
      K("↓", { c: "moveDown" }, "op"), K("↑", { c: "moveUp" }, "op"), K("+", { t: "+" }, "op"), K("-", { t: "-" }, "op"),
      K("⌫", { c: "deleteBackward" }, "op"), K("⏎", { solve: true }, "accent"),
    ],
    "abc": [
      ..."abcdefghijklmnopqrstuvwxyz".split("").map(ch => K(ch, { t: ch }, "fn")),
      K("\\alpha", { i: "\\alpha" }, "fn"), K("\\beta", { i: "\\beta" }, "fn"), K("\\gamma", { i: "\\gamma" }, "fn"),
      K("\\theta", { i: "\\theta" }, "fn"), K("\\lambda", { i: "\\lambda" }, "fn"), K("\\varphi", { i: "\\varphi" }, "fn"),
      K("←", { c: "moveToPreviousChar" }, "op"), K("→", { c: "moveToNextChar" }, "op"),
      K("⌫", { c: "deleteBackward" }, "op"), K("⏎", { solve: true }, "accent"),
    ],
  };

  function renderLabel(l) {
    if (/^[←→↑↓⌫⏎]$|^AC$/.test(l)) return l;
    try { return katex.renderToString(l, { throwOnError: false }); } catch { return l; }
  }

  window.MathKeyboard = {
    init(onKey) {
      const tabs = document.getElementById("kbdTabs");
      const grid = document.getElementById("kbdGrid");
      const show = (name) => {
        tabs.querySelectorAll(".kbd-tab").forEach(b => b.classList.toggle("active", b.dataset.tab === name));
        grid.innerHTML = "";
        TABS[name].forEach(k => {
          const b = document.createElement("button");
          b.className = "key " + (k.cls || "");
          b.innerHTML = renderLabel(k.l);
          b.addEventListener("mousedown", e => e.preventDefault());
          b.addEventListener("click", () => onKey(k));
          grid.appendChild(b);
        });
        localStorage.setItem("bm-kbd-tab", name);
      };
      Object.keys(TABS).forEach(name => {
        const b = document.createElement("button");
        b.className = "kbd-tab";
        b.dataset.tab = name;
        b.textContent = name;
        b.addEventListener("mousedown", e => e.preventDefault());
        b.addEventListener("click", () => show(name));
        tabs.appendChild(b);
      });
      show(TABS[localStorage.getItem("bm-kbd-tab")] ? localStorage.getItem("bm-kbd-tab") : "123");
    },
  };
})();
