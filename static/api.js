/* Wspólny dostęp do silnika: przez serwer (server.py) albo w przeglądarce (wersja statyczna, window.BM_STATIC). */
(function () {
  const STATIC = !!window.BM_STATIC;
  const TIMEOUT = STATIC ? 90000 : 0;   // w telefonie obliczenia są wolniejsze niż na komputerze
  let worker = null, seq = 0, readyState = STATIC ? "loading" : "ready";
  const pending = new Map();
  const listeners = [];

  function setStatus(text) { listeners.slice().forEach(f => f(text)); }

  // pamięć offline: przekaż service workerowi adresy bibliotek pobranych przed jego startem
  function precache(urls) {
    if (!STATIC || !("serviceWorker" in navigator)) return;
    navigator.serviceWorker.ready.then(reg => reg.active && reg.active.postMessage({ precache: urls })).catch(() => {});
  }
  if (STATIC) {
    const pageResources = () => precache(performance.getEntriesByType("resource").map(e => e.name));
    window.addEventListener("load", () => { pageResources(); setTimeout(pageResources, 8000); });
  }

  function startWorker() {
    worker = new Worker("static/engine-worker.js");
    readyState = "loading";
    worker.onmessage = (ev) => {
      const d = ev.data;
      if (d.resources) { precache(d.resources); return; }
      if ("status" in d) {
        if (d.status === "") readyState = "ready";
        setStatus(d.status);
        return;
      }
      if (d.fatal) {
        readyState = "failed";
        setStatus(d.fatal);
        pending.forEach(p => p.resolve({ ok: false, error: d.fatal }));
        pending.clear();
        return;
      }
      const p = pending.get(d.id);
      if (p) { clearTimeout(p.timer); pending.delete(d.id); p.resolve(d.result); }
    };
  }

  function callWorker(kind, args, timeoutMs = TIMEOUT) {
    if (!worker || readyState === "failed") startWorker();
    return new Promise((resolve) => {
      const id = ++seq;
      // limit czasu liczony dopiero od gotowości silnika (pierwsze wczytanie może trwać dłużej)
      const arm = () => setTimeout(() => {
        if (!pending.has(id)) return;
        pending.delete(id);
        // zatrzymaj obliczenia: zakończ wątek i uruchom nowy
        worker.terminate(); worker = null;
        pending.forEach(p => p.resolve({ ok: false, error: "Przerwano z powodu innego zbyt długiego obliczenia." }));
        pending.clear();
        startWorker();
        resolve({ ok: false, error: "Obliczenia trwały zbyt długo — spróbuj uprościć zadanie." });
      }, timeoutMs);
      const entry = { resolve, timer: null };
      pending.set(id, entry);
      if (readyState === "ready") entry.timer = arm();
      else {
        const wait = (t) => { if (t === "" && pending.has(id)) { entry.timer = arm(); listeners.splice(listeners.indexOf(wait), 1); } };
        listeners.push(wait);
      }
      worker.postMessage({ id, kind, args });
    });
  }

  async function post(path, body) {
    const r = await fetch(path, { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(body) });
    return r.json();
  }

  window.bmApi = {
    isStatic: STATIC,
    onStatus(f) { listeners.push(f); },
    start() { if (STATIC && !worker) startWorker(); },
    solve: (b) => STATIC ? callWorker("solve", [b.latex, b.action, b.text]) : post("api/solve", b),
    pods: (b) => STATIC ? callWorker("pods", [b.latex, b.action, b.text], 30000) : post("api/pods", b),
    plot: (id, xmin, xmax, n) => STATIC ? callWorker("plot", [id, xmin, xmax, n], 20000)
      : fetch(`api/plot?id=${id}&xmin=${xmin}&xmax=${xmax}&n=${n}`).then(r => r.json()),
    lan: () => STATIC ? Promise.resolve({ lan: false, urls: [], static: true }) : fetch("api/lan").then(r => r.json()),
  };
})();
