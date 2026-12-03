/* Wspólny dostęp do silnika: przez serwer (server.py) albo w przeglądarce (wersja statyczna, window.BM_STATIC). */
(function () {
  const STATIC = !!window.BM_STATIC;
  const TIMEOUT = STATIC ? 90000 : 0;   // w telefonie obliczenia są wolniejsze niż na komputerze
  let worker = null, seq = 0, readyState = STATIC ? "loading" : "ready";
  const pending = new Map();
  const listeners = [];
  const offlineListeners = [];

  function setStatus(text) { listeners.slice().forEach(f => f(text)); }
  function setOffline(state, done, total) { offlineListeners.forEach(f => f(state, done, total)); }

  // ---------------------------------------------------------------- tryb offline
  // Lista bibliotek (offline-libs.json) jest ta sama, którą zna service worker. Strona prosi go o pobranie
  // brakujących plików i sprawdza w pamięci, ile już jest — dopóki nie ma wszystkich.
  async function offlineCheck() {
    if (!STATIC || !("serviceWorker" in navigator) || !window.caches) return;
    let libs;
    try { libs = await (await fetch("offline-libs.json")).json(); } catch { return; }
    const reg = await navigator.serviceWorker.ready;
    const count = async () => {
      const c = await caches.open("better-math-lib-v2");
      let n = 0;
      for (const u of libs) if (await c.match(u, { ignoreVary: true })) n++;
      return n;
    };
    let n = await count();
    if (n === libs.length) { setOffline("ready", n, libs.length); return; }
    if (!navigator.onLine) { setOffline("missing", n, libs.length); return; }
    (reg.active || navigator.serviceWorker.controller)?.postMessage({ precacheLibs: true });
    setOffline("downloading", n, libs.length);
    for (let i = 0; i < 240 && n < libs.length; i++) {   // do 8 minut
      await new Promise(r => setTimeout(r, 2000));
      const m = await count();
      if (m !== n) { n = m; setOffline("downloading", n, libs.length); }
      if (i % 15 === 14) (reg.active || navigator.serviceWorker.controller)?.postMessage({ precacheLibs: true });
    }
    setOffline(n === libs.length ? "ready-new" : "missing", n, libs.length);
  }

  // ---------------------------------------------------------------- silnik w Web Workerze
  function startWorker() {
    worker = new Worker("static/engine-worker.js");
    readyState = "loading";
    worker.onmessage = (ev) => {
      const d = ev.data;
      if (d.resources) return;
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
    onOffline(f) { offlineListeners.push(f); },
    start() {
      if (!STATIC || worker) return;
      startWorker();
      // sprawdzanie pamięci offline po wczytaniu silnika (żeby nie konkurować o łącze)
      const go = (t) => { if (t === "") { listeners.splice(listeners.indexOf(go), 1); offlineCheck(); } };
      listeners.push(go);
    },
    solve: (b) => STATIC ? callWorker("solve", [b.latex, b.action, b.text]) : post("api/solve", b),
    pods: (b) => STATIC ? callWorker("pods", [b.latex, b.action, b.text], 30000) : post("api/pods", b),
    plot: (id, xmin, xmax, n) => STATIC ? callWorker("plot", [id, xmin, xmax, n], 20000)
      : fetch(`api/plot?id=${id}&xmin=${xmin}&xmax=${xmax}&n=${n}`).then(r => r.json()),
    lan: () => STATIC ? Promise.resolve({ lan: false, urls: [], static: true }) : fetch("api/lan").then(r => r.json()),
  };
})();
