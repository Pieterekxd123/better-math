/* Service worker: zapamiętuje stronę, silnik i Pyodide, żeby po pierwszym wczytaniu działało offline.
   Plik generuje build_web.py (wstawia wersję i listę plików). */
const CACHE = "better-math-77a3b42130";      // własne pliki — nowa wersja przy każdej przebudowie
const LIB = "better-math-lib-v1";             // biblioteki z CDN (stałe wersje) — nie kasowane przy aktualizacji
const LOCAL = ["./", "index.html", "manifest.webmanifest", "engine-files.json", "webapp.py", "engine/__init__.py", "engine/algebra.py", "engine/analysis.py", "engine/arith.py", "engine/calculus.py", "engine/dispatch.py", "engine/equations.py", "engine/inverse.py", "engine/latex_parser.py", "engine/limits.py", "engine/matrices.py", "engine/plotting.py", "engine/proofs.py", "engine/sequences.py", "engine/series.py", "engine/systems.py", "engine/taylor.py", "engine/util.py", "static/api.js", "static/app.js", "static/config.js", "static/engine-worker.js", "static/icon-180.png", "static/icon-192.png", "static/icon-512.png", "static/index.html", "static/keyboard.js", "static/manifest.webmanifest", "static/plot.js", "static/style.css"];
const CDN_HOSTS = ["cdn.jsdelivr.net", "pypi.org", "files.pythonhosted.org"];

self.addEventListener("install", (e) => {
  self.skipWaiting();
  e.waitUntil(caches.open(CACHE).then((c) => c.addAll(LOCAL)));
});

self.addEventListener("activate", (e) => {
  e.waitUntil((async () => {
    for (const k of await caches.keys()) if (k !== CACHE && k !== LIB && k.startsWith("better-math-")) await caches.delete(k);
    await self.clients.claim();
  })());
});

// strona przysyła adresy bibliotek pobranych, zanim service worker zaczął działać (pierwsze wejście)
self.addEventListener("message", (e) => {
  const urls = (e.data && e.data.precache) || [];
  e.waitUntil((async () => {
    const cache = await caches.open(LIB);
    for (const u of urls) {
      try {
        if (!CDN_HOSTS.includes(new URL(u).hostname) || await cache.match(u)) continue;
        const res = await fetch(u, { mode: "cors" });
        if (res.ok) await cache.put(u, res);
      } catch { /* pominięte — spróbujemy przy następnym wejściu */ }
    }
  })());
});

self.addEventListener("fetch", (e) => {
  const req = e.request;
  if (req.method !== "GET") return;
  const url = new URL(req.url);
  if (url.origin === self.location.origin) {
    // własne pliki: najpierw sieć (aktualizacje), bez sieci — z pamięci
    e.respondWith((async () => {
      const cache = await caches.open(CACHE);
      try {
        const res = await fetch(req, { cache: "no-cache" });
        if (res.ok) cache.put(req, res.clone());
        return res;
      } catch {
        return (await cache.match(req, { ignoreSearch: true })) || (await cache.match("./")) || Response.error();
      }
    })());
  } else if (CDN_HOSTS.includes(url.hostname)) {
    // biblioteki (Pyodide, SymPy, KaTeX, MathLive): stałe wersje — najpierw z pamięci
    e.respondWith((async () => {
      const cache = await caches.open(LIB);
      const hit = await cache.match(req);
      if (hit) return hit;
      const res = await fetch(req);
      if (res.ok || res.type === "opaque") cache.put(req, res.clone());
      return res;
    })());
  }
});
