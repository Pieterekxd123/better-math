/* Service worker: zapamiętuje stronę, silnik i biblioteki, żeby po pierwszym wczytaniu działało offline.
   Plik generuje build_web.py (wstawia wersję i listy plików). */
const CACHE = "better-math-58ee9b4d9f";      // własne pliki — nowa wersja przy każdej przebudowie
const LIB = "better-math-lib-v2";             // biblioteki z CDN (stałe wersje) — nie kasowane przy aktualizacji
const LOCAL = ["./", "index.html", "manifest.webmanifest", "engine-files.json", "webapp.py", "engine/__init__.py", "engine/algebra.py", "engine/analysis.py", "engine/arith.py", "engine/calculus.py", "engine/dispatch.py", "engine/equations.py", "engine/inverse.py", "engine/latex_parser.py", "engine/limits.py", "engine/matrices.py", "engine/plotting.py", "engine/proofs.py", "engine/sequences.py", "engine/series.py", "engine/systems.py", "engine/taylor.py", "engine/util.py", "static/api.js", "static/app.js", "static/config.js", "static/engine-worker.js", "static/icon-180.png", "static/icon-192.png", "static/icon-512.png", "static/index.html", "static/keyboard.js", "static/manifest.webmanifest", "static/plot.js", "static/style.css"];
const LIBS = [
 "https://cdn.jsdelivr.net/pyodide/v0.27.7/full/pyodide.js",
 "https://cdn.jsdelivr.net/pyodide/v0.27.7/full/pyodide.asm.js",
 "https://cdn.jsdelivr.net/pyodide/v0.27.7/full/pyodide.asm.wasm",
 "https://cdn.jsdelivr.net/pyodide/v0.27.7/full/python_stdlib.zip",
 "https://cdn.jsdelivr.net/pyodide/v0.27.7/full/pyodide-lock.json",
 "https://cdn.jsdelivr.net/pyodide/v0.27.7/full/mpmath-1.3.0-py3-none-any.whl",
 "https://files.pythonhosted.org/packages/a2/09/77d55d46fd61b4a135c444fc97158ef34a095e5681d0a6c10b75bf356191/sympy-1.14.0-py3-none-any.whl",
 "https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/katex.min.css",
 "https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/katex.min.js",
 "https://cdn.jsdelivr.net/npm/mathlive@0.111.4/mathlive.min.js",
 "https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/fonts/KaTeX_AMS-Regular.woff2",
 "https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/fonts/KaTeX_Caligraphic-Bold.woff2",
 "https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/fonts/KaTeX_Caligraphic-Regular.woff2",
 "https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/fonts/KaTeX_Fraktur-Bold.woff2",
 "https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/fonts/KaTeX_Fraktur-Regular.woff2",
 "https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/fonts/KaTeX_Main-Bold.woff2",
 "https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/fonts/KaTeX_Main-BoldItalic.woff2",
 "https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/fonts/KaTeX_Main-Italic.woff2",
 "https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/fonts/KaTeX_Main-Regular.woff2",
 "https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/fonts/KaTeX_Math-BoldItalic.woff2",
 "https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/fonts/KaTeX_Math-Italic.woff2",
 "https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/fonts/KaTeX_SansSerif-Bold.woff2",
 "https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/fonts/KaTeX_SansSerif-Italic.woff2",
 "https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/fonts/KaTeX_SansSerif-Regular.woff2",
 "https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/fonts/KaTeX_Script-Regular.woff2",
 "https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/fonts/KaTeX_Size1-Regular.woff2",
 "https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/fonts/KaTeX_Size2-Regular.woff2",
 "https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/fonts/KaTeX_Size3-Regular.woff2",
 "https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/fonts/KaTeX_Size4-Regular.woff2",
 "https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/fonts/KaTeX_Typewriter-Regular.woff2"
];                        // pełna lista bibliotek potrzebnych offline
const CDN_HOSTS = ["cdn.jsdelivr.net", "files.pythonhosted.org"];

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

let downloading = null;
async function downloadLibs() {
  const cache = await caches.open(LIB);
  for (const u of LIBS) {
    try {
      if (await cache.match(u, { ignoreVary: true })) continue;
      const res = await fetch(u, { mode: "cors" });
      if (res.ok) await cache.put(u, res);
    } catch { /* bez sieci — spróbujemy przy następnym uruchomieniu */ }
  }
}

// strona prosi o pobranie bibliotek (po każdym uruchomieniu, dopóki czegoś brakuje)
self.addEventListener("message", (e) => {
  if (e.data && e.data.precacheLibs) {
    downloading = downloading || downloadLibs().finally(() => { downloading = null; });
    e.waitUntil(downloading);
  }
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
        return (await cache.match(req, { ignoreSearch: true, ignoreVary: true }))
          || (req.mode === "navigate" && await cache.match("./"))
          || Response.error();
      }
    })());
  } else if (CDN_HOSTS.includes(url.hostname)) {
    // biblioteki: stałe wersje — najpierw z pamięci
    e.respondWith((async () => {
      const cache = await caches.open(LIB);
      const hit = await cache.match(req.url, { ignoreVary: true });
      if (hit) return hit;
      const res = await fetch(req);
      if (res.ok && res.type !== "opaque") cache.put(req.url, res.clone());
      return res;
    })());
  }
});
