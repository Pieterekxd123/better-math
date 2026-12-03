/* Silnik obliczeń w przeglądarce: Pyodide (Python w WebAssembly) + SymPy + pliki engine/*.py.
   Używany w wersji bez serwera (telefon, hosting statyczny, offline). */
const PYODIDE = "https://cdn.jsdelivr.net/pyodide/v0.27.7/full/";
importScripts(PYODIDE + "pyodide.js");

let py = null;
const status = (text) => postMessage({ status: text });

const ready = (async () => {
  status("Uruchamiam Pythona…");
  py = await loadPyodide({ indexURL: PYODIDE });
  status("Wczytuję SymPy…");
  await py.loadPackage(["micropip", "mpmath"]);
  const mp = py.pyimport("micropip");
  try {
    await mp.install("sympy==1.14.0");          // ta sama wersja co na komputerze
  } catch (e) {
    await py.loadPackage("sympy");               // zapasowo: wersja z Pyodide
  }
  status("Wczytuję silnik Better Math…");
  const base = new URL("../", self.location.href);
  const files = await (await fetch(new URL("engine-files.json", base))).json();
  py.FS.mkdirTree("/home/pyodide/engine");
  await Promise.all(files.map(async (f) => {
    const txt = await (await fetch(new URL(f, base), { cache: "no-cache" })).text();
    py.FS.writeFile("/home/pyodide/" + f, txt);
  }));
  py.runPython("import sys; sys.path.insert(0, '/home/pyodide')");
  py.runPython("import webapp; webapp.warm()");
  status("");
  postMessage({ resources: performance.getEntriesByType("resource").map(e => e.name) });
  return true;
})();

onmessage = async (ev) => {
  const { id, kind, args } = ev.data;
  try {
    await ready;
    const fn = py.globals.get("__import__")("webapp")[kind];
    const out = fn(...args);
    postMessage({ id, result: JSON.parse(out) });
  } catch (e) {
    postMessage({ id, result: { ok: false, error: "Błąd silnika: " + String(e && e.message || e).split("\n").slice(-2).join(" ") } });
  }
};

ready.catch((e) => postMessage({ fatal: "Nie udało się wczytać silnika obliczeń (" + (e && e.message || e) + "). Za pierwszym razem potrzebny jest internet." }));
