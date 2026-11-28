/* Motor Montecarlo minero (port de core/modelo.py y core/estadistica.py). Sin dependencias. */
(function (root) {
const G = 31.1035;
const clamp = (x, a, b) => Math.min(Math.max(x, a), b);
function rng(seed) {
  let a = seed >>> 0;
  const r = () => { a = (a + 0x6D2B79F5) | 0; let t = Math.imul(a ^ (a >>> 15), 1 | a); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
  r.norm = () => { let u = 0; while (!u) u = r(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * r()); };
  return r;
}
function ncdf(x) {
  const z = Math.abs(x); let c;
  if (z > 37) c = 0; else {
    const e = Math.exp(-z * z / 2);
    if (z < 7.07106781186547) {
      let b = 0.0352624965998911 * z + 0.700383064443688; b = b * z + 6.37396220353165; b = b * z + 33.912866078383;
      b = b * z + 112.079291497871; b = b * z + 221.213596169931; b = b * z + 220.206867912376; c = e * b;
      let d = 0.0883883476483184 * z + 1.75566716318264; d = d * z + 16.064177579207; d = d * z + 86.7807322029461;
      d = d * z + 296.564248779674; d = d * z + 637.333633378831; d = d * z + 793.826512519948; d = d * z + 440.413735824752; c /= d;
    } else { let b = z + 0.65; b = z + 4 / b; b = z + 3 / b; b = z + 2 / b; b = z + 1 / b; c = e / b / 2.506628274631; }
  }
  return x > 0 ? 1 - c : c;
}
const A = [-39.69683028665376, 220.9460984245205, -275.9285104469687, 138.357751867269, -30.66479806614716, 2.506628277459239];
const B = [-54.47609879822406, 161.5858368580409, -155.6989798598866, 66.80131188771972, -13.28068155288572];
const C = [-0.007784894002430293, -0.3223964580411365, -2.400758277161838, -2.549732539343734, 4.374664141464968, 2.938163982698783];
const D = [0.007784695709041462, 0.3224671290700398, 2.445134137142996, 3.754408661907416];
function nppf(p) {
  if (p <= 0) return -Infinity; if (p >= 1) return Infinity;
  let x;
  if (p < 0.02425) { const q = Math.sqrt(-2 * Math.log(p)); x = (((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5]) / ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1); }
  else if (p > 1 - 0.02425) { const q = Math.sqrt(-2 * Math.log(1 - p)); x = -(((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5]) / ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1); }
  else { const q = p - 0.5, r = q * q; x = (((((A[0] * r + A[1]) * r + A[2]) * r + A[3]) * r + A[4]) * r + A[5]) * q / (((((B[0] * r + B[1]) * r + B[2]) * r + B[3]) * r + B[4]) * r + 1); }
  const e = ncdf(x) - p, u = e * 2.5066282746310002 * Math.exp(x * x / 2);
  return x - u / (1 + x * u / 2);
}
const LC = [0.99999999999980993, 676.5203681218851, -1259.1392167224028, 771.32342877765313, -176.61502916214059, 12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7];
function lg(z) { z -= 1; let x = LC[0]; for (let i = 1; i < 9; i++) x += LC[i] / (z + i); const t = z + 7.5; return 0.5 * Math.log(2 * Math.PI) + (z + 0.5) * Math.log(t) - t + Math.log(x); }
function bcf(x, a, b) {
  const T = 1e-300, qab = a + b, qap = a + 1, qam = a - 1; let c = 1, d = 1 - qab * x / qap;
  if (Math.abs(d) < T) d = T; d = 1 / d; let h = d;
  for (let m = 1; m <= 300; m++) {
    const m2 = 2 * m; let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
    d = 1 + aa * d; if (Math.abs(d) < T) d = T; c = 1 + aa / c; if (Math.abs(c) < T) c = T; d = 1 / d; h *= d * c;
    aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
    d = 1 + aa * d; if (Math.abs(d) < T) d = T; c = 1 + aa / c; if (Math.abs(c) < T) c = T; d = 1 / d; const del = d * c; h *= del;
    if (Math.abs(del - 1) < 3e-16) break;
  }
  return h;
}
function betai(x, a, b) {
  if (x <= 0) return 0; if (x >= 1) return 1;
  const bt = Math.exp(lg(a + b) - lg(a) - lg(b) + a * Math.log(x) + b * Math.log(1 - x));
  return x < (a + 1) / (a + b + 2) ? bt * bcf(x, a, b) / a : 1 - bt * bcf(1 - x, b, a) / b;
}
function bppf(u, a, b) { let lo = 0, hi = 1; for (let i = 0; i < 48; i++) { const m = (lo + hi) / 2; if (betai(m, a, b) < u) lo = m; else hi = m; } return (lo + hi) / 2; }
function tri(u, lo, mo, hi) {
  if (hi <= lo) return lo; mo = clamp(mo, lo, hi); const c = (mo - lo) / (hi - lo);
  return u < c ? lo + Math.sqrt(u * (hi - lo) * (mo - lo)) : hi - Math.sqrt((1 - u) * (hi - lo) * (hi - mo));
}
function pert(u, lo, mo, hi) {
  if (hi <= lo) return lo; mo = clamp(mo, lo, hi);
  return lo + (hi - lo) * bppf(u, 1 + 4 * (mo - lo) / (hi - lo), 1 + 4 * (hi - mo) / (hi - lo));
}
function tnorm(u, a, b, loc, sc) { const pa = ncdf(a), pb = ncdf(b); return loc + sc * nppf(pa + u * (pb - pa)); }
function lhs(n, r) {
  const p = new Uint32Array(n); for (let i = 0; i < n; i++) p[i] = i;
  for (let i = n - 1; i > 0; i--) { const j = Math.floor(r() * (i + 1)); const t = p[i]; p[i] = p[j]; p[j] = t; }
  const u = new Float64Array(n); for (let i = 0; i < n; i++) u[i] = clamp((p[i] + r()) / n, 1e-9, 1 - 1e-9); return u;
}
function factorPrecio(u, s) {
  const lo = 1 + s.precioMin / 100, mo = 1 + s.precioModa / 100, hi = 1 + s.precioMax / 100, d = s.precioDist;
  return Float64Array.from(u, (x) => {
    if (d === "Triangular") return tri(x, lo, mo, hi);
    if (d === "PERT") return pert(x, lo, mo, hi);
    if (d === "Uniforme") return lo + (hi - lo) * x;
    if (d === "Normal") { const sd = Math.max(s.precioSd / 100, 1e-9); return tnorm(x, (0.05 - 1) / sd, Infinity, 1, sd); }
    const cv = Math.max(s.precioSd / 100, 1e-9), s2 = Math.log1p(cv * cv); return Math.exp(-s2 / 2 + Math.sqrt(s2) * nppf(x));
  });
}
function certeza(u, base, s) {
  const dl = s.certezaDelta / 100; if (dl <= 0) return Float64Array.from(u, () => base);
  const lo = Math.max(0, base - dl), hi = Math.min(1, base + dl), d = s.certezaDist;
  return Float64Array.from(u, (x) => clamp(d === "Triangular" ? tri(x, lo, base, hi) : d === "PERT" ? pert(x, lo, base, hi) : d === "Uniforme" ? lo + (hi - lo) * x : tnorm(x, -base / dl, (1 - base) / dl, base, dl), 0, 1));
}
/* esc: [{nombre, zonas:[{zona,tms,ley,rec,precio,costo,cert}]}] -> {nombre: {util, onzas, cert:{zona:Float64Array}}, ...} */
function simular(esc, s) {
  const n = s.nIter, r = rng(s.semilla), fp = factorPrecio(lhs(n, r), s);
  const zg = Float64Array.from({ length: n }, () => r.norm()), rho = clamp(s.rho, 0, 0.99), cache = {};
  const sorteo = (k) => cache[k] || (cache[k] = rho > 0
    ? Float64Array.from(zg, (z) => clamp(ncdf(Math.sqrt(rho) * z + Math.sqrt(1 - rho) * r.norm()), 1e-9, 1 - 1e-9)) : lhs(n, r));
  const out = {};
  for (const e of esc) {
    const util = new Float64Array(n), onzas = new Float64Array(n), cert = {}, uz = {};
    for (const z of e.zonas) {
      const c = certeza(sorteo(s.compartir ? z.zona : e.nombre + "|" + z.zona), z.cert / 100, s); cert[z.zona] = c; const uzz = (uz[z.zona] = new Float64Array(n));
      for (let i = 0; i < n; i++) {
        const fl = 1 - (s.perdida / 100) * (1 - c[i]), oz = z.tms * z.ley * fl * (z.rec / 100) / G;
        const u1 = oz * z.precio * fp[i] - z.costo * z.tms; onzas[i] += oz; uzz[i] = u1; util[i] += u1;
      }
    }
    out[e.nombre] = { util, onzas, cert, uz, fp };
  }
  return out;
}
function plan(e) { return e.zonas.reduce((a, z) => a + z.tms * z.ley * (z.rec / 100) / G * z.precio - z.costo * z.tms, 0); }
function pondCert(e) { const t = e.zonas.reduce((a, z) => a + z.tms, 0); return t ? e.zonas.reduce((a, z) => a + z.tms * z.cert, 0) / t : 0; }
const sorted = (x) => Float64Array.from(x).sort();
function pctl(sx, p) { const k = (sx.length - 1) * p / 100, f = Math.floor(k), c = Math.min(f + 1, sx.length - 1); return sx[f] + (sx[c] - sx[f]) * (k - f); }
const mean = (x) => { let s = 0; for (const v of x) s += v; return s / x.length; };
function sd(x) { const m = mean(x); let s = 0; for (const v of x) s += (v - m) ** 2; return Math.sqrt(s / (x.length - 1)); }
const probGE = (x, u) => { let k = 0; for (const v of x) if (v >= u) k++; return k / x.length; };
function probMejor(res) {
  const nom = Object.keys(res), n = res[nom[0]].util.length, w = Object.fromEntries(nom.map((k) => [k, 0]));
  for (let i = 0; i < n; i++) { let b = nom[0]; for (const k of nom) if (res[k].util[i] > res[b].util[i]) b = k; w[b]++; }
  for (const k of nom) w[k] /= n; return w;
}
function rangos(x) {
  const n = x.length, idx = Array.from({ length: n }, (_, i) => i).sort((a, b) => x[a] - x[b]), r = new Float64Array(n);
  for (let i = 0; i < n;) { let j = i; while (j + 1 < n && x[idx[j + 1]] === x[idx[i]]) j++; for (let k = i; k <= j; k++) r[idx[k]] = (i + j) / 2 + 1; i = j + 1; }
  return r;
}
function corr(a, b) { const ma = mean(a), mb = mean(b); let sab = 0, sa = 0, sb = 0; for (let i = 0; i < a.length; i++) { sab += (a[i] - ma) * (b[i] - mb); sa += (a[i] - ma) ** 2; sb += (b[i] - mb) ** 2; } return sa > 0 && sb > 0 ? sab / Math.sqrt(sa * sb) : 0; }
function tornado(r) {
  const ru = rangos(r.util), v = [["Precio", corr(rangos(r.fp), ru)]];
  for (const z in r.cert) v.push(["Certeza " + z, corr(rangos(r.cert[z]), ru)]);
  return v.filter((t) => t[1] !== 0).sort((a, b) => Math.abs(a[1]) - Math.abs(b[1]));
}
root.Motor = { factorPrecio, simular, plan, pondCert, sorted, pctl, mean, sd, probGE, probMejor, tornado, ncdf, nppf, bppf, tri, pert, tnorm, rng, rangos, corr };
if (typeof module !== "undefined") module.exports = root.Motor;
})(typeof window !== "undefined" ? window : globalThis);
