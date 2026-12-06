/* Dependency-free RSI statistics for the browser. */
export function pairedT(a, b) {
  const n = Math.min(a.length, b.length), d = [];
  for (let i = 0; i < n; i++) d.push(a[i] - b[i]);
  const m = d.reduce((x, y) => x + y, 0) / n;
  const sd = Math.sqrt(d.reduce((x, y) => x + (y - m) ** 2, 0) / (n - 1));
  const se = sd / Math.sqrt(n), t = se ? m / se : 0;
  return { n, diff: m, sd, t, df: n - 1, p: se ? 2 * tSF(Math.abs(t), n - 1) : 1 };
}
// Student-t survival via continued fraction (same algorithm as the Python helper)
export function tSF(t, df) {
  const a = df / 2, b = 0.5, x = df / (df + t * t);
  const lbeta = lgamma(a) + lgamma(b) - lgamma(a + b);
  const bt = (u, v, xx) => { /* continued fraction */
    let c = 1, d = 1 - (u + v) * xx / (u + 1);
    if (Math.abs(d) < 1e-300) d = 1e-300;
    d = 1 / d; let h = d;
    for (let m = 1; m <= 200; m++) {
      const m2 = 2 * m, aa = m * (v - m) * xx / ((u - 1 + m2) * (u + m2));
      d = 1 + aa * d; d = Math.abs(d) < 1e-300 ? 1e-300 : d;
      c = 1 + aa / c; c = Math.abs(c) < 1e-300 ? 1e-300 : c;
      d = 1 / d; h *= d * c;
      const bb = -(u + m) * (u + v + m) * xx / ((u + m2) * (u + 1 + m2));
      d = 1 + bb * d; d = Math.abs(d) < 1e-300 ? 1e-300 : d;
      c = 1 + bb / c; c = Math.abs(c) < 1e-300 ? 1e-300 : c;
      d = 1 / d; const del = d * c; h *= del;
      if (Math.abs(del - 1) < 3e-12) break;
    }
    return h;
  };
  const ib = x < (a + 1) / (a + b + 2)
    ? Math.exp(Math.log(x) * a + Math.log(1 - x) * b - lbeta) * bt(a, b, x) / a
    : 1 - Math.exp(Math.log(1 - x) * b + Math.log(x) * a - lbeta) * bt(b, a, 1 - x) / b;
  return 0.5 * (1 - ib);
}
export function lgamma(z) {
  const c = [76.18009172947146, -86.50532032941677, 24.01409824083091, -1.231739572450155, .1208650973866179e-2, -.5395239384953e-5];
  let x = z, y = z, tmp = x + 5.5; tmp -= (x + .5) * Math.log(tmp);
  let ser = 1.000000000190015;
  for (let j = 0; j < 6; j++) ser += c[j] / ++y;
  return -tmp + Math.log(2.5066282746310005 * ser / x);
}
export function holm(ps) {
  const order = ps.map((p, i) => [p, i]).sort((x, y) => x[0] - y[0]);
  let prev = 0; const out = [];
  order.forEach(([p, i], rank) => { prev = Math.max(prev, Math.min(1, (ps.length - rank) * p)); out[i] = prev; });
  return out;
}
