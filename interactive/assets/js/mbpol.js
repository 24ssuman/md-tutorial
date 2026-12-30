/* The physics part of MB-pol for a few rigid water molecules, evaluated live in the browser.
 *
 * Own implementation of the published equations and parameters:
 *   Babin, Leforestier, Paesani, JCTC 9, 5395 (2013); Babin, Medders, Paesani, JCTC 10, 1599 (2014)   (MB-pol)
 *   Zhu, Paesani, JCTC 21, 6950 (2025)                                                                 (PIFS baseline)
 * Units: Angstrom, kcal/mol, elementary charges.
 *
 * DATA holds geometries and tabulated values computed with MBX 1.4.2 (MB-pol) by assets/code/mbx_reference.py.
 * The polynomials are not evaluated here.  The browser physics agrees with MBX to better than 0.001 kcal/mol
 * along the dimer scan (1.8-9 A).
 *   dimer.scan  [R_OO, switched 2B polynomial, polynomial without the switch]
 *   trimer.scan [R_OO, total 2B energy, 3B induction, switched 3B polynomial]
 *   hole        [dx, r(H...O), 1B, 2B polynomial, dispersion, electrostatics + induction]
 */
(function () {
  "use strict";
  const DATA = {"dimer":{"a":[[0.068734,0.006163,-0.102246],[1.014443,0.005286,0.08468],[-0.351305,0.006169,0.757475]],"b":[[2.975485,0.00434,0.174119],[3.344754,0.763855,-0.279241],[3.344623,-0.755217,-0.279265]],"qa":[0.0,0.576369,0.577303,-1.153672],"qb":[0.0,0.577636,0.577637,-1.155272],"scan":[[1.2,49906.0,49906.0],[1.3,13491.0,13491.0],[1.4,4661.5,4661.5],[1.5,1960.2,1960.2],[1.6,969.85,969.85],[1.7,544.4,544.4],[1.8,333.65,333.65],[1.9,216.03,216.03],[2.0,144.31,144.31],[2.1,97.974,97.974],[2.2,66.997,66.997],[2.3,45.909,45.909],[2.4,31.432,31.432],[2.45,25.985,25.985],[2.5,21.465,21.465],[2.55,17.716,17.716],[2.6,14.606,14.606],[2.65,12.029,12.029],[2.7,9.894,9.894],[2.75,8.1272,8.1272],[2.8,6.666,6.666],[2.85,5.4585,5.4585],[2.9,4.4616,4.4616],[2.95,3.6392,3.6392],[3.0,2.9614,2.9614],[3.05,2.4034,2.4034],[3.1,1.9445,1.9445],[3.15,1.5676,1.5676],[3.2,1.2584,1.2584],[3.25,1.0051,1.0051],[3.3,0.79805,0.79805],[3.35,0.62909,0.62909],[3.4,0.49155,0.49155],[3.45,0.37992,0.37992],[3.5,0.28961,0.28961],[3.55,0.21684,0.21684],[3.6,0.1585,0.1585],[3.65,0.112,0.112],[3.7,0.075205,0.075205],[3.75,0.046356,0.046356],[3.8,0.02399,0.02399],[3.85,0.0069041,0.0069041],[3.9,-0.0059006,-0.0059006],[3.95,-0.015248,-0.015248],[4.0,-0.02182,-0.02182],[4.1,-0.028792,-0.028792],[4.2,-0.030241,-0.030241],[4.3,-0.028492,-0.028492],[4.4,-0.025108,-0.025108],[4.5,-0.021122,-0.021122],[4.6,-0.017089,-0.017195],[4.7,-0.013399,-0.013735],[4.8,-0.010368,-0.010966],[4.9,-0.0081313,-0.0089897],[5.0,-0.0066778,-0.0078235],[5.1,-0.0058973,-0.0074284],[5.2,-0.00562,-0.0077304],[5.3,-0.0056519,-0.0086353],[5.4,-0.005805,-0.01004],[5.5,-0.0059188,-0.011838],[5.6,-0.0058743,-0.013927],[5.7,-0.0056018,-0.016214],[5.8,-0.005081,-0.018612],[5.9,-0.0043374,-0.021044],[6.0,-0.0034339,-0.023448],[6.1,-0.0024607,-0.025769],[6.2,-0.0015239,-0.027963],[6.3,-0.00073405,-0.029996],[6.4,-0.00019602,-0.031842],[6.5,0.0,-0.033485],[6.6,0.0,-0.034913],[6.7,0.0,-0.036122],[6.8,0.0,-0.03711],[6.9,0.0,-0.037882],[7.0,0.0,-0.038446],[7.1,0.0,-0.03881],[7.2,0.0,-0.038986],[7.3,0.0,-0.038988],[7.4,0.0,-0.038829],[7.5,0.0,-0.038523],[7.6,0.0,-0.038085],[7.7,0.0,-0.037529],[7.8,0.0,-0.036869],[7.9,0.0,-0.036118],[8.0,0.0,-0.035291],[8.1,0.0,-0.034398],[8.2,0.0,-0.033451],[8.3,0.0,-0.032461],[8.4,0.0,-0.031437],[8.5,0.0,-0.030389],[8.6,0.0,-0.029324],[8.7,0.0,-0.028249],[8.8,0.0,-0.027172],[8.9,0.0,-0.026098],[9.0,0.0,-0.025032]]},"trimer":{"W":[[[1.618884,-0.034614,0.104813],[1.006289,0.711134,0.01467],[2.254412,0.231389,0.768509]],[[-0.774086,1.404213,-0.091171],[-1.117288,0.498509,-0.054335],[-1.16202,1.794631,-0.874356]],[[-0.837871,-1.386811,0.066003],[0.113557,-1.244858,0.179288],[-1.101346,-1.974529,0.773609]]],"q":[[0.0,0.57651,0.578112,-1.154622],[0.0,0.576218,0.577742,-1.15396],[0.0,0.577098,0.578576,-1.155674]],"scan":[[2.4,3.5545,-8.0053,-0.1074],[2.5,-4.8187,-5.9162,0.0936],[2.6,-9.7993,-4.3887,0.2002],[2.7,-12.527,-3.2854,0.2336],[2.8,-13.7505,-2.4833,0.2232],[2.9,-13.9908,-1.892,0.1932],[3.0,-13.6171,-1.4502,0.1588],[3.1,-12.8867,-1.1168,0.1275],[3.2,-11.9737,-0.8636,0.1016],[3.3,-10.9914,-0.6709,0.0807],[3.4,-10.01,-0.5243,0.0635],[3.5,-9.0708,-0.4124,0.0489],[3.6,-8.1951,-0.327,0.0363],[3.7,-7.3927,-0.2613,0.0255],[3.8,-6.6653,-0.2106,0.0167],[3.9,-6.0108,-0.171,0.0099],[4.0,-5.4249,-0.14,0.0052],[4.1,-4.902,-0.1154,0.0022],[4.2,-4.4363,-0.0958,0.0007],[4.3,-4.0222,-0.08,0.0001],[4.4,-3.6544,-0.0672,0.0],[4.5,-3.3279,-0.0568,0.0],[4.6,-3.0381,-0.0482,0.0],[4.7,-2.7808,-0.0411,0.0],[4.8,-2.5525,-0.0352,0.0],[4.9,-2.3497,-0.0303,0.0],[5.0,-2.1692,-0.0262,0.0]]},"hole":[[-0.3,2.26,114.009,1.721,-1.284,-3.695],[-0.25,2.211,67.776,1.974,-1.383,-4.106],[-0.2,2.161,37.212,2.286,-1.498,-4.56],[-0.15,2.112,17.912,2.656,-1.633,-5.061],[-0.1,2.062,6.7,3.083,-1.791,-5.616],[-0.05,2.013,1.291,3.57,-1.977,-6.23],[-0.0,1.963,0.029,4.116,-2.197,-6.911],[0.05,1.914,1.71,4.724,-2.458,-7.668],[0.1,1.864,5.449,5.395,-2.768,-8.508],[0.15,1.815,10.597,6.129,-3.14,-9.434],[0.2,1.766,16.672,6.928,-3.588,-10.442],[0.25,1.716,23.315,7.791,-4.128,-11.516],[0.3,1.667,30.263,8.716,-4.784,-12.63],[0.35,1.618,37.316,9.704,-5.585,-13.754],[0.4,1.569,44.328,10.754,-6.567,-14.867],[0.45,1.52,51.19,11.868,-7.778,-15.954],[0.5,1.471,57.821,13.054,-9.28,-17.001],[0.55,1.422,64.162,14.327,-11.153,-17.984],[0.6,1.373,70.172,15.708,-13.502,-18.877],[0.65,1.324,75.825,17.237,-16.462,-19.645],[0.7,1.275,81.104,18.969,-20.215,-20.258],[0.75,1.227,86.001,20.976,-24.996,-20.696],[0.8,1.178,90.511,23.355,-31.12,-20.944],[0.85,1.13,94.634,26.211,-38.998,-21.002],[0.9,1.081,98.368,29.653,-49.178,-20.876],[0.95,1.033,101.712,33.749,-62.383,-20.58],[1.0,0.986,104.668,38.467,-79.562,-20.141],[1.05,0.938,107.235,43.552,-101.967,-19.597],[1.1,0.891,109.419,48.321,-131.23,-18.999],[1.15,0.844,111.232,51.317,-169.464,-18.415],[1.2,0.797,112.691,49.738,-219.378,-17.924],[1.25,0.751,113.823,38.513,-284.384,-17.608],[1.3,0.705,114.664,8.833,-368.697,-17.546],[1.35,0.66,115.257,-54.168,-477.365,-17.804],[1.4,0.615,115.649,-174.986,-616.182,-18.424],[1.45,0.572,115.891,-393.138,-791.371,-19.425],[1.5,0.529,116.032,-771.03,-1008.91,-20.797],[1.55,0.488,116.116,-1404.841,-1273.314,-22.502],[1.6,0.449,116.181,-2438.193,-1585.758,-24.476],[1.65,0.413,116.259,-4076.2,-1941.525,-26.638],[1.7,0.379,116.37,-6592.248,-2327.161,-28.895]]};
  const P = {
    KE: 332.0637, gammaM: 0.426706882, alphaO: 1.310, alphaH: 0.294, aCC: 0.4, aCD: 0.4, aDD: 0.055, aDD_OH: 0.626,
    C6: { OO: 237.3212, OH: 83.49557, HH: 20.09359 },
    d6: { OO: 9.295486, OH: 9.775202, HH: 9.406475 },                 // MB-pol: dispersion almost undamped
    d6pifs: { OO: 3.65, OH: 4.45, HH: 5.70 },                         // MB-pol(PIFS): damped
    A: { OO: 8210.553, OH: 5416.965, HH: 920.8020 }, B: { OO: 2.995190, OH: 3.980398, HH: 3.526388 },
    r2i: 4.5, r2o: 6.5, r3o: 4.5,
  };
  const kind = (i, j) => (i + j === 0 ? "OO" : i * j === 0 ? "OH" : "HH");
  const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
  const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  const dist = (a, b) => Math.hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);

  /** Upper incomplete gamma function Gamma(3/4, x). */
  const G34 = 1.2254167024651776;
  function gammaUpper34(x) {
    const s = 0.75;
    if (x < 1.75) { let t = 1 / s, sum = t; for (let n = 1; n < 200; n++) { t *= x / (s + n); sum += t; if (t < 1e-16 * sum) break; } return G34 - sum * Math.exp(-x + s * Math.log(x || 1e-300)); }
    let b = x + 1 - s, c = 1e300, d = 1 / b, h = d;
    for (let i = 1; i < 300; i++) { const an = -i * (i - s); b += 2; d = 1 / (an * d + b); c = b + an / c; const del = d * c; h *= del; if (Math.abs(del - 1) < 1e-15) break; }
    return Math.exp(-x + s * Math.log(x)) * h;
  }
  /** Thole screening factors (multiply the bare Coulomb tensors); u = r / A. */
  const S1 = (u, a) => 1 - Math.exp(-a * u ** 4);
  const S0 = (u, a) => S1(u, a) + Math.pow(a, 0.25) * u * gammaUpper34(a * u ** 4);
  const S2 = (u, a) => S1(u, a) - (4 * a / 3) * u ** 4 * Math.exp(-a * u ** 4);
  /** Tang-Toennies damping of order 6. */
  function tt6(x) { let t = 1, s = 1; for (let n = 1; n <= 6; n++) { t *= x / n; s += t; } return 1 - Math.exp(-x) * s; }
  /** Cosine switch: 1 for t < 0, 0 for t >= 1. */
  const sw = (t) => (t <= 0 ? 1 : t >= 1 ? 0 : 0.5 * (1 + Math.cos(Math.PI * t)));
  const s2 = (R) => sw((R - P.r2i) / (P.r2o - P.r2i));
  const s3 = (ab, ac, bc) => { const x = sw(ab / P.r3o), y = sw(ac / P.r3o), z = sw(bc / P.r3o); return x * y + x * z + y * z; };

  const mSite = (w) => w[0].map((o, k) => (1 - P.gammaM) * o + (P.gammaM / 2) * (w[1][k] + w[2][k]));
  const shift = (w, d) => w.map((r) => [r[0] + d[0], r[1] + d[1], r[2] + d[2]]);

  function solve(M, f) {                                               // Gaussian elimination with partial pivoting
    const n = f.length, A = M.map((r, i) => Float64Array.from([...r, f[i]]));
    for (let c = 0; c < n; c++) {
      let p = c; for (let r = c + 1; r < n; r++) if (Math.abs(A[r][c]) > Math.abs(A[p][c])) p = r;
      [A[c], A[p]] = [A[p], A[c]];
      for (let r = c + 1; r < n; r++) { const m = A[r][c] / A[c][c]; if (m) for (let k = c; k <= n; k++) A[r][k] -= m * A[c][k]; }
    }
    const x = new Float64Array(n);
    for (let r = n - 1; r >= 0; r--) { let s = A[r][n]; for (let k = r + 1; k < n; k++) s -= A[r][k] * x[k]; x[r] = s / A[r][r]; }
    return x;
  }

  /** Field of the permanent charges, dipole coupling matrix and permanent energy for molecules [{w, q}]. */
  function build(mols, o) {
    o = o || {}; const damp = o.thole !== false, S = [];
    mols.forEach((m, k) => { const x = [...m.w, mSite(m.w)]; x.forEach((r, i) => S.push({ r, i, m: k, q: m.q[i], a: i === 0 ? P.alphaO : i < 3 ? P.alphaH : 0, f: i % 3 === 0 ? P.alphaO : P.alphaH })); });
    let perm = 0; const pol = S.filter((s) => s.a > 0), n = pol.length, F = new Float64Array(3 * n), T = Array.from({ length: 3 * n }, () => new Float64Array(3 * n));
    for (let i = 0; i < S.length; i++) for (let j = i + 1; j < S.length; j++) if (S[i].m !== S[j].m) { const r = dist(S[i].r, S[j].r), u = r / Math.pow(S[i].f * S[j].f, 1 / 6); perm += (P.KE * S[i].q * S[j].q * (damp ? S0(u, P.aCC) : 1)) / r; }
    pol.forEach((s, a) => {
      S.forEach((t) => { if (t.m === s.m || !t.q) return; const d = sub(s.r, t.r), r = Math.hypot(...d), g = (t.q * (damp ? S1(r / Math.pow(s.f * t.f, 1 / 6), P.aCD) : 1)) / r ** 3; for (let k = 0; k < 3; k++) F[3 * a + k] += g * d[k]; });
      pol.forEach((t, b) => {
        if (a === b) return; const d = sub(s.r, t.r), r = Math.hypot(...d), u = r / Math.pow(s.f * t.f, 1 / 6), ad = s.m === t.m && (s.i === 0 || t.i === 0) ? P.aDD_OH : P.aDD, e1 = damp ? S1(u, ad) : 1, e2 = damp ? S2(u, ad) : 1;
        for (let k = 0; k < 3; k++) for (let l = 0; l < 3; l++) T[3 * a + k][3 * b + l] = (3 * e2 * d[k] * d[l]) / r ** 5 - (k === l ? e1 / r ** 3 : 0);
      });
    });
    return { perm, F, T, alpha: pol.map((s) => s.a), pol };
  }
  const uind = (mu, F) => { let s = 0; for (let i = 0; i < F.length; i++) s += mu[i] * F[i]; return -0.5 * P.KE * s; };
  function elec(mols, o) {
    const B = build(mols, o), n = B.F.length, M = B.T.map((row, i) => Array.from(row, (v, j) => (i === j ? 1 / B.alpha[(i / 3) | 0] : 0) - v)), mu = solve(M, B.F);
    return { perm: B.perm, ind: uind(mu, B.F), mu, B, n };
  }
  /** Iterative solvers. Returns the energy and the largest dipole error (e*Angstrom) after every iteration. */
  function iterate(mols, o) {
    const ex = elec(mols, o), { B, n } = ex, al = (i) => B.alpha[(i / 3) | 0], Tm = (v) => B.T.map((r) => { let s = 0; for (let j = 0; j < n; j++) s += r[j] * v[j]; return s; });
    const out = [], rec = (mu) => { let e = 0; for (let i = 0; i < n; i++) e = Math.max(e, Math.abs(mu[i] - ex.mu[i])); out.push({ err: e, ind: uind(mu, B.F) }); return e; };
    let mu = B.F.map((f, i) => al(i) * f); rec(mu);
    const N = o.max || 60;
    if (o.method === "cg") {
      const Am = (v) => { const t = Tm(v); return v.map((x, i) => x / al(i) - t[i]); };
      let r = Am(mu).map((x, i) => B.F[i] - x), z = r.map((x, i) => x * al(i)), p = z.slice(), rz = r.reduce((s, x, i) => s + x * z[i], 0);
      for (let k = 0; k < N; k++) {
        const Ap = Am(p), a = rz / p.reduce((s, x, i) => s + x * Ap[i], 0); mu = mu.map((x, i) => x + a * p[i]); r = r.map((x, i) => x - a * Ap[i]);
        if (rec(mu) < 1e-12) break; z = r.map((x, i) => x * al(i)); const rn = r.reduce((s, x, i) => s + x * z[i], 0), be = rn / rz; rz = rn; p = z.map((x, i) => x + be * p[i]);
      }
    } else {
      const w = o.mix || 1;
      for (let k = 0; k < N; k++) { const t = Tm(mu); mu = mu.map((x, i) => (1 - w) * x + w * al(i) * (B.F[i] + t[i])); const e = rec(mu); if (e < 1e-12 || e > 1e6 || !isFinite(e)) break; }
    }
    return { trace: out, exact: ex };
  }
  /** Pairwise dispersion between two molecules. damp: 'mbpol' | 'pifs' | 'none'. */
  function disp(a, b, damp) {
    let e = 0; for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) { const k = kind(i, j), r = dist(a[i], b[j]), f = damp === "none" ? 1 : tt6((damp === "pifs" ? P.d6pifs : P.d6)[k] * r); e -= (f * P.C6[k]) / r ** 6; }
    return e;
  }
  function bornMayer(a, b) { let e = 0; for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) { const k = kind(i, j); e += P.A[k] * Math.exp(-P.B[k] * dist(a[i], b[j])); } return e; }

  const D = DATA.dimer, u0 = sub(D.b[0], D.a[0]), R0 = Math.hypot(...u0);
  /** The MB-pol dimer minimum with the second molecule moved along the O-O line to separation R (molecules rigid). */
  const dimerAt = (R) => [{ w: D.a, q: D.qa }, { w: shift(D.b, u0.map((x) => (x * (R - R0)) / R0)), q: D.qb }];
  const W = DATA.trimer.W, cen = [0, 1, 2].map((k) => (W[0][0][k] + W[1][0][k] + W[2][0][k]) / 3), RT = 2.79994;
  /** The cyclic trimer expanded or contracted uniformly (molecules rigid). */
  const trimerAt = (R) => W.map((w, i) => ({ w: shift(w, sub(w[0], cen).map((x) => x * (R / RT - 1))), q: DATA.trimer.q[i] }));

  window.MBP = { P, DATA, S0, S1, S2, tt6, sw, s2, s3, mSite, elec, iterate, disp, bornMayer, dimerAt, trimerAt, R0, dist, dot, solve };
})();
