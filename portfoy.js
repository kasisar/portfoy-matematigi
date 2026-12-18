/*
 * Portföy matematiği (tarayıcıda çalışır): Markowitz (1952) + Merton (1972)
 *  1 r_t = (P_t - P_{t-1}) / P_{t-1}           5 E(R_p) = w'μ
 *  2 μ_i = (1/T) Σ r_it                        6 σ_p² = w'Σw
 *  3 σ_i² = 1/(T-1) Σ (r_it - μ_i)²            7 min ½w'Σw  s.t. w'μ = μ_p, w'1 = 1
 *  4 ρ_ij = σ_ij / (σ_i σ_j)                   8 L = ½w'Σw − λ(w'μ − μ_p) − γ(w'1 − 1)
 *  9 A=1'Σ⁻¹μ, B=μ'Σ⁻¹μ, C=1'Σ⁻¹1, D=BC−A²,  σ_p² = (Cμ_p² − 2Aμ_p + B)/D
 * 10 ∫ (gerçek sınır − teorik sınır) dμ_p   (sınırlar arası alan)
 *
 * Açığa satışsız problem (0 ≤ w ≤ wmax, Σw = 1) şu parametrik form ile çözülür:
 *   min ½w'Σw − t·w'μ     (t ≥ 0)
 * t = 0 en düşük riskli portföyü, t büyüdükçe etkin sınırın üst kısmını verir.
 * Çözücü: hızlandırılmış izdüşümlü gradyan (FISTA), kısıt kümesine tam izdüşüm.
 */
(function (root) {
  "use strict";
  const GUN = 252;

  // ---------------------------------------------------------------- küçük lineer cebir
  const zeros = (n) => new Float64Array(n);
  const dot = (a, b) => { let s = 0; for (let i = 0; i < a.length; i++) s += a[i] * b[i]; return s; };
  const matVec = (M, v) => M.map((row) => dot(row, v));
  const quad = (M, v) => dot(v, matVec(M, v));

  function inverse(M) {
    const n = M.length;
    const tr = M.reduce((s, r, i) => s + r[i], 0);
    const A = M.map((r, i) => {
      const row = new Float64Array(2 * n);
      for (let j = 0; j < n; j++) row[j] = r[j] + (i === j ? 1e-12 * tr : 0);
      row[n + i] = 1;
      return row;
    });
    for (let c = 0; c < n; c++) {
      let p = c;
      for (let r = c + 1; r < n; r++) if (Math.abs(A[r][c]) > Math.abs(A[p][c])) p = r;
      [A[c], A[p]] = [A[p], A[c]];
      const d = A[c][c];
      for (let j = 0; j < 2 * n; j++) A[c][j] /= d;
      for (let r = 0; r < n; r++) {
        if (r === c) continue;
        const f = A[r][c];
        if (f !== 0) for (let j = 0; j < 2 * n; j++) A[r][j] -= f * A[c][j];
      }
    }
    return A.map((r) => Array.from(r.slice(n)));
  }

  function maxEig(M) { // kuvvet yöntemi
    let v = new Float64Array(M.length).fill(1), l = 0;
    for (let k = 0; k < 200; k++) {
      const w = matVec(M, v);
      const nw = Math.sqrt(dot(w, w));
      if (nw === 0) return 0;
      v = Float64Array.from(w, (x) => x / nw);
      if (Math.abs(nw - l) < 1e-14 * nw) break;
      l = nw;
    }
    return l;
  }

  // ---------------------------------------------------------------- 1-4
  function getiriler(P) {               // P: T×n fiyat dizisi
    const R = [];
    for (let t = 1; t < P.length; t++) R.push(P[t].map((p, i) => p / P[t - 1][i] - 1));
    return R;
  }

  function istatistikler(R, yillik = true) {
    const T = R.length, n = R[0].length, k = yillik ? GUN : 1;
    const mu = zeros(n);
    for (const r of R) for (let i = 0; i < n; i++) mu[i] += r[i];
    for (let i = 0; i < n; i++) mu[i] /= T;                              // (2)
    const cov = Array.from({ length: n }, () => new Array(n).fill(0));
    for (const r of R) for (let i = 0; i < n; i++) {
      const di = r[i] - mu[i];
      for (let j = i; j < n; j++) cov[i][j] += di * (r[j] - mu[j]);
    }
    for (let i = 0; i < n; i++) for (let j = i; j < n; j++) {
      cov[i][j] = cov[i][j] / (T - 1) * k; cov[j][i] = cov[i][j];       // (3)
    }
    const sd = cov.map((r, i) => Math.sqrt(r[i]));
    const rho = cov.map((r, i) => r.map((c, j) => c / (sd[i] * sd[j]))); // (4)
    return { mu: Array.from(mu, (m) => m * k), cov, rho, sd };
  }

  // ---------------------------------------------------------------- 9 Merton
  function merton(mu, cov) {
    const n = mu.length, one = new Array(n).fill(1);
    const Si = inverse(cov);
    const Sm = matVec(Si, mu), S1 = matVec(Si, one);
    const A = dot(one, Sm), B = dot(mu, Sm), C = dot(one, S1), D = B * C - A * A;
    return {
      A, B, C, D,
      varyans: (m) => (C * m * m - 2 * A * m + B) / D,
      agirlik: (m) => S1.map((s1, i) => ((B * s1 - A * Sm[i]) + (C * Sm[i] - A * s1) * m) / D),
      gmv: () => ({ w: S1.map((x) => x / C), mu: A / C, var: 1 / C }),
    };
  }

  // ---------------------------------------------------------------- açığa satışsız çözücü
  function izdusum(v, wmax) {           // {0 ≤ w ≤ wmax, Σw = 1} kümesine Öklid izdüşümü
    let lo = Math.min(...v) - wmax, hi = Math.max(...v);
    const f = (tau) => v.reduce((s, x) => s + Math.min(Math.max(x - tau, 0), wmax), 0);
    for (let k = 0; k < 100; k++) { const m = (lo + hi) / 2; if (f(m) > 1) lo = m; else hi = m; }
    const tau = (lo + hi) / 2;
    return Float64Array.from(v, (x) => Math.min(Math.max(x - tau, 0), wmax));
  }

  function cozucu(mu, cov, wmax) {
    const n = mu.length, L = maxEig(cov) || 1;
    let son = izdusum(new Float64Array(n).fill(1 / n), wmax); // sıcak başlangıç
    function coz(t, x0 = son) {         // min ½w'Σw − t w'μ
      let x = Float64Array.from(x0), y = Float64Array.from(x0), tk = 1;
      for (let it = 0; it < 20000; it++) {
        const g = matVec(cov, y);
        const z = izdusum(Float64Array.from(y, (yi, i) => yi - (g[i] - t * mu[i]) / L), wmax);
        const tk1 = (1 + Math.sqrt(1 + 4 * tk * tk)) / 2;
        let fark = 0;
        for (let i = 0; i < n; i++) {
          y[i] = z[i] + ((tk - 1) / tk1) * (z[i] - x[i]);
          fark = Math.max(fark, Math.abs(z[i] - x[i]));
        }
        x = z; tk = tk1;
        if (fark < 1e-11 && it > 10) break;
      }
      son = x;
      return x;
    }
    return coz;
  }

  // Sınırlar altında ulaşılabilecek en yüksek getiri (açgözlü doldurma = doğrusal programın çözümü)
  function maksGetiri(mu, wmax) {
    const idx = mu.map((m, i) => i).sort((a, b) => mu[b] - mu[a]);
    let kalan = 1, s = 0;
    for (const i of idx) { const a = Math.min(wmax, kalan); s += a * mu[i]; kalan -= a; if (kalan <= 1e-15) break; }
    return s;
  }

  const ozet = (w, mu, cov) => ({ w: Array.from(w), mu: dot(w, mu), sd: Math.sqrt(Math.max(quad(cov, w), 0)) });

  function minRisk(mu, cov, wmax) { return ozet(cozucu(mu, cov, wmax)(0), mu, cov); }

  function tOlcek(mu, cov) {
    const spread = Math.max(...mu) - Math.min(...mu) || 1e-6;
    return maxEig(cov) / spread;
  }

  function etkinSinir(mu, cov, wmax, nokta = 60) {
    const coz = cozucu(mu, cov, wmax), s = tOlcek(mu, cov), hedefUst = maksGetiri(mu, wmax);
    const out = [ozet(coz(0), mu, cov)];
    for (let k = 0; k < nokta; k++) {
      const t = s * Math.pow(10, -3 + 6 * k / (nokta - 1));
      const p = ozet(coz(t), mu, cov);
      if (p.mu > out[out.length - 1].mu + 1e-9) out.push(p);
      if (hedefUst - p.mu < 1e-7) break;
    }
    return out;
  }

  function hedefGetiri(mu, cov, wmax, hedef) {
    const coz = cozucu(mu, cov, wmax), s = tOlcek(mu, cov);
    let lo = 0, hi = s;
    while (dot(coz(hi), mu) < hedef && hi < s * 1e8) hi *= 10;
    for (let k = 0; k < 60; k++) { const m = (lo + hi) / 2; if (dot(coz(m), mu) < hedef) lo = m; else hi = m; }
    return ozet(coz(hi), mu, cov);
  }

  function maksSharpe(mu, cov, rf, wmax) {
    const coz = cozucu(mu, cov, wmax), s = tOlcek(mu, cov);
    const sh = (u) => { const p = ozet(coz(u <= -8 ? 0 : s * Math.pow(10, u)), mu, cov); p.sharpe = (p.mu - rf) / p.sd; return p; };
    // kaba tarama + altın oran araması (log t ekseninde)
    let enIyi = -Infinity, ui = 0; const us = [-8];
    for (let k = 0; k <= 30; k++) us.push(-4 + 8 * k / 30);
    us.forEach((u, i) => { const p = sh(u); if (p.sharpe > enIyi) { enIyi = p.sharpe; ui = i; } });
    let a = us[Math.max(ui - 1, 0)], b = us[Math.min(ui + 1, us.length - 1)];
    if (a === -8) a = -6;
    const g = (Math.sqrt(5) - 1) / 2;
    let c = b - g * (b - a), d = a + g * (b - a), fc = sh(c).sharpe, fd = sh(d).sharpe;
    for (let k = 0; k < 40; k++) {
      if (fc > fd) { b = d; d = c; fd = fc; c = b - g * (b - a); fc = sh(c).sharpe; }
      else { a = c; c = d; fc = fd; d = a + g * (b - a); fd = sh(d).sharpe; }
    }
    const aday = [sh((a + b) / 2), sh(us[ui])];
    return aday.sort((x, y) => y.sharpe - x.sharpe)[0];
  }

  function rastgele(mu, cov, adet = 2500, seed = 1) {
    let st = seed >>> 0;
    const rnd = () => ((st = (st * 1664525 + 1013904223) >>> 0) / 4294967296);
    const n = mu.length, xs = [], ys = [];
    for (let k = 0; k < adet; k++) {
      const w = Array.from({ length: n }, () => Math.pow(-Math.log(rnd() + 1e-12), 1.6));
      const s = w.reduce((a, b) => a + b, 0);
      const ww = w.map((x) => x / s);
      xs.push(Math.sqrt(quad(cov, ww))); ys.push(dot(ww, mu));
    }
    return { xs, ys };
  }

  // ---------------------------------------------------------------- 10 integral
  function sinirAlani(sinir, m) {
    let alan = 0;
    for (let k = 1; k < sinir.length; k++) {
      const f = (p) => Math.max(p.sd - Math.sqrt(Math.max(m.varyans(p.mu), 0)), 0);
      alan += (f(sinir[k]) + f(sinir[k - 1])) / 2 * (sinir[k].mu - sinir[k - 1].mu);
    }
    return alan;
  }

  // ---------------------------------------------------------------- geriye dönük test
  function agirlikSec(strateji, mu, cov, rf, wmax) {
    const n = mu.length;
    if (strateji === "esit") return new Array(n).fill(1 / n);
    if (strateji === "gmv") return minRisk(mu, cov, wmax).w;
    return maksSharpe(mu, cov, rf, wmax).w;
  }

  function geriyeDonukTest(R, tarih, { pencere = 252, tutma = 40, strateji = "sharpe", rf = 0, wmax = 1, komisyon = 0.002 } = {}) {
    const T = R.length, n = R[0].length;
    const deger = [1], tarihler = [tarih[pencere - 1]], kayit = [];
    let wOnceki = new Array(n).fill(0);
    for (let t = pencere; t < T; t += tutma) {
      const { mu, cov } = istatistikler(R.slice(t - pencere, t));
      const w = agirlikSec(strateji, mu, cov, rf, wmax);
      const maliyet = komisyon * w.reduce((s, x, i) => s + Math.abs(x - wOnceki[i]), 0);
      const V0 = deger[deger.length - 1] * (1 - maliyet);
      const kum = new Array(n).fill(1), gunluk = [];
      let onceki = V0;
      const son = Math.min(t + tutma, T);
      for (let s = t; s < son; s++) {
        for (let i = 0; i < n; i++) kum[i] *= 1 + R[s][i];
        const V = V0 * dot(w, kum);
        gunluk.push(V / onceki - 1); onceki = V;
        deger.push(V); tarihler.push(tarih[s]);
      }
      const kayan = w.map((x, i) => x * kum[i]), top = kayan.reduce((a, b) => a + b, 0);
      wOnceki = kayan.map((x) => x / top);
      const ort = gunluk.reduce((a, b) => a + b, 0) / gunluk.length;
      const sap = gunluk.length > 1 ? Math.sqrt(gunluk.reduce((s, g) => s + (g - ort) ** 2, 0) / (gunluk.length - 1)) : NaN;
      kayit.push({ baslangic: tarih[t], gun: gunluk.length, tahminGetiri: dot(w, mu), gercekGetiri: ort * GUN,
                   tahminRisk: Math.sqrt(quad(cov, w)), gercekRisk: sap * Math.sqrt(GUN),
                   varlik: w.filter((x) => x > 0.005).length });
    }
    return { deger, tarihler, kayit };
  }

  function performans(deger, rf = 0) {
    const g = []; for (let i = 1; i < deger.length; i++) g.push(deger[i] / deger[i - 1] - 1);
    const yil = g.length / GUN, toplam = deger[deger.length - 1] / deger[0] - 1;
    const cagr = Math.pow(1 + toplam, 1 / yil) - 1;
    const ort = g.reduce((a, b) => a + b, 0) / g.length;
    const risk = Math.sqrt(g.reduce((s, x) => s + (x - ort) ** 2, 0) / (g.length - 1)) * Math.sqrt(GUN);
    let tepe = deger[0], dd = 0;
    for (const v of deger) { tepe = Math.max(tepe, v); dd = Math.min(dd, v / tepe - 1); }
    return { toplam, cagr, risk, sharpe: (cagr - rf) / risk, dusus: dd };
  }

  root.Portfoy = { GUN, getiriler, istatistikler, merton, minRisk, etkinSinir, hedefGetiri, maksSharpe,
                   maksGetiri, rastgele, sinirAlani, geriyeDonukTest, performans, quad, dot };
  if (typeof module !== "undefined") module.exports = root.Portfoy;
})(typeof window !== "undefined" ? window : globalThis);
