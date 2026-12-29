// Turba uchlarini (aylanalarni) topish: Hough gradient usuli, kutubxonasiz.
// img: {data (RGBA), width, height}. opt: {sens 0..1, r (asl piksel), maxSide}
(function (G) {
  function gray(img) {
    const n = img.width * img.height, g = new Float32Array(n), d = img.data;
    for (let i = 0, j = 0; i < n; i++, j += 4) g[i] = 0.299 * d[j] + 0.587 * d[j + 1] + 0.114 * d[j + 2];
    return { g, w: img.width, h: img.height };
  }
  function resize(src, s) {
    if (Math.abs(s - 1) < 1e-3) return src;
    const w = Math.max(8, Math.round(src.w * s)), h = Math.max(8, Math.round(src.h * s)), out = new Float32Array(w * h);
    if (s < 1) { // maydon bo'yicha o'rtacha (box)
      const k = 1 / s;
      const ix = new Int32Array(w + 1), iy = new Int32Array(h + 1);
      for (let x = 0; x <= w; x++) ix[x] = Math.min(src.w, Math.round(x * k));
      for (let y = 0; y <= h; y++) iy[y] = Math.min(src.h, Math.round(y * k));
      for (let y = 0; y < h; y++) for (let x = 0; x < w; x++) {
        let a = 0, c = 0;
        for (let yy = iy[y]; yy < Math.max(iy[y] + 1, iy[y + 1]); yy++) { const o = yy * src.w; for (let xx = ix[x]; xx < Math.max(ix[x] + 1, ix[x + 1]); xx++) { a += src.g[o + xx]; c++; } }
        out[y * w + x] = a / c;
      }
    } else {
      for (let y = 0; y < h; y++) { const fy = Math.min(src.h - 1.001, y / s), y0 = fy | 0, ty = fy - y0;
        for (let x = 0; x < w; x++) { const fx = Math.min(src.w - 1.001, x / s), x0 = fx | 0, tx = fx - x0, o = y0 * src.w + x0;
          out[y * w + x] = (src.g[o] * (1 - tx) + src.g[o + 1] * tx) * (1 - ty) + (src.g[o + src.w] * (1 - tx) + src.g[o + src.w + 1] * tx) * ty; } }
    }
    return { g: out, w, h };
  }
  function blur(a, w, h, sig) {
    if (sig < 0.3) return a;
    const R = Math.ceil(sig * 2.5), k = new Float32Array(2 * R + 1); let s = 0;
    for (let i = -R; i <= R; i++) s += k[i + R] = Math.exp(-i * i / (2 * sig * sig));
    for (let i = 0; i < k.length; i++) k[i] /= s;
    const t = new Float32Array(w * h), o = new Float32Array(w * h);
    for (let y = 0; y < h; y++) { const r = y * w; for (let x = 0; x < w; x++) { let v = 0; for (let i = -R; i <= R; i++) { const xx = x + i < 0 ? 0 : x + i >= w ? w - 1 : x + i; v += a[r + xx] * k[i + R]; } t[r + x] = v; } }
    for (let y = 0; y < h; y++) for (let x = 0; x < w; x++) { let v = 0; for (let i = -R; i <= R; i++) { const yy = y + i < 0 ? 0 : y + i >= h ? h - 1 : y + i; v += t[yy * w + x] * k[i + R]; } o[y * w + x] = v; }
    return o;
  }
  // mahalliy kontrastni tenglash (yorug'lik notekis bo'lsa)
  function normalize(a, w, h, rad) {
    const m = blur(a, w, h, rad), sq = new Float32Array(w * h);
    for (let i = 0; i < a.length; i++) { const d = a[i] - m[i]; sq[i] = d * d; }
    const v = blur(sq, w, h, rad), o = new Float32Array(w * h);
    for (let i = 0; i < a.length; i++) o[i] = (a[i] - m[i]) / Math.sqrt(v[i] + 64);
    return o;
  }
  function edges(a, w, h) {
    const n = w * h, gx = new Float32Array(n), gy = new Float32Array(n), mg = new Float32Array(n);
    for (let y = 1; y < h - 1; y++) for (let x = 1; x < w - 1; x++) {
      const i = y * w + x;
      const X = a[i - w + 1] + 2 * a[i + 1] + a[i + w + 1] - a[i - w - 1] - 2 * a[i - 1] - a[i + w - 1];
      const Y = a[i + w - 1] + 2 * a[i + w] + a[i + w + 1] - a[i - w - 1] - 2 * a[i - w] - a[i - w + 1];
      gx[i] = X; gy[i] = Y; mg[i] = Math.hypot(X, Y);
    }
    // ingichkalash: gradient yo'nalishida maksimum bo'lmagan nuqtalar tashlanadi
    const pts = [];
    const sample = []; for (let i = 0; i < n; i += 7) sample.push(mg[i]);
    sample.sort((p, q) => p - q);
    const thr = Math.max(sample[Math.floor(sample.length * 0.7)], 1e-3);
    for (let y = 2; y < h - 2; y++) for (let x = 2; x < w - 2; x++) {
      const i = y * w + x, m = mg[i]; if (m < thr) continue;
      const dx = gx[i] / m, dy = gy[i] / m;
      const j1 = Math.round(y + dy) * w + Math.round(x + dx), j2 = Math.round(y - dy) * w + Math.round(x - dx);
      if (m < mg[j1] || m < mg[j2]) continue;
      pts.push(x, y, dx, dy, Math.min(m / thr, 3));
    }
    return pts;
  }
  // radiuslar oralig'ida markazlarga ovoz berish
  function vote(pts, w, h, r0, r1, step) {
    const acc = new Float32Array(w * h);
    for (let k = 0; k < pts.length; k += 5) {
      const x = pts[k], y = pts[k + 1], dx = pts[k + 2], dy = pts[k + 3], wt = pts[k + 4];
      for (let r = r0; r <= r1; r += step) {
        let cx = Math.round(x + dx * r), cy = Math.round(y + dy * r);
        if (cx >= 0 && cy >= 0 && cx < w && cy < h) acc[cy * w + cx] += wt;
        cx = Math.round(x - dx * r); cy = Math.round(y - dy * r);
        if (cx >= 0 && cy >= 0 && cx < w && cy < h) acc[cy * w + cx] += wt;
      }
    }
    return acc;
  }
  function peaks(acc, w, h, rad, minv) {
    const out = [], R = Math.max(1, Math.round(rad));
    for (let y = 1; y < h - 1; y++) for (let x = 1; x < w - 1; x++) {
      const v = acc[y * w + x]; if (v < minv) continue;
      if (v < acc[y * w + x - 1] || v < acc[y * w + x + 1] || v < acc[(y - 1) * w + x] || v < acc[(y + 1) * w + x]) continue;
      out.push([x, y, v]);
    }
    out.sort((a, b) => b[2] - a[2]);
    const keep = [], cell = R * 2, grid = new Map();
    for (const p of out) {
      const gx = Math.floor(p[0] / cell), gy = Math.floor(p[1] / cell); let ok = true;
      for (let yy = gy - 1; yy <= gy + 1 && ok; yy++) for (let xx = gx - 1; xx <= gx + 1 && ok; xx++) {
        const L = grid.get(xx + ',' + yy); if (L) for (const q of L) if ((q[0] - p[0]) ** 2 + (q[1] - p[1]) ** 2 < R * R) { ok = false; break; }
      }
      if (ok) { keep.push(p); const key = gx + ',' + gy; (grid.get(key) || grid.set(key, []).get(key)).push(p); }
    }
    return keep;
  }
  // har bir markaz uchun radiusni chekka nuqtalar gistogrammasidan topish
  function radii(cs, pts, w, rmin, rmax) {
    const B = Math.ceil(rmax) + 2, cell = Math.ceil(rmax), grid = new Map();
    for (let k = 0; k < pts.length; k += 5) { const key = Math.floor(pts[k] / cell) + ',' + Math.floor(pts[k + 1] / cell); (grid.get(key) || grid.set(key, []).get(key)).push(k); }
    return cs.map(([cx, cy, v]) => {
      const hgr = new Float32Array(B); const gx = Math.floor(cx / cell), gy = Math.floor(cy / cell);
      for (let yy = gy - 1; yy <= gy + 1; yy++) for (let xx = gx - 1; xx <= gx + 1; xx++) {
        const L = grid.get(xx + ',' + yy); if (!L) continue;
        for (const k of L) { const ex = pts[k] - cx, ey = pts[k + 1] - cy, d = Math.hypot(ex, ey); if (d < rmin || d > rmax) continue;
          if (Math.abs(ex * pts[k + 2] + ey * pts[k + 3]) / d < 0.8) continue; hgr[Math.round(d)] += 1 / d; }
      }
      let best = -1, bi = 0; for (let i = Math.floor(rmin); i < B; i++) { const s = hgr[i] + 0.6 * ((hgr[i - 1] || 0) + (hgr[i + 1] || 0)); if (s > best) { best = s; bi = i; } }
      // tashqi halqani afzal ko'ramiz
      for (let i = B - 1; i > bi; i--) { const s = hgr[i] + 0.6 * ((hgr[i - 1] || 0) + (hgr[i + 1] || 0)); if (s > best * 0.6) { bi = i; break; } }
      return [cx, cy, bi, v];
    });
  }
  // aylana bo'ylab chekka nuqtalar qancha burchakni qoplashini o'lchash (0..1)
  function coverage(cs, pts, rmax) {
    const cell = Math.ceil(rmax * 1.3) + 2, grid = new Map();
    for (let k = 0; k < pts.length; k += 5) { const key = Math.floor(pts[k] / cell) + ',' + Math.floor(pts[k + 1] / cell); (grid.get(key) || grid.set(key, []).get(key)).push(k); }
    return cs.map(c => {
      const [cx, cy, rr] = c, tol = 1 + rr * 0.05, NB = Math.max(8, Math.min(48, Math.round(Math.PI * rr))), bins = new Uint8Array(NB);
      const gx = Math.floor(cx / cell), gy = Math.floor(cy / cell);
      for (let yy = gy - 1; yy <= gy + 1; yy++) for (let xx = gx - 1; xx <= gx + 1; xx++) {
        const L = grid.get(xx + ',' + yy); if (!L) continue;
        for (const k of L) { const ex = pts[k] - cx, ey = pts[k + 1] - cy, d = Math.hypot(ex, ey);
          if (Math.abs(d - rr) > tol || d < 1) continue;
          if (Math.abs(ex * pts[k + 2] + ey * pts[k + 3]) / d < 0.85) continue;
          bins[Math.floor((Math.atan2(ey, ex) + Math.PI) / (2 * Math.PI) * NB) % NB] = 1; }
      }
      let n = 0; for (const b of bins) n += b; return n / NB;
    });
  }
  // aylanalar chekka nuqtalarning qancha qismini "tushuntiradi"
  function explained(cs, pts, rmax) {
    const cell = Math.ceil(rmax * 1.3) + 2, grid = new Map(), n = pts.length / 5, hit = new Uint8Array(n);
    for (let k = 0; k < pts.length; k += 5) { const key = Math.floor(pts[k] / cell) + ',' + Math.floor(pts[k + 1] / cell); (grid.get(key) || grid.set(key, []).get(key)).push(k); }
    for (const [cx, cy, rr] of cs) {
      const tol = 1 + rr * 0.05, gx = Math.floor(cx / cell), gy = Math.floor(cy / cell);
      for (let yy = gy - 1; yy <= gy + 1; yy++) for (let xx = gx - 1; xx <= gx + 1; xx++) {
        const L = grid.get(xx + ',' + yy); if (!L) continue;
        for (const k of L) { const d = Math.hypot(pts[k] - cx, pts[k + 1] - cy); if (Math.abs(d - rr) <= tol) hit[k / 5] = 1; }
      }
    }
    let c = 0; for (const v of hit) c += v; return n ? c / n : 0;
  }
  // aylana bo'ylab ichki va tashqi yorug'lik farqi (o'rtacha mutlaq)
  function contrast(g, w, h, c) {
    const [cx, cy, r] = c, N = 32; let t = 0, n = 0;
    for (let i = 0; i < N; i++) {
      const an = i / N * 2 * Math.PI, ux = Math.cos(an), uy = Math.sin(an);
      const xi = Math.round(cx + ux * r * 0.8), yi = Math.round(cy + uy * r * 0.8), xo = Math.round(cx + ux * r * 1.15), yo = Math.round(cy + uy * r * 1.15);
      if (xi < 0 || yi < 0 || xo < 0 || yo < 0 || xi >= w || xo >= w || yi >= h || yo >= h) continue;
      // halqa devorining o'zi ham bo'lishi mumkin: devor va ichki qism farqini ham olamiz
      const xm = Math.round(cx + ux * r), ym = Math.round(cy + uy * r);
      const vi = g[yi * w + xi], vo = g[yo * w + xo], vm = g[Math.min(h - 1, Math.max(0, ym)) * w + Math.min(w - 1, Math.max(0, xm))];
      t += Math.max(Math.abs(vi - vo), Math.abs(vm - vi), Math.abs(vm - vo)); n++;
    }
    return n ? t / n : 0;
  }
  function darkBlobs(g, w, h, rs, sens) {
    const n = w * h, m = blur(g, w, h, rs * 1.2), sq = new Float32Array(n);
    for (let i = 0; i < n; i++) sq[i] = (g[i] - m[i]) ** 2;
    const sd = blur(sq, w, h, rs * 1.2), mk = new Uint8Array(n);
    const k = 0.9 - 0.5 * sens;
    for (let i = 0; i < n; i++) if (g[i] < m[i] - k * Math.sqrt(sd[i] + 25)) mk[i] = 1;
    // bog'langan qismlar
    const lab = new Int32Array(n), st = [], out = []; let id = 0;
    const amin = Math.PI * (0.4 * rs) ** 2, amax = Math.PI * (1.1 * rs) ** 2;
    for (let i = 0; i < n; i++) {
      if (!mk[i] || lab[i]) continue;
      id++; st.length = 0; st.push(i); lab[i] = id;
      let a = 0, sx = 0, sy = 0, x0 = 1e9, x1 = -1, y0 = 1e9, y1 = -1;
      while (st.length) {
        const p = st.pop(), x = p % w, y = (p / w) | 0; a++; sx += x; sy += y;
        if (x < x0) x0 = x; if (x > x1) x1 = x; if (y < y0) y0 = y; if (y > y1) y1 = y;
        if (a > amax * 1.5) continue;
        for (const q of [p - 1, p + 1, p - w, p + w]) if (q >= 0 && q < n && mk[q] && !lab[q] && Math.abs((q % w) - x) <= 1) { lab[q] = id; st.push(q); }
      }
      if (a < amin || a > amax) continue;
      const bw = x1 - x0 + 1, bh = y1 - y0 + 1;
      if (bw > 1.6 * bh || bh > 1.6 * bw) continue;
      const fill = a / (Math.PI / 4 * bw * bh);
      if (fill < 0.75) continue;
      out.push([sx / a, sy / a, Math.max(bw, bh) / 2]);
    }
    return out;
  }
  function estimateR(src) {
    const s = Math.min(1, 600 / Math.max(src.w, src.h)), I = resize(src, s), w = I.w, h = I.h;
    const a = blur(I.g, w, h, 1.0), pts = edges(a, w, h);
    const W = Math.max(w, h), lo = Math.max(2.5, W / 220), hi = W / 7;
    const res = [];
    // bir necha radius oraliqlarida sinab, eng "toza" doiralar beradiganini tanlaymiz
    for (let r = lo; r <= hi; r *= 1.22) {
      const r0 = r / 1.11, r1 = r * 1.11;
      const acc = blur(vote(pts, w, h, r0, r1, 1), w, h, Math.max(0.7, r * 0.08));
      const pk = peaks(acc, w, h, r * 1.4, 0);
      if (pk.length < 1) continue;
      const rad = radii(pk.slice(0, 3000), pts, w, r0 * 0.9, r1 * 1.1).map(c => [c[0], c[1], c[2]]);
      const cv = coverage(rad, pts, r1 * 1.1);
      const good = rad.filter((c, i) => cv[i] >= 0.7);
      const sc = explained(good, pts, r1 * 1.1);
      res.push({ sc, r });
    }
    if (!res.length) return null;
    // mahalliy maksimumlar: bir nechta nomzod radius (keyin qaysi biri ko'proq turba topsa, o'sha olinadi)
    const mx = Math.max(...res.map(o => o.sc));
    if (mx < 0.03) return [];
    const out = [];
    res.forEach((o, j) => {
      if (o.sc < mx * 0.55) return;
      if ((res[j - 1] && res[j - 1].sc > o.sc) || (res[j + 1] && res[j + 1].sc >= o.sc)) return;
      let k = j; if (res[k + 1] && res[k + 1].sc >= o.sc * 0.8) k++;
      out.push({ r: res[k].r / s, sc: o.sc / mx });
    });
    return out;

  }
  function detectCircles(img, opt) {
    opt = opt || {};
    const src = gray(img);
    if (opt.r) return detectAt(src, opt, opt.r);
    const cands = estimateR(src);
    let best = { circles: [], r: null, q: -1 };
    // eng yaxshi radius; boshqa nomzod deyarli shunchalik yaxshi bo'lsa, ko'proq turba topganini olamiz
    for (const c of cands) {
      if (c.sc < 0.8) continue;
      const d = detectAt(src, opt, c.r);
      const q = d.circles.length;
      if (q > best.q) best = { ...d, q };
    }
    return { circles: best.circles, r: best.r };
  }
  function detectAt(src, opt, r) {
    // foydalanuvchi sezgirligi 0..1, ichki qiymat 0..0.6 (50% = 0.3)
    const sens = (opt.sens == null ? 0.5 : opt.sens) * 0.6;
    // ish masshtabi: turba radiusi ~16 piksel bo'lsin
    const big = Math.max(src.w, src.h);
    let s = Math.min(16 / r, (opt.maxSide || 1600) / big, 1.5);
    s = Math.max(s, 160 / big);
    const I = resize(src, s), w = I.w, h = I.h, rs = r * s;
    const a = normalize(blur(I.g, w, h, Math.max(0.8, rs * 0.06)), w, h, rs * 2.5);
    const pts = edges(a, w, h);
    const raw = blur(I.g, w, h, Math.max(0.8, rs * 0.06));
    const r0 = Math.max(2, rs * 0.55), r1 = rs * 1.5;
    const acc = blur(vote(pts, w, h, r0, r1, 1), w, h, Math.max(0.8, rs * 0.1));
    let pk = peaks(acc, w, h, rs * 1.25, 0);
    if (!pk.length) return { circles: [], r, cov: 0 };
    // chegara: eng kuchli cho'qqilarning medianasiga nisbatan
    const top = pk.slice(0, Math.max(5, Math.ceil(pk.length * 0.25))).map(p => p[2]).sort((p, q) => p - q);
    const ref = top[top.length >> 1];
    const k = 0.62 - 0.42 * sens;
    pk = pk.filter(p => p[2] >= ref * k);
    let cs = radii(pk, pts, w, r0, r1);
    const cv = coverage(cs, pts, r1), cmin = 0.62 - 0.3 * sens;
    let cs2 = [], csum = 0;
    cs.forEach((c, i) => { if (cv[i] >= cmin) { cs2.push(c); csum += cv[i]; } });
    // haqiqiy kontrast: beton/devor naqshidagi zaif "doiralar"ni tashlash
    if (cs2.length > 3) {
      const ct = cs2.map(c => contrast(raw, w, h, c));
      const srt = [...ct].sort((p, q) => p - q), med = srt[Math.floor(srt.length * 0.6)];
      const keep = []; let s2 = 0;
      cs2.forEach((c, i) => { if (ct[i] >= med * (0.42 - 0.2 * sens)) { keep.push(c); } });
      csum = csum * keep.length / cs2.length; cs2 = keep;
    }
    // bitta turbada ikkita doira (ichki va tashqi halqa) bo'lsa, bittasini qoldiramiz
    cs2.sort((p, q) => q[2] - p[2]);
    const fin = [];
    for (const c of cs2) if (fin.every(f => (f[0] - c[0]) ** 2 + (f[1] - c[1]) ** 2 > (0.75 * Math.max(f[2], c[2])) ** 2)) fin.push(c);
    csum = cs2.length ? csum * fin.length / cs2.length : 0; cs2 = fin;
    // qo'shimcha: turba ichining qorong'i dog'lari (orqa qatordagi, cheti yashiringan turbalar)
    if (opt.dark !== false && cs2.length >= 3) {
      const extra = darkBlobs(raw, w, h, rs, sens);
      const mr = cs2.reduce((p, c) => p + c[2], 0) / cs2.length;
      for (const b of extra) {
        if (cs2.every(f => (f[0] - b[0]) ** 2 + (f[1] - b[1]) ** 2 > (0.85 * Math.max(f[2], b[2])) ** 2)) {
          // faqat topilgan turbalar yonida bo'lsa (fondagi qorong'i joylar emas)
          const near = cs2.some(f => (f[0] - b[0]) ** 2 + (f[1] - b[1]) ** 2 < (2.6 * mr) ** 2);
          if (near) cs2.push(b);
        }
      }
    }
    cs = cs2; const cov = cs.length ? csum / cs.length : 0;
    // juda kichik radiusli (ichki halqa yoki shovqin) nuqtalarni kuchsizlarini tashlash
    return { circles: cs.map(([x, y, rr]) => [x / s, y / s, (rr || rs) / s]), r, cov };
  }
  G.detectCircles = detectCircles;
  if (typeof module !== 'undefined') module.exports = { detectCircles };
})(typeof self !== 'undefined' ? self : globalThis);
