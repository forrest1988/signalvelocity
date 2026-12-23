/* SignalVelocity calculation in the browser.
 *
 * A port of engine.py and flow.py, of the bin plan and display profile in tracks.py and of
 * make_geometry in plotting.py. tests/test_viewer.py checks it against the Python code:
 * change both together. No DOM access here, so it also runs in Node.
 */
(function (root, factory) {
  if (typeof module === "object" && module.exports) module.exports = factory();
  else root.SVEngine = factory();
})(typeof self !== "undefined" ? self : this, function () {
  "use strict";

  var REACH = 5, LEGACY_TRIM = 6;
  var W = [[1 / 0.5, 1 / 2, 1 / 4, 1 / 8, 1 / 16, 1 / 32],
           [1 / 1.5, 1 / 4, 1 / 8, 1 / 16, 1 / 32, 1 / 64],
           [1 / 16, 1 / 32, 1 / 64, 1 / 128, 1 / 256, 1 / 512]];
  var LEGACY_TYPO = 1 / 8 - 1 / 64;
  var MAX_POINTS = 6000;
  var GEO = {rowToCol: 2.6, shaft: 0.18, unit: 1.72, alphaRamp: 0.3,
             figWidth: 7.5, marginL: 0.80, marginR: 0.25, trackHeight: 0.95};

  // ------------------------------------------------------------------ data
  function bytes(b64) {
    if (typeof Buffer !== "undefined") { var b = Buffer.from(b64, "base64"); return new Uint8Array(b).buffer; }
    var s = atob(b64), u = new Uint8Array(s.length);
    for (var i = 0; i < s.length; i++) u[i] = s.charCodeAt(i);
    return u.buffer;
  }

  /* Runs of equal per-base values -> positions, values and running sum. */
  function unpack(t, start) {
    var len = new Uint32Array(bytes(t.len)), raw = bytes(t.val);
    var val = t.dtype === "f8" ? new Float64Array(raw) : new Float32Array(raw);
    var n = len.length, pos = new Float64Array(n + 1), cum = new Float64Array(n + 1);
    pos[0] = start;
    for (var i = 0; i < n; i++) { pos[i + 1] = pos[i] + len[i]; cum[i + 1] = cum[i] + len[i] * val[i]; }
    return {pos: pos, val: val, cum: cum, n: n, start: start, end: pos[n]};
  }

  /* Reader for non-decreasing positions; bases outside the data count as 0. */
  function cursor(t) {
    var i = -1;
    function seek(x) {
      if (i < 0 || x < t.pos[i]) {
        var lo = 0, hi = t.n - 1;
        while (lo < hi) { var m = (lo + hi + 1) >> 1; if (t.pos[m] <= x) lo = m; else hi = m - 1; }
        i = lo;
      }
      while (i < t.n - 1 && t.pos[i + 1] <= x) i++;
    }
    return {
      sum: function (x) {             // signal summed over all bases before x
        if (x <= t.start) return 0;
        if (x >= t.end) return t.cum[t.n];
        seek(x); return t.cum[i] + (x - t.pos[i]) * t.val[i];
      },
      at: function (x) { if (x < t.start || x >= t.end) return 0; seek(x); return t.val[i]; },
      max: function (x0, x1) {
        var m = (x0 < t.start || x1 > t.end) ? 0 : -Infinity, a = Math.max(x0, t.start), b = Math.min(x1, t.end);
        if (a >= b) return 0;
        seek(a);
        for (var k = i; k < t.n && t.pos[k] < b; k++) if (t.val[k] > m) m = t.val[k];
        return m;
      }
    };
  }

  // ------------------------------------------------------------------ bins
  function niceSizes() {
    var m = [1, 1.5, 2, 2.5, 3, 4, 5, 6, 7.5], s = {};
    for (var k = 0; k < 7; k++) m.forEach(function (x) { var v = Math.round(x * Math.pow(10, k) * 10) / 10; if (v >= 1 && v % 1 === 0) s[v] = 1; });
    return Object.keys(s).map(Number).sort(function (a, b) { return a - b; });
  }
  var NICE = niceSizes();

  function niceBinSize(raw, minimum) {
    var c = NICE.filter(function (b) { return b >= minimum && b % Math.max(minimum, 1) === 0; });
    if (!c.length) c = [minimum];
    raw = Math.max(raw, 1e-9);
    var best = c[0], d = Infinity;
    c.forEach(function (b) { var e = Math.abs(Math.log(b / raw)); if (e < d) { d = e; best = b; } });
    return best;
  }

  function roundHalfEven(x) { var f = Math.floor(x), r = x - f; return r < 0.5 ? f : r > 0.5 ? f + 1 : (f % 2 ? f + 1 : f); }
  function autoLayers(n) { return Math.min(10, Math.max(3, roundHalfEven(n / 14))); }

  /* A tenth of the region, rounded to two digits. */
  function autoReach(length) {
    var r = Math.max(1, Math.floor(length / 10)), m = Math.pow(10, Math.max(0, String(r).length - 2));
    return Math.floor((r + Math.floor(m / 2)) / m) * m;
  }

  /* s.binMode: "auto" | "n" (s.bins) | "size" (s.binSize) */
  function makePlan(start, end, s, native) {
    var L = end - start, bs, n;
    if (s.binMode === "n") { bs = Math.max(1, Math.ceil(L / s.bins)); n = s.bins; }
    else { bs = s.binMode === "size" ? s.binSize : niceBinSize(L / 80, native); n = Math.ceil(L / bs); }
    var flank = s.legacy ? LEGACY_TRIM : REACH, reach = 0;
    if (s.style === "flow") { reach = s.reach || autoReach(L); flank = Math.max(REACH, Math.ceil(FLOW.flankReach * reach / bs)); }
    var d = Math.max(0, start - Math.floor((n * bs - L) / 2));
    return {start: start, end: end, binSize: bs, bins: n, flank: flank, reach: reach, dispStart: d, dispEnd: d + n * bs,
            fetchStart: d - flank * bs, fetchEnd: d + (n + flank) * bs};
  }

  function binned(t, p) {
    var n = p.bins + 2 * p.flank, out = new Float64Array(n), c = cursor(t), prev = c.sum(p.fetchStart);
    for (var i = 0; i < n; i++) { var s = c.sum(p.fetchStart + (i + 1) * p.binSize); out[i] = (s - prev) / p.binSize; prev = s; }
    return out;
  }

  /* Display profile: sliding mean (window win) or raw values, at most MAX_POINTS points. */
  function profile(t, p, win) {
    var size = p.bins * p.binSize, res = Math.max(1, Math.ceil(size / MAX_POINTS)), n = Math.floor(size / res);
    var out = new Float64Array(n), i, x;
    if (win > 1 && win >= res) {
      var lo = cursor(t), hi = cursor(t), half = Math.floor(win / 2), off = res > 1 ? Math.floor(res / 2) : 0;
      for (i = 0; i < n; i++) {
        x = p.dispStart + off + i * res;
        var a = Math.min(Math.max(x - half, p.fetchStart), p.fetchEnd), b = Math.min(a + win, p.fetchEnd);
        out[i] = (hi.sum(b) - lo.sum(a)) / Math.max(b - a, 1);
      }
    } else if (win > 1) {              // window narrower than a point: maximum of the sliding mean
      var l2 = cursor(t), h2 = cursor(t), hw = Math.floor(win / 2);
      for (i = 0; i < n; i++) {
        var m = -Infinity;
        for (x = p.dispStart + i * res; x < p.dispStart + (i + 1) * res; x++) {
          var a2 = Math.min(Math.max(x - hw, p.fetchStart), p.fetchEnd), b2 = Math.min(a2 + win, p.fetchEnd);
          m = Math.max(m, (h2.sum(b2) - l2.sum(a2)) / Math.max(b2 - a2, 1));
        }
        out[i] = m;
      }
    } else {
      var c = cursor(t);
      for (i = 0; i < n; i++) { x = p.dispStart + i * res; out[i] = res > 1 ? c.max(x, x + res) : c.at(x); }
    }
    return {res: res, y: out};
  }

  // ------------------------------------------------------------------ arrows
  /* Row 0 = top layer, as in engine.py; matrices are flat, row after row. */
  function layerMatrix(x, layers, max, legacy) {
    var n = x.length, f = new Float64Array(layers * n), step = max / layers;
    for (var k = 0; k < layers; k++) {
      var row = (layers - 1 - k) * n;
      for (var j = 0; j < n; j++) {
        var v = x[j] / step - k;
        f[row + j] = legacy && k === 0 && x[j] < 0 ? x[j] / step : v < 0 ? 0 : v > 1 ? 1 : v;
      }
    }
    return f;
  }

  function field(a, b, layers, max, flank, legacy) {
    var n = a.length, nd = n - 2 * flank, fa = layerMatrix(a, layers, max, legacy), fb = layerMatrix(b, layers, max, legacy);
    var H = new Float64Array(layers * nd), V = new Float64Array(layers * nd), D = new Float64Array(layers * n), i;
    for (i = 0; i < D.length; i++) D[i] = fb[i] - fa[i];
    for (var y = 0; y < layers; y++) for (var j = 0; j < nd; j++) {
      var c = j + flank, d = D[y * n + c], up = y ? D[(y - 1) * n + c] : 0, r = 0, l = 0;
      for (var q = 0; q < 3 && q <= y; q++) {
        var row = (y - q) * n + c;
        for (var k = 0; k <= REACH; k++) { r += W[q][k] * D[row + k]; l += W[q][k] * D[row - k]; }
      }
      if (legacy && y >= 2) l += LEGACY_TYPO * fb[(y - 2) * n + c - 2];
      H[y * nd + j] = Math.abs(r) - Math.abs(l);
      V[y * nd + j] = Math.abs(up) > Math.abs(d) ? up : d;
    }
    return {H: H, V: V};
  }

  // ------------------------------------------------------------------ flow (see flow.py)
  var FLOW = {floor: .02, flankReach: 4, spacing: .115, step: .015, minLength: .12, minLengthHide: .06, headChanged: .09, headShared: .5, base: .01, fullColour: .15,
              seeds: [.5, .2, .8, .35, .65, .08, .93], density: 2.5, weight: .15, minChange: .01, minMove: .04, unchanged: "grey"};      // last five: defaults

  /* Cheapest flux J and in-place change S per bin; D = S + what movement brings in or takes away.
     Signal only leaves bins that lose it and only arrives in bins that gain it (0 <= S/D <= 1). */
  function solveFlow(a, b, dx, reach, scale, minMove) {
    var n = a.length, m = n - 1, A = function () { return new Float64Array(n); }, D = A(), rho = A(), J = A(), S = A(), lo = A(), hi = A(), k = A(), w = A(), face = A();
    var i, big = 0, give = false, take = false;
    for (i = 0; i < n; i++) {
      var u = Math.max(a[i], 0), v = Math.max(b[i], 0), d = D[i] = v - u, free = Math.abs(d) >= minMove * scale;
      rho[i] = (u + v) / 2 + FLOW.floor * scale; k[i] = rho[i] / (reach * reach); big = Math.max(big, Math.abs(d));
      lo[i] = free ? Math.min(d, 0) : d; hi[i] = free ? Math.max(d, 0) : d;
      if (free && d < 0) give = true;
      if (free && d > 0) take = true;
    }
    if (!give || !take) { S.set(D); return {J: J, S: S, D: D, rho: rho}; }          // nothing to give, or nowhere to go
    for (i = 0; i < m; i++) { face[i] = (rho[i] + rho[i + 1]) / 2; w[i] = face[i] / (dx * dx); }
    function clip(p, i) { return Math.min(Math.max(k[i] * p[i], lo[i]), hi[i]); }
    function residual(p) {
      var r = A(), left = 0;
      for (var i = 0; i < n; i++) { var right = i < m ? w[i] * (p[i + 1] - p[i]) : 0; r[i] = clip(p, i) - D[i] - (right - left); left = right; }
      return r;
    }
    function objective(p) {
      var o = 0;
      for (var i = 0; i < n; i++) {
        var t = k[i] * p[i], q = t < lo[i] ? lo[i] * p[i] - lo[i] * lo[i] / 2 / k[i] : t > hi[i] ? hi[i] * p[i] - hi[i] * hi[i] / 2 / k[i] : t * p[i] / 2;
        o += q - D[i] * p[i];
        if (i < m) { var e = p[i + 1] - p[i]; o += w[i] * e * e / 2; }
      }
      return o;
    }
    function moved(p, step, size) { var x = A(); for (var i = 0; i < n; i++) x[i] = p[i] + size * step[i]; return x; }
    var p = A(), r = residual(p), o = 0, c = A(), f = A();
    for (var round = 0; round < 200 && maxOf(r.map(Math.abs)) > 1e-9 * big; round++) {
      var g = 0, size = 1, x, ox;
      for (i = 0; i < n; i++) {
        var t = k[i] * p[i], off = i ? -w[i - 1] : 0, z = (t >= lo[i] && t <= hi[i] && hi[i] > lo[i] ? k[i] : k[i] * 1e-7) + (i < m ? w[i] : 0) + (i ? w[i - 1] : 0) - (i ? off * c[i - 1] : 0);
        c[i] = i < m ? -w[i] / z : 0;
        f[i] = (-r[i] - (i ? off * f[i - 1] : 0)) / z;
      }
      for (i = m - 1; i >= 0; i--) f[i] -= c[i] * f[i + 1];
      for (i = 0; i < n; i++) g += r[i] * f[i];
      while ((ox = objective(x = moved(p, f, size))) > o + 1e-4 * size * g + 1e-13 * Math.abs(o) && size > 1e-10) size /= 2;
      if (size <= 1e-10) break;                 // rounding errors: no further progress
      p = x; o = ox; r = residual(p);
    }
    for (i = 0; i < n; i++) {
      var l = i ? face[i - 1] * (p[i] - p[i - 1]) / dx : 0, h = i < m ? face[i] * (p[i + 1] - p[i]) / dx : 0;
      J[i] = (l + h) / 2; S[i] = clip(p, i);
    }
    return {J: J, S: S, D: D, rho: rho};
  }

  /* Evenly spaced flow lines in inches, y up; each with a style per point and its arrow heads. */
  function flowLines(r, g, s) {
    var p = r.plan, F = r.flow, w = g.axisWidth, h = g.height, sep = FLOW.spacing / s.density, keep = Math.min(3, Math.max(1, Math.trunc(sep / FLOW.step / 2))), cut = s.minChange, hide = s.unchanged === "hide", grey = s.unchanged === "grey";
    var bp = (p.dispEnd - p.dispStart) / w, off = (p.dispStart - p.fetchStart) / p.binSize - .5, per = bp / p.binSize, eper = bp / r.res;
    var n = F.J.length, U = new Float64Array(n), V = new Float64Array(n), M = new Float64Array(n), C = new Float64Array(n), i, k;
    for (i = 0; i < n; i++) {
      var q = F.J[i] / p.reach;
      U[i] = F.J[i] / F.rho[i] / bp; V[i] = F.D[i] / F.rho[i]; M[i] = Math.sqrt(q * q + F.D[i] * F.D[i]) / r.max; C[i] = F.D[i] / r.max;
    }
    var grid = new Map(), STEP = FLOW.step;
    function top(x) { return Math.min(r.env[Math.min(Math.max(Math.trunc(x * eper), 0), r.env.length - 1)], g.yTop) * h / g.yTop; }
    /* Height of the lower track: signal below it is present in both. */
    function bottom(x) { var i = Math.min(Math.max(Math.trunc(x * eper), 0), r.pa.length - 1); return Math.min(r.pa[i], r.pb[i], g.yTop) * h / g.yTop; }
    function at(x, v) { var t = Math.min(Math.max(x * per + off, 0), n - 1), i = Math.min(Math.trunc(t), n - 2); return v[i] + (t - i) * (v[i + 1] - v[i]); }
    function dir(x, y) { var u = at(x, U), v = y * at(x, V), m = Math.sqrt(u * u + v * v); return m > 0 ? [u / m, v / m] : [0, 0]; }
    function inside(x, y) { return x >= 0 && x <= w && y >= FLOW.base && y <= top(x) && at(x, M) >= cut && (!hide || y >= bottom(x)); }
    function near(x, y, d) {
      var cx = Math.trunc(x / sep), cy = Math.trunc(y / sep);
      for (var i = cx - 1; i <= cx + 1; i++) for (var j = cy - 1; j <= cy + 1; j++) {
        var c = grid.get(i * 65536 + j);
        if (c) for (var k = 0; k < c.length; k++) { var a = c[k][0] - x, b = c[k][1] - y; if (a * a + b * b < d * d) return true; }
      }
      return false;
    }
    function trace(x, y, sign) {
      var out = [];
      for (var i = 0; i < 3000; i++) {
        var d = dir(x, y);
        if (!d[0] && !d[1]) break;
        d = dir(x + sign * d[0] * STEP / 2, y + sign * d[1] * STEP / 2);
        x += sign * d[0] * STEP; y += sign * d[1] * STEP;
        if (!inside(x, y) || near(x, y, .55 * sep)) break;
        out.push([x, y]);
      }
      return out;
    }
    var lines = [];
    FLOW.seeds.forEach(function (part) {
      for (k = 0; k < Math.trunc(w / (sep / 2)); k++) {
        var x = (k + .5) * sep / 2, low = hide ? bottom(x) : 0, y = low + part * (top(x) - low);
        if (!inside(x, y) || near(x, y, .95 * sep)) continue;
        var l = trace(x, y, -1).reverse(); l.push([x, y]); l = l.concat(trace(x, y, 1));
        if ((l.length - 1) * STEP < (hide ? FLOW.minLengthHide : FLOW.minLength)) continue;
        lines.push(l);
        for (i = 0; i < l.length - 1 + keep; i += keep) {
          var e = l[Math.min(i, l.length - 1)], key = Math.trunc(e[0] / sep) * 65536 + Math.trunc(e[1] / sep);
          if (grid.has(key)) grid.get(key).push(e); else grid.set(key, [e]);
        }
      }
    });
    return lines.map(function (l) {
      var st = l.map(function (e) {
        var c = Math.min(Math.max(at(e[0], C) / FLOW.fullColour, -1), 1), t = .5 + 1.4 * Math.sqrt(Math.min(at(e[0], M), 1));
        return [Math.floor(c * 8 + .5) / 8, Math.floor(t * 5 + .5) / 5, +(grey && e[1] < bottom(e[0]))];
      });
      return {points: l, styles: st, pieces: pieces(st), heads: arrowHeads(l, st, .075 * Math.sqrt(s.weight))};
    });
  }

  /* Index ranges of equal style; neighbours share a point. */
  function pieces(st) {
    var out = [], i = 0;
    for (var j = 1; j <= st.length; j++) if (j === st.length || st[j][0] !== st[i][0] || st[j][1] !== st[i][1] || st[j][2] !== st[i][2]) {
      var e = Math.min(j, st.length - 1);
      if (e > i) out.push([i, e]);
      i = j;
    }
    return out;
  }

  /* Parts of a line that get arrow heads: changed or unchanged signal, without short parts. */
  function stretches(st) {
    var all = [], i = 0;
    for (var j = 1; j <= st.length; j++) if (j === st.length || st[j][2] !== st[i][2]) { all.push([i, j - 1]); i = j; }
    var long = all.filter(function (q) { return (q[1] - q[0]) * FLOW.step >= (st[q[0]][2] ? FLOW.headShared : FLOW.headChanged); });
    return long.length ? long : [all.reduce(function (p, q) { return q[1] - q[0] > p[1] - p[0] ? q : p; })];
  }

  function arrowHeads(l, st, size) {
    var out = [];
    stretches(st).forEach(function (q) {
      var len = q[1] - q[0], n = Math.max(1, Math.trunc(len * FLOW.step / 1.1 + .5));
      for (var k = 0; k < n; k++) {
        var i = Math.min(Math.max(q[0] + Math.trunc((k + .55) / n * len), 1), l.length - 1), a = l[Math.max(i - 3, 0)], b = l[i];
        var m = Math.sqrt((b[0] - a[0]) * (b[0] - a[0]) + (b[1] - a[1]) * (b[1] - a[1])), c = (b[0] - a[0]) / m, s = (b[1] - a[1]) / m;
        out.push([i, [[.55, 0], [-.45, .42], [-.45, -.42]].map(function (q) { return [b[0] + size * (q[0] * c - q[1] * s), b[1] + size * (q[0] * s + q[1] * c)]; })]);
      }
    });
    return out;
  }

  function maxOf(x, from, to) { var m = -Infinity; for (var i = from || 0; i < (to === undefined ? x.length : to); i++) if (x[i] > m) m = x[i]; return m; }

  /* Everything the page draws. reg: {tracks: [unpacked A, B], native}; s: settings. */
  function compute(reg, start, end, s) {
    var flow = s.style === "flow";
    if (flow) s = Object.assign({}, s, {legacy: false, layers: 0});    // neither applies to the flow
    var p = makePlan(start, end, s, reg.native), a = binned(reg.tracks[0], p), b = binned(reg.tracks[1], p);
    var from = s.legacy ? 0 : p.flank, to = s.legacy ? a.length : p.flank + p.bins;
    var auto = Math.max(maxOf(a, from, to), maxOf(b, from, to));
    if (s.legacy) auto = Math.ceil(auto);
    var layers = s.layers || autoLayers(p.bins), max = s.max || auto;
    var win = s.smooth === "bin" ? p.binSize : s.smooth === "none" ? 0 : +s.smooth;
    var pa = profile(reg.tracks[0], p, win), pb = profile(reg.tracks[1], p, win), env = new Float64Array(pa.y.length);
    for (var i = 0; i < env.length; i++) env[i] = Math.max(pa.y[i], pb.y[i]);
    var f = max > 0 ? field(a, b, layers, max, p.flank, s.legacy) : {H: new Float64Array(layers * p.bins), V: new Float64Array(layers * p.bins)};
    return {plan: p, layers: layers, flow: flow && auto > 0 ? solveFlow(a, b, p.binSize, p.reach, auto, s.minMove) : null, max: max, autoMax: auto, step: max / layers, H: f.H, V: f.V,
            a: a.subarray(p.flank, p.flank + p.bins), b: b.subarray(p.flank, p.flank + p.bins),
            res: pa.res, pa: pa.y, pb: pb.y, env: env, envMax: maxOf(env), empty: !(max > 0) || !(auto > 0),
            outside: p.fetchStart < reg.tracks[0].start || p.fetchEnd > reg.tracks[0].end};
  }

  /* Sizes in inches for the 7.5 in figure of the command line. */
  function geometry(r, s) {
    var aw = GEO.figWidth - GEO.marginL - GEO.marginR, p = aw / r.plan.bins, yTop = r.max * 1.06;
    var env = s.envelope !== "none" || s.tracks ? r.envMax : 0;
    if (env && env > r.max) yTop = Math.min(env, r.max * 1.5) * 1.04;
    var frac = r.max / yTop, h = Math.min(5, Math.max(0.9, r.layers * GEO.rowToCol * p / frac)) * (s.height || 1);
    var unit = Math.min(p, h * frac / r.layers / GEO.rowToCol), k = s.arrow || 1;
    return {axisWidth: aw, height: h, yTop: yTop, arrowWidth: GEO.shaft * unit * k, arrowScale: 1 / (GEO.unit * unit * k)};
  }

  /* Outline of one arrow (matplotlib quiver shape, pivot = middle); x right, y up, inches. */
  function arrow(h, v, g) {
    var HW = 3.2, HL = 4, HA = 3.6, w = g.arrowWidth, mag = Math.sqrt(h * h + v * v), len = mag / g.arrowScale / w;
    var L = Math.max(len, HL), k = len < HL ? len / HL : 1, c = mag ? h / mag : 1, s = mag ? v / mag : 0;
    return [[0, .5], [L - HA, .5], [L - HL, HW / 2], [L, 0], [L - HL, -HW / 2], [L - HA, -.5], [0, -.5]].map(function (q) {
      var x = (q[0] - L / 2) * k * w, y = q[1] * k * w;
      return [x * c - y * s, x * s + y * c];
    });
  }

  // ------------------------------------------------------------------ command line
  function quote(x) { x = String(x); return /^[A-Za-z0-9_@%+=:,.\/-]+$/.test(x) ? x : "'" + x.replace(/'/g, "'\"'\"'") + "'"; }

  /* The signalvelocity call that draws the current view. */
  function command(files, chrom, r, s) {
    var g = geometry(r, s), p = r.plan;
    var c = ["signalvelocity", "-a", quote(files.a), "-b", quote(files.b), "-r", quote(chrom + ":" + p.start + "-" + p.end),
             "--labels", quote(files.labels[0]), quote(files.labels[1])];
    if (s.binMode === "n") c.push("-n", p.bins); else c.push("-s", p.binSize);
    if (s.style === "flow") {
      c.push("--style", "flow", "--reach", p.reach);
      if (s.minMove !== FLOW.minMove) c.push("--min-move", s.minMove);
      if (s.density !== FLOW.density) c.push("--line-density", s.density);
      if (s.weight !== FLOW.weight) c.push("--line-weight", s.weight);
      if (s.minChange !== FLOW.minChange) c.push("--min-change", s.minChange);
      if (s.unchanged !== FLOW.unchanged) c.push("--unchanged", s.unchanged);
    } else c.push("-l", r.layers);
    if (s.max) c.push("--max", s.max);
    if (s.legacy && s.style !== "flow") c.push("--legacy");
    if (s.envelope !== "fill") c.push("--envelope", s.envelope);
    if (s.smooth !== "bin") c.push("--smooth", s.smooth);
    if (!s.tracks) c.push("--no-tracks");
    if (s.title) c.push("--title", quote(s.title));
    if (s.height && s.height !== 1) c.push("--panel-height", +g.height.toFixed(4));
    if (s.arrow && s.arrow !== 1 && s.style !== "flow") c.push("--arrow-width", +g.arrowWidth.toFixed(6), "--arrow-scale", +g.arrowScale.toFixed(5));
    return c.join(" ");
  }

  return {REACH: REACH, GEO: GEO, unpack: unpack, compute: compute, flowLines: flowLines, autoReach: autoReach, geometry: geometry, arrow: arrow, command: command,
          makePlan: makePlan, autoLayers: autoLayers, niceBinSize: niceBinSize};
});
