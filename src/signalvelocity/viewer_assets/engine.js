/* SignalVelocity calculation in the browser.
 *
 * A port of engine.py, of the bin plan and display profile in tracks.py and of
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

  /* s.binMode: "auto" | "n" (s.bins) | "size" (s.binSize) */
  function makePlan(start, end, s, native) {
    var L = end - start, bs, n;
    if (s.binMode === "n") { bs = Math.max(1, Math.ceil(L / s.bins)); n = s.bins; }
    else { bs = s.binMode === "size" ? s.binSize : niceBinSize(L / 80, native); n = Math.ceil(L / bs); }
    var flank = s.legacy ? LEGACY_TRIM : REACH;
    var d = Math.max(0, start - Math.floor((n * bs - L) / 2));
    return {start: start, end: end, binSize: bs, bins: n, flank: flank, dispStart: d, dispEnd: d + n * bs,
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

  function maxOf(x, from, to) { var m = -Infinity; for (var i = from || 0; i < (to === undefined ? x.length : to); i++) if (x[i] > m) m = x[i]; return m; }

  /* Everything the page draws. reg: {tracks: [unpacked A, B], native}; s: settings. */
  function compute(reg, start, end, s) {
    var p = makePlan(start, end, s, reg.native), a = binned(reg.tracks[0], p), b = binned(reg.tracks[1], p);
    var from = s.legacy ? 0 : p.flank, to = s.legacy ? a.length : p.flank + p.bins;
    var auto = Math.max(maxOf(a, from, to), maxOf(b, from, to));
    if (s.legacy) auto = Math.ceil(auto);
    var layers = s.layers || autoLayers(p.bins), max = s.max || auto;
    var win = s.smooth === "bin" ? p.binSize : s.smooth === "none" ? 0 : +s.smooth;
    var pa = profile(reg.tracks[0], p, win), pb = profile(reg.tracks[1], p, win), env = new Float64Array(pa.y.length);
    for (var i = 0; i < env.length; i++) env[i] = Math.max(pa.y[i], pb.y[i]);
    var f = max > 0 ? field(a, b, layers, max, p.flank, s.legacy) : {H: new Float64Array(layers * p.bins), V: new Float64Array(layers * p.bins)};
    return {plan: p, layers: layers, max: max, autoMax: auto, step: max / layers, H: f.H, V: f.V,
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
    c.push("-l", r.layers);
    if (s.max) c.push("--max", s.max);
    if (s.legacy) c.push("--legacy");
    if (s.envelope !== "fill") c.push("--envelope", s.envelope);
    if (s.smooth !== "bin") c.push("--smooth", s.smooth);
    if (!s.tracks) c.push("--no-tracks");
    if (s.title) c.push("--title", quote(s.title));
    if (s.height && s.height !== 1) c.push("--panel-height", +g.height.toFixed(4));
    if (s.arrow && s.arrow !== 1) c.push("--arrow-width", +g.arrowWidth.toFixed(6), "--arrow-scale", +g.arrowScale.toFixed(5));
    return c.join(" ");
  }

  return {REACH: REACH, GEO: GEO, unpack: unpack, compute: compute, geometry: geometry, arrow: arrow, command: command,
          makePlan: makePlan, autoLayers: autoLayers, niceBinSize: niceBinSize};
});
