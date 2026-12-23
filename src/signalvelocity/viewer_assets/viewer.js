/* Page logic: settings, figure drawing (SVG) and navigation. The numbers come from SVEngine. */
(function () {
  "use strict";
  var E = SVEngine, D = JSON.parse(document.getElementById("data").textContent);
  var C = {gain: "#d6303b", loss: "#2b6cd4", ink: "#1d1f23", ink2: "#5f6670", grid: "#e4e7eb",
           env: "#e9ecf0", envEdge: "#c3c9d1", a: "#8c939d", b: "#1d1f23", neutral: "#8b929c", shared: "#b4bac3"};
  var FONT = "Arial, Helvetica, 'Liberation Sans', sans-serif";
  var LA = D.files.labels[0], LB = D.files.labels[1];
  var $ = function (id) { return document.getElementById(id); };
  var s = Object.assign({}, D.init), reg, view, last, frame = 0;

  // ---------------------------------------------------------------- helpers
  function esc(t) { return String(t).replace(/[&<>"']/g, function (c) { return "&#" + c.charCodeAt(0) + ";"; }); }
  function int(x) { return Math.round(x).toString().replace(/\B(?=(\d{3})+$)/g, ","); }
  function num(x, d) { return !isFinite(x) ? "0" : +x.toPrecision(d || 3) + ""; }
  function f1(x) { return Math.round(x * 100) / 100; }
  function t1(x) { return Math.round(x * 10) / 10; }      // outlines: keeps saved files small
  /* Estimated width of 12 px text; capitals and digits are wider. */
  function wide(t) { return String(t).split("").reduce(function (w, c) { return w + (/[A-Z0-9%@]/.test(c) ? 8.6 : 6.6); }, 0); }
  function ticks(lo, hi, n) {
    var raw = (hi - lo) / n, m = Math.pow(10, Math.floor(Math.log10(raw))), q = raw / m;
    var st = (q <= 1 ? 1 : q <= 2 ? 2 : q <= 2.5 ? 2.5 : q <= 5 ? 5 : 10) * m, out = [];
    for (var k = Math.ceil(lo / st - 1e-9); k * st <= hi + st * 1e-9; k++) out.push(k * st);
    return out;
  }
  function rgb(h) { return [1, 3, 5].map(function (i) { return parseInt(h.substr(i, 2), 16); }); }
  /* Flow colour: neutral grey at 0, full gain or loss colour at 1 or -1. */
  function mix(c) { var a = rgb(C.neutral), b = rgb(c > 0 ? C.gain : C.loss); return "rgb(" + a.map(function (v, i) { return Math.round(v + Math.abs(c) * (b[i] - v)); }).join() + ")"; }
  function flowColour(st) { return st[2] ? C.shared : mix(st[0]); }
  function text(x, y, t, o) {
    o = o || {};
    return '<text x="' + f1(x) + '" y="' + f1(y) + '" font-size="' + (o.size || 12) + '" fill="' + (o.fill || C.ink2) + '"' +
      (o.anchor ? ' text-anchor="' + o.anchor + '"' : "") + (o.bold ? ' font-weight="700"' : "") + (o.more || "") + ">" + esc(t) + "</text>";
  }
  function line(x1, y1, x2, y2, col, w) {
    return '<line x1="' + f1(x1) + '" y1="' + f1(y1) + '" x2="' + f1(x2) + '" y2="' + f1(y2) + '" stroke="' + col + '" stroke-width="' + (w || 1) + '"/>';
  }

  // ---------------------------------------------------------------- figure
  function draw(r, W) {
    var g = E.geometry(r, s), p = r.plan, k = W / E.GEO.figWidth;
    var L = E.GEO.marginL * k, A = g.axisWidth * k, R = L + A, span = p.dispEnd - p.dispStart;
    var X = function (bp) { return L + (bp - p.dispStart) / span * A; };
    var top = 58, hv = g.height * k, y0 = top + hv, o = [];
    var Yv = function (v) { return y0 - v / g.yTop * hv; };

    o.push(text(L, 22, s.title || LB + " vs " + LA, {size: 17, fill: C.ink, bold: true}));
    o.push(text(L, 41, reg.chrom + ":" + int(p.start) + "-" + int(p.end) + "  ·  " + int(p.binSize) + " bp bins × " + p.bins +
      "  ·  " + (s.style === "flow" ? "flow, reach " + int(p.reach) + " bp" : r.layers + " layers of " + num(r.step) + (s.legacy ? "  ·  v0.2.0 calculation" : ""))));
    var both = s.style === "flow" && s.unchanged === "grey", lw = wide("higher in " + LB) + 15, kx = R - 2 * lw - 12 - (both ? wide("in both") + 27 : 0);
    [["higher in " + LB, C.gain], ["lower in " + LB, C.loss]].concat(both ? [["in both", C.shared]] : []).forEach(function (q, i) {
      var x = kx + i * (lw + 12);
      o.push('<path d="M' + f1(x) + ' 45l10 4.5l-10 4.5z" fill="' + q[1] + '"/>' + text(x + 15, 53.5, q[0], {fill: C.ink}));
    });

    // velocity panel
    var clip = '<defs><clipPath id="cv"><rect x="' + f1(L) + '" y="' + top + '" width="' + f1(A) + '" height="' + f1(hv) + '"/></clipPath></defs>';
    o.push(clip);
    if (s.envelope !== "none" && !r.empty) {
      var line0 = steps(r.env, r, X, Yv);
      o.push('<g clip-path="url(#cv)">');
      if (s.envelope === "fill") o.push('<path d="' + line0 + "V" + f1(y0) + "H" + f1(L) + 'z" fill="' + C.env + '"/>');
      o.push('<path d="' + line0 + '" fill="none" stroke="' + C.envEdge + '" stroke-width="1"/></g>');
    }
    if (r.flow && !r.empty) {
      flowPaths(o, r, g, k, L, y0);
      yAxis(o, L, top, y0, g.yTop, Yv);
    } else if (!r.empty) {
      for (var q = 1; q <= r.layers; q++) o.push(line(L, Yv(q * r.step), R, Yv(q * r.step), C.grid, .8));
      o.push("<g>");
      for (var y = 0; y < r.layers; y++) for (var j = 0; j < p.bins; j++) {
        var v = r.V[y * p.bins + j], al = Math.min(1, Math.abs(v) / E.GEO.alphaRamp);
        if (al <= .02) continue;
        var cx = X(p.dispStart + (j + .5) * p.binSize), cy = Yv((r.layers - y - .5) * r.step);
        var d = E.arrow(r.H[y * p.bins + j], v, g).map(function (c) { return f1(cx + c[0] * k) + " " + f1(cy - c[1] * k); });
        o.push('<path d="M' + d.join("L") + 'z" fill="' + (v >= 0 ? C.gain : C.loss) + '"' + (al < 1 ? ' fill-opacity="' + f1(al) + '"' : "") + "/>");
      }
      o.push("</g>");
      yAxis(o, L, top, y0, g.yTop, Yv);
    } else {
      o.push(text(L + A / 2, top + hv / 2, "No signal in this region", {anchor: "middle", size: 14}), line(L, y0, R, y0, C.ink2, .8));
    }
    var bottom = y0, tr = null;

    // both signals
    if (s.tracks) {
      var ta = y0 + 14, ht = E.GEO.trackHeight * k, tb = ta + ht, m = Math.max(r.envMax, 1e-9) * 1.08;
      var Yt = function (v) { return tb - Math.max(0, v) / m * ht; };
      o.push('<path d="' + steps(r.env, r, X, Yt) + "V" + f1(tb) + "H" + f1(L) + 'z" fill="' + C.env + '"/>');
      o.push('<path d="' + between(r, X, Yt, true) + '" fill="' + C.gain + '" fill-opacity=".28"/>');
      o.push('<path d="' + between(r, X, Yt, false) + '" fill="' + C.loss + '" fill-opacity=".28"/>');
      o.push('<path d="' + steps(r.pa, r, X, Yt) + '" fill="none" stroke="' + C.a + '" stroke-width="1.5"/>');
      o.push('<path d="' + steps(r.pb, r, X, Yt) + '" fill="none" stroke="' + C.b + '" stroke-width="1.5"/>');
      if (!r.empty) yAxis(o, L, ta, tb, m, Yt);
      var wb = wide(LB) + 24, wa = wide(LA) + 24, halo = ' stroke="#fff" stroke-width="3" paint-order="stroke"';
      o.push(line(R - wb, ta + 8, R - wb + 16, ta + 8, C.b, 2.5), text(R - wb + 21, ta + 12, LB, {fill: C.ink, more: halo}));
      o.push(line(R - wb - wa - 8, ta + 8, R - wb - wa + 8, ta + 8, C.a, 2.5), text(R - wb - wa + 13, ta + 12, LA, {fill: C.ink, more: halo}));
      bottom = tb; tr = [ta, tb];
    }
    if (s.genes && reg.genes.length) bottom = genes(o, X, L, R, bottom + 12, p);

    // genome axis
    var ax = bottom + (s.genes && reg.genes.length ? 4 : 0), dec = span <= 1.5e6 ? 3 : span <= 1.5e7 ? 2 : 1;
    o.push(line(L, ax, R, ax, C.ink2, .8));
    ticks(p.dispStart, p.dispEnd, 6).forEach(function (t) {
      o.push(line(X(t), ax, X(t), ax + 5, C.ink2, .8), text(X(t), ax + 18, span <= 6e4 ? int(t) : (t / 1e6).toFixed(dec) + " Mb", {anchor: "middle"}));
    });
    o.push(text(L + A / 2, ax + 36, reg.chrom, {anchor: "middle"}));
    var H = Math.ceil(ax + 44);
    last = {r: r, g: g, W: W, H: H, L: L, A: A, top: top, y0: y0, bottom: ax, tr: tr};
    return '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ' + f1(W) + " " + H + '" width="' + f1(W) + '" height="' + H + '" font-family="' + FONT +
      '" role="img" aria-label="Velocity plot"><rect width="100%" height="100%" fill="#fff"/>' + o.join("") + '<g id="hover"></g></svg>';
  }

  function flowPaths(o, r, g, k, L, y0) {
    var P = function (c) { return f1(L + c[0] * k) + " " + f1(y0 - c[1] * k); }, heads = "";
    o.push('<g fill="none" stroke-linecap="round" stroke-linejoin="round" class="flow">');
    E.flowLines(r, g, s).forEach(function (l) {
      l.pieces.forEach(function (q) {
        var d = [];
        for (var i = q[0]; i < q[1]; i += 2) d.push(P(l.points[i]));       // every second point is smooth enough
        d.push(P(l.points[q[1]]));
        o.push('<path d="M' + d.join("L") + '" stroke="' + flowColour(l.styles[q[0]]) + '" stroke-width="' + f1(l.styles[q[0]][1] * s.weight * k / 72) + '"/>');
      });
      l.heads.forEach(function (h) { heads += '<path d="M' + h[1].map(P).join("L") + 'z" fill="' + flowColour(l.styles[h[0]]) + '"/>'; });
    });
    o.push("</g><g>" + heads + "</g>");
  }

  function yAxis(o, x, t, b, max, Y) {
    o.push(line(x, t, x, b, C.ink2, .8));
    ticks(0, max, 3).forEach(function (v) { o.push(line(x - 5, Y(v), x, Y(v), C.ink2, .8), text(x - 8, Y(v) + 4, num(v, 6), {anchor: "end"})); });
    var ym = (t + b) / 2, xm = x - 48;
    o.push(text(xm, ym, "signal", {anchor: "middle", fill: C.ink, more: ' transform="rotate(-90 ' + f1(xm) + " " + f1(ym) + ')"'}));
  }
  function steps(v, r, X, Y) {
    var x0 = r.plan.dispStart, py = t1(Y(v[0])), d = "M" + f1(X(x0)) + " " + py;
    for (var i = 1; i < v.length; i++) { var y = t1(Y(v[i])); if (y !== py) { d += "H" + f1(X(x0 + i * r.res)) + "V" + y; py = y; } }
    return d + "H" + f1(X(x0 + v.length * r.res));
  }
  /* Area between the two signals where B is higher (up) or lower. */
  function between(r, X, Y, up) {
    var a = r.pa, b = r.pb, n = a.length, x0 = r.plan.dispStart, d = "", i = 0;
    while (i < n) {
      if (up ? !(b[i] > a[i]) : !(b[i] < a[i])) { i++; continue; }
      var j = i, fwd = "", back = [], pa = null, pb = null;
      for (; j < n && (up ? b[j] > a[j] : b[j] < a[j]); j++) {
        var x = f1(X(x0 + j * r.res)), yb = t1(Y(b[j])), ya = t1(Y(a[j]));
        if (pb === null) fwd = "M" + x + " " + yb; else if (yb !== pb) fwd += "H" + x + "V" + yb;
        if (pa !== null && ya !== pa) back.push("H" + x + "V" + pa);
        pa = ya; pb = yb;
      }
      d += fwd + "H" + f1(X(x0 + j * r.res)) + "V" + pa + back.reverse().join("") + "H" + f1(X(x0 + i * r.res)) + "z"; i = j;
    }
    return d || "M0 0";
  }

  function genes(o, X, L, R, y, p) {
    var lanes = [], rowH = 21, hidden = 0;
    reg.genes.forEach(function (g) {
      if (g.end <= p.dispStart || g.start >= p.dispEnd) return;
      var a = Math.max(L, X(g.start)), b = Math.min(R, Math.max(X(g.end), X(g.start) + 1.5)), w = wide(g.name) + 6;
      var side = b + w <= R ? "r" : a - w >= L ? "l" : "m";
      var from = side === "l" ? a - w : a, to = side === "r" ? b + w : b, n = 0;
      while (n < lanes.length && lanes[n] > from - 6) n++;
      if (n >= 6) { hidden++; return; }
      lanes[n] = to;
      var c = y + n * rowH + 9, col = C.ink2, dir = g.strand === "-" ? -1 : 1;
      o.push(line(a, c, b, c, col, 1));
      if (g.strand !== ".") for (var x = a + 14; x < b - 5; x += 30) o.push('<path d="M' + f1(x - 2.5 * dir) + " " + (c - 3) + "l" + 3.5 * dir + " 3l" + -3.5 * dir + ' 3" fill="none" stroke="' + col + '"/>');
      [[g.exons, 6], [g.cds, 12]].forEach(function (q) {
        q[0].forEach(function (e) {
          var ea = Math.max(L, X(e[0])), eb = Math.min(R, X(e[1]));
          if (eb > L && ea < R) o.push('<rect x="' + f1(ea) + '" y="' + (c - q[1] / 2) + '" width="' + f1(Math.max(1, eb - ea)) + '" height="' + q[1] + '" fill="' + col + '"/>');
        });
      });
      var halo = ' font-style="italic" stroke="#fff" stroke-width="4" paint-order="stroke"';
      if (side === "r") o.push(text(b + 5, c + 4, g.name, {fill: C.ink, more: ' font-style="italic"'}));
      else if (side === "l") o.push(text(a - 5, c + 4, g.name, {fill: C.ink, anchor: "end", more: ' font-style="italic"'}));
      else o.push(text((a + b) / 2, c + 4, g.name, {fill: C.ink, anchor: "middle", more: halo}));
    });
    var h = Math.max(1, lanes.length) * rowH;
    if (hidden) { o.push(text(R, y + h + 10, "+ " + hidden + " more genes", {anchor: "end", size: 11})); h += 14; }
    return y + h;
  }

  // ---------------------------------------------------------------- state
  function setRegion(i) {
    reg = D.regions[i];
    if (!reg.data) reg.data = {native: reg.native, tracks: reg.tracks.map(function (t) { return E.unpack(t, reg.dataStart); })};
    view = [reg.start, reg.end];
    $("genesRow").hidden = !reg.genes.length;
    render();
  }

  /* Keep the view and its hidden flank bins inside the embedded data. */
  function moveTo(a, b) {
    var lo = reg.dataStart, hi = reg.data.tracks[0].end, len = Math.max(50, Math.round(b - a)), mid = (a + b) / 2, p, i;
    for (i = 0; i < 400; i++) {
      p = E.makePlan(0, len, s, reg.native);
      if ((p.bins + 2 * p.flank) * p.binSize + 1 <= hi - lo || len <= 50) break;
      len = Math.max(50, Math.floor(len * .98));
    }
    a = Math.max(0, Math.round(mid - len / 2));
    for (i = 0; i < 3; i++) {
      p = E.makePlan(a, a + len, s, reg.native);
      if (p.fetchStart < lo) a += lo - p.fetchStart; else if (p.fetchEnd > hi) a -= p.fetchEnd - hi;
    }
    view = [a, a + len];
    render();
  }

  function render() { if (!frame) frame = requestAnimationFrame(function () { frame = 0; paint(); }); }

  function paint() {
    var r = E.compute(reg.data, view[0], view[1], s), W = Math.max(560, $("stage").clientWidth);
    $("figure").innerHTML = draw(r, W);
    $("tip").hidden = true;
    sync(r);
    $("cmd").textContent = E.command(D.files, reg.chrom, r, s);
    var n = reg.warnings.slice();
    if (r.outside) n.push("The hidden bins beside this view reach past the data in this page, so " + (s.style === "flow" ? "the flow near the edges" : "arrows in the outermost columns") + " can differ from the command line. Use " + (s.style === "flow" ? "a shorter reach" : "more bins") + " or a smaller region.");
    if (r.plan.binSize < reg.native) n.push("The bins (" + r.plan.binSize + " bp) are finer than the tracks (" + reg.native + " bp), so neighbouring bins repeat values.");
    if (!r.empty && s.envelope !== "none" && r.envMax > 1.5 * r.max) n.push("The shape is cut off at the top because the signal is more than 1.5 times the value set for the top.");
    $("notes").innerHTML = n.map(function (t) { return "<li>" + esc(t) + "</li>"; }).join("");
  }

  function set(id, v) { if (document.activeElement !== $(id) || $(id).type === "range") $(id).value = v; }
  function sync(r) {
    set("region", reg.chrom + ":" + int(view[0]) + "-" + int(view[1])); $("region").classList.remove("bad");
    set("bins", r.plan.bins); $("binsOut").textContent = r.plan.bins + " × " + int(r.plan.binSize) + " bp"; set("binSize", r.plan.binSize);
    $("binsAuto").setAttribute("aria-pressed", s.binMode === "auto");
    set("layers", r.layers); $("layersOut").textContent = r.layers; $("layersAuto").setAttribute("aria-pressed", !s.layers);
    $("maxOut").textContent = num(r.max, 4); $("maxAuto").setAttribute("aria-pressed", !s.max); set("maxNum", num(r.max, 4));
    if (document.activeElement !== $("max") || !s.max) $("max").value = r.autoMax > 0 ? Math.round(100 * Math.log10(r.max / r.autoMax)) : 0;
    set("arrow", s.arrow); $("arrowOut").textContent = Math.round(s.arrow * 100) + "%";
    set("height", s.height); $("heightOut").textContent = Math.round(s.height * 100) + "%";
    document.querySelectorAll("[data-for]").forEach(function (e) { e.hidden = e.getAttribute("data-for") !== s.style; });
    document.querySelectorAll("[name=style]").forEach(function (e) { e.checked = e.value === s.style; });
    $("maxLabel").textContent = s.style === "flow" ? "Signal scale" : "Signal at top layer";
    var reach = s.style === "flow" ? r.plan.reach : 0;
    if (reach) { $("reachOut").textContent = int(reach) + " bp"; if (document.activeElement !== $("reach") || !s.reach) $("reach").value = reachPos(reach); }
    $("reachAuto").setAttribute("aria-pressed", !s.reach);
    set("minMove", s.minMove); $("minMoveOut").textContent = s.minMove ? "below " + num(s.minMove * 100) + "%" : "off";
    set("density", s.density); $("densityOut").textContent = Math.round(s.density * 100) + "%";
    set("weight", s.weight); $("weightOut").textContent = Math.round(s.weight * 100) + "%";
    if (document.activeElement !== $("minChange")) $("minChange").value = 100 * Math.log(s.minChange / .001) / Math.log(300);
    $("minChangeOut").textContent = "below " + num(s.minChange * 100) + "%"; set("minChangeNum", num(s.minChange * 100));
    $("unchanged").value = s.unchanged;
    set("title", s.title); $("title").placeholder = LB + " vs " + LA;
    $("smooth").value = s.smooth; $("envelope").checked = s.envelope !== "none";
    ["tracks", "genes", "legacy"].forEach(function (k) { $(k).checked = s[k]; });
  }

  // ---------------------------------------------------------------- controls
  function on(id, ev, fn) { $(id).addEventListener(ev, function (e) { fn(e.target, e); render(); }); }
  /* Reach slider: 0-100 = 1-40% of the view on a log scale. */
  function reachPos(bp) { return Math.round(100 * Math.log(bp / (view[1] - view[0]) * 100) / Math.log(40)); }
  function reachAt(pos) { var v = (view[1] - view[0]) / 100 * Math.pow(40, pos / 100); return Math.max(1, Math.round(+v.toPrecision(2))); }
  document.querySelectorAll("[name=style]").forEach(function (e) { e.addEventListener("change", function () { s.style = e.value; moveTo(view[0], view[1]); }); });
  on("reach", "input", function (t) { s.reach = reachAt(+t.value); });
  on("reachAuto", "click", function () { s.reach = 0; });
  /* Weak changes: slider 0-100 = 0.1-30% on a log scale. */
  on("minChange", "input", function (t) { s.minChange = +(.001 * Math.pow(300, t.value / 100)).toPrecision(2); });
  on("minChangeNum", "input", function (t) { var v = +t.value; if (v > 0 && v <= 100) s.minChange = +(v / 100).toPrecision(6); });
  ["density", "weight", "minMove"].forEach(function (k) { on(k, "input", function (t) { s[k] = +t.value; }); });
  on("bins", "input", function (t) { s.binMode = "n"; s.bins = +t.value; });
  on("binSize", "input", function (t) { var v = Math.floor(+t.value); if (v >= 1 && (view[1] - view[0]) / v <= 1000) { s.binMode = "size"; s.binSize = v; } });
  on("binsAuto", "click", function () { s.binMode = "auto"; });
  on("layers", "input", function (t) { s.layers = +t.value; });
  on("layersAuto", "click", function () { s.layers = 0; });
  on("max", "input", function (t) { if (last.r.autoMax > 0) s.max = +(last.r.autoMax * Math.pow(10, t.value / 100)).toPrecision(4); });
  on("maxNum", "input", function (t) { if (+t.value > 0) s.max = +t.value; });
  on("maxAuto", "click", function () { s.max = 0; });
  on("arrow", "input", function (t) { s.arrow = +t.value; });
  on("height", "input", function (t) { s.height = +t.value; });
  on("unchanged", "change", function (t) { s.unchanged = t.value; });
  on("smooth", "change", function (t) { s.smooth = t.value; });
  on("envelope", "change", function (t) { s.envelope = t.checked ? (D.init.envelope === "line" ? "line" : "fill") : "none"; });
  ["tracks", "genes", "legacy"].forEach(function (k) { on(k, "change", function (t) { s[k] = t.checked; }); });
  on("title", "input", function (t) { s.title = t.value; });
  on("reset", "click", function () { s = Object.assign({}, D.init); });
  $("home").onclick = function () { view = [reg.start, reg.end]; render(); };
  function zoom(f, at) { var len = view[1] - view[0], c = at === undefined ? (view[0] + view[1]) / 2 : at, q = (c - view[0]) / len; moveTo(c - q * len * f, c + (1 - q) * len * f); }
  $("zoomIn").onclick = function () { zoom(1 / 1.5); };
  $("zoomOut").onclick = function () { zoom(1.5); };
  $("go").onsubmit = function (e) {
    e.preventDefault();
    var m = /^\s*(?:([^\s:]+)\s*:)?\s*([\d,]+)\s*[-:]\s*([\d,]+)\s*$/.exec($("region").value), a = m && +m[2].replace(/,/g, ""), b = m && +m[3].replace(/,/g, "");
    if (m && (!m[1] || m[1] === reg.chrom) && b > a && b > reg.dataStart && a < reg.data.tracks[0].end) { $("region").blur(); moveTo(a, b); return; }
    $("region").classList.add("bad");
    $("notes").innerHTML = "<li>" + esc("This page holds " + reg.chrom + ":" + int(reg.dataStart) + "-" + int(reg.data.tracks[0].end) + ". For another region run signalvelocity --viewer again.") + "</li>";
  };
  if (["bin", "none"].indexOf(s.smooth) < 0) $("smooth").add(new Option(s.smooth + " bp mean", s.smooth));
  $("fromA").textContent = LA; $("toB").textContent = LB;
  if (D.regions.length > 1) {
    D.regions.forEach(function (r, i) { $("regions").add(new Option(r.name || r.chrom + ":" + int(r.start) + "-" + int(r.end), i)); });
    $("regions").hidden = false; $("regions").onchange = function () { setRegion(+this.value); };
  }

  // ---------------------------------------------------------------- pointer
  var drag = null, fig = $("figure");
  function where(e) {
    var b = fig.getBoundingClientRect(), k = last.W / b.width, p = last.r.plan, x = (e.clientX - b.left) * k, y = (e.clientY - b.top) * k;
    return {x: x, y: y, px: e.clientX - b.left, py: e.clientY - b.top, w: b.width, bp: p.dispStart + (x - last.L) / last.A * (p.dispEnd - p.dispStart), perPx: (p.dispEnd - p.dispStart) / last.A * k};
  }
  fig.addEventListener("pointerdown", function (e) { if (e.button) return; drag = {x: e.clientX, view: view.slice(), per: where(e).perPx}; fig.setPointerCapture(e.pointerId); });
  fig.addEventListener("pointermove", function (e) {
    if (drag) {
      var d = (drag.x - e.clientX) * drag.per;
      if (Math.abs(drag.x - e.clientX) > 3 || fig.classList.contains("drag")) { fig.classList.add("drag"); moveTo(drag.view[0] + d, drag.view[1] + d); }
      return;
    }
    hover(where(e));
  });
  ["pointerup", "pointercancel"].forEach(function (n) { fig.addEventListener(n, function () { drag = null; fig.classList.remove("drag"); }); });
  fig.addEventListener("pointerleave", function () { $("tip").hidden = true; var h = $("hover"); if (h) h.innerHTML = ""; });
  fig.addEventListener("wheel", function (e) { if (!e.ctrlKey && !e.metaKey) return; e.preventDefault(); zoom(Math.exp(Math.max(-50, Math.min(50, e.deltaY)) * .006), where(e).bp); }, {passive: false});

  function hover(q) {
    var r = last.r, p = r.plan, j = Math.floor((q.bp - p.dispStart) / p.binSize), tip = $("tip");
    if (j < 0 || j >= p.bins || q.y < last.top || q.y > last.bottom || r.empty) { tip.hidden = true; $("hover").innerHTML = ""; return; }
    var w = last.A / p.bins, x = last.L + j * w, a = r.a[j], b = r.b[j], st = p.dispStart + j * p.binSize, h = "";
    var rows = [[LA, num(a, 4)], [LB, num(b, 4)], ["Difference", (b > a ? "+" : "") + num(b - a, 3)]];
    h += '<rect x="' + f1(x) + '" y="' + last.top + '" width="' + f1(w) + '" height="' + f1(last.bottom - last.top) + '" fill="' + C.ink + '" fill-opacity=".07"/>';
    var v = (last.y0 - q.y) / (last.y0 - last.top) * last.g.yTop, k = Math.floor(v / r.step);
    if (r.flow) {
      var i = j + p.flank, S = r.flow.S[i], mv = r.flow.D[i] - S, J = r.flow.J[i], sg = function (x) { return (x > 0 ? "+" : "") + num(x, 3); };
      rows.push(["  by movement " + (J > 0 ? "→" : "←"), sg(mv)], ["  gained or lost in place", sg(S)]);
    } else if (q.y <= last.y0 && k >= 0 && k < r.layers) {
      var c = (r.layers - 1 - k) * p.bins + j, V = r.V[c], H = r.H[c];
      rows.push(["Layer " + (k + 1), num(k * r.step) + " to " + num((k + 1) * r.step)], ["Arrow up/down", (V > 0 ? "+" : "") + V.toFixed(2)], ["Arrow left/right", (H > 0 ? "+" : "") + H.toFixed(2)]);
      var ch = (last.y0 - last.top) * r.step / last.g.yTop;
      h += '<rect x="' + f1(x) + '" y="' + f1(last.y0 - (k + 1) * ch) + '" width="' + f1(w) + '" height="' + f1(ch) + '" fill="none" stroke="' + C.ink2 + '"/>';
    }
    $("hover").innerHTML = h;
    tip.innerHTML = '<div class="head">' + int(st) + "-" + int(st + p.binSize) + "</div><table>" + rows.map(function (t) { return "<tr><td>" + esc(t[0]) + "</td><td>" + esc(t[1]) + "</td></tr>"; }).join("") + "</table>";
    tip.hidden = false;
    tip.style.left = (q.px + 16 + tip.offsetWidth > q.w ? q.px - 16 - tip.offsetWidth : q.px + 16) + "px";
    tip.style.top = Math.max(0, q.py - 20) + "px";
  }

  // ---------------------------------------------------------------- export
  function svgText() { var c = fig.querySelector("svg").cloneNode(true), h = c.querySelector("#hover"); h.parentNode.removeChild(h); return new XMLSerializer().serializeToString(c); }
  function save(blob, ext) {
    var a = document.createElement("a"), n = [LB, "vs", LA].join("_") + "." + reg.chrom + "_" + view[0] + "_" + view[1] + ".velocity." + ext;
    a.href = URL.createObjectURL(blob); a.download = n.replace(/[^A-Za-z0-9._-]+/g, "_"); a.click();
    setTimeout(function () { URL.revokeObjectURL(a.href); }, 5000);
  }
  $("saveSvg").onclick = function () { save(new Blob([svgText()], {type: "image/svg+xml"}), "svg"); };
  $("savePng").onclick = function () {
    var im = new Image(), k = 3, W = last.W, H = last.H;
    im.onload = function () {
      var c = document.createElement("canvas"); c.width = W * k; c.height = H * k; c.getContext("2d").drawImage(im, 0, 0, c.width, c.height);
      c.toBlob(function (b) { save(b, "png"); }, "image/png");
    };
    im.src = "data:image/svg+xml;charset=utf-8," + encodeURIComponent(svgText());
  };
  $("copy").onclick = function () {
    var b = this, ok = function () { b.textContent = "Copied"; setTimeout(function () { b.textContent = "Copy"; }, 1500); };
    function old() { var g = getSelection(), q = document.createRange(); q.selectNodeContents($("cmd")); g.removeAllRanges(); g.addRange(q); if (document.execCommand("copy")) ok(); }
    if (navigator.clipboard && isSecureContext) navigator.clipboard.writeText($("cmd").textContent).then(ok, old); else old();
  };

  addEventListener("resize", render);
  setRegion(0);
})();
