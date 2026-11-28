/* MechaNet's 3D view of a slab: atoms as shaded spheres on a canvas, written for these pages.
 *
 * Data: window.MN.structures (mn-structures.js, written by conf.py from data/ruo2_snapshot.json):
 * the reference slab, every starting structure as the atoms it adds, moves or drops, the reactive
 * sites, the cell and the default view. A <figure class="mn-viewer" data-structure="ID"> becomes a
 * viewer; the still picture inside it stays for readers without JavaScript.
 *
 * Drag to rotate, pinch to zoom; with the picture focused (clicked), the wheel zooms too, arrow
 * keys rotate, + and - zoom and 0 resets. The wheel leaves a picture that is not focused alone,
 * and on a touch screen a finger moving up or down scrolls the page (mechanet.css: touch-action),
 * so that scrolling down a page never gets caught in a picture. Colours come from the CSS
 * variables of mechanet.css (light and dark mode).
 */
(function () {
  "use strict";
  var MN = (window.MN = window.MN || {});
  if (MN.Viewer) return;

  // ---------------------------------------------------------------- 3x3 matrices (rows)
  function mul(a, b) {
    var out = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
    for (var i = 0; i < 3; i++)
      for (var j = 0; j < 3; j++) out[i][j] = a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j];
    return out;
  }
  function rotX(t) {
    var c = Math.cos(t), s = Math.sin(t);
    return [[1, 0, 0], [0, c, -s], [0, s, c]];
  }
  function rotY(t) {
    var c = Math.cos(t), s = Math.sin(t);
    return [[c, 0, s], [0, 1, 0], [-s, 0, c]];
  }
  function apply(m, p) {
    return [
      m[0][0] * p[0] + m[0][1] * p[1] + m[0][2] * p[2],
      m[1][0] * p[0] + m[1][1] * p[1] + m[1][2] * p[2],
      m[2][0] * p[0] + m[2][1] * p[1] + m[2][2] * p[2],
    ];
  }
  function copy(m) {
    return m.map(function (row) { return row.slice(); });
  }

  // ---------------------------------------------------------------- colours of the page
  var probe = document.createElement("canvas").getContext("2d");
  function rgbOf(color) {
    probe.fillStyle = "#000000";
    probe.fillStyle = color || "#000000";
    var s = probe.fillStyle;
    if (s.charAt(0) === "#") return [parseInt(s.substr(1, 2), 16), parseInt(s.substr(3, 2), 16), parseInt(s.substr(5, 2), 16)];
    var m = s.match(/[\d.]+/g) || [0, 0, 0];
    return [+m[0], +m[1], +m[2]];
  }
  function mix(a, b, t) {
    return [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t];
  }
  function css(c, alpha) {
    var r = Math.round(c[0]), g = Math.round(c[1]), b = Math.round(c[2]);
    return alpha === undefined ? "rgb(" + r + "," + g + "," + b + ")" : "rgba(" + r + "," + g + "," + b + "," + alpha + ")";
  }
  function palette(el) {
    var style = getComputedStyle(el);
    function v(name, fallback) {
      return rgbOf(style.getPropertyValue(name).trim() || fallback);
    }
    var elements = {};
    return {
      bg: v("--mn-viewer-bg", "#ffffff"),
      fg: v("--mn-fg", "#222222"),
      fg2: v("--mn-fg2", "#666666"),
      site: {
        bridge: v("--mn-orange", "#eb6834"),
        terminal: v("--mn-blue", "#2a78d6"),
        open_metal: v("--mn-green", "#0ca30c"),
        other: v("--mn-blue", "#2a78d6"),
      },
      element: function (symbol) {
        if (!elements[symbol]) elements[symbol] = v("--mn-el-" + symbol, style.getPropertyValue("--mn-el-other").trim() || "#a3a29b");
        return elements[symbol];
      },
    };
  }

  // ---------------------------------------------------------------- structures from the data
  function atomsOf(data, id) {
    var byId = {}, list = [];
    data.ref.forEach(function (a) {
      byId[a[0]] = { id: a[0], el: a[1], p: [a[2], a[3], a[4]], ads: false };
      list.push(a[0]);
    });
    if (id && id !== "ref") {
      var start = data.starts[id];
      if (!start) return null;
      start.drop.forEach(function (aid) { delete byId[aid]; });
      start.atoms.forEach(function (a) {
        var isNew = !(a[0] in byId) && list.indexOf(a[0]) < 0;
        byId[a[0]] = { id: a[0], el: a[1], p: [a[2], a[3], a[4]], ads: isNew };
        if (list.indexOf(a[0]) < 0) list.push(a[0]);
      });
    }
    return list.filter(function (aid) { return aid in byId; }).map(function (aid) { return byId[aid]; });
  }

  // The cell's two in-plane vectors (the third is the one across the vacuum).
  function plane(data) {
    var n = data.normal, cell = data.cell;
    var across = [0, 1, 2].reduce(function (best, i) {
      var d = Math.abs(cell[i][0] * n[0] + cell[i][1] * n[1] + cell[i][2] * n[2]);
      return d > best.d ? { i: i, d: d } : best;
    }, { i: 2, d: -1 }).i;
    var ab = [0, 1, 2].filter(function (i) { return i !== across; });
    return [cell[ab[0]], cell[ab[1]]];
  }

  // Periodic images of the atoms within `margin` (Angstrom) of the cell, in the plane of the surface.
  function withImages(atoms, data, margin) {
    var ab = plane(data), a = ab[0], b = ab[1];
    var aa = a[0] * a[0] + a[1] * a[1] + a[2] * a[2], bb = b[0] * b[0] + b[1] * b[1] + b[2] * b[2];
    var abd = a[0] * b[0] + a[1] * b[1] + a[2] * b[2], det = aa * bb - abd * abd;
    var mu = margin / Math.sqrt(aa), mv = margin / Math.sqrt(bb);
    function frac(p) {
      var pa = p[0] * a[0] + p[1] * a[1] + p[2] * a[2], pb = p[0] * b[0] + p[1] * b[1] + p[2] * b[2];
      return [(pa * bb - pb * abd) / det, (pb * aa - pa * abd) / det];
    }
    var out = atoms.slice();
    atoms.forEach(function (atom) {
      for (var i = -1; i <= 1; i++)
        for (var j = -1; j <= 1; j++) {
          if (!i && !j) continue;
          var p = [atom.p[0] + i * a[0] + j * b[0], atom.p[1] + i * a[1] + j * b[1], atom.p[2] + i * a[2] + j * b[2]];
          var f = frac(p);
          if (f[0] >= -mu && f[0] <= 1 + mu && f[1] >= -mv && f[1] <= 1 + mv)
            out.push({ id: atom.id, el: atom.el, p: p, ads: atom.ads, image: true });
        }
    });
    return out;
  }

  // ---------------------------------------------------------------- one viewer
  function Viewer(figure, data, id, options) {
    options = options || {};
    this.figure = figure;
    this.data = data;
    this.compact = figure.classList.contains("mn-viewer-compact");
    this.margin = options.margin === undefined ? data.margin || 1.5 : options.margin;
    this.images = options.images !== false;
    this.stage = figure.querySelector(".mn-viewer-stage") || figure;
    this.canvas = document.createElement("canvas");
    this.canvas.className = "mn-viewer-canvas";
    this.canvas.tabIndex = 0;
    this.canvas.setAttribute("role", "img");
    this.stage.appendChild(this.canvas);
    this.ctx = this.canvas.getContext("2d");
    this.view0 = copy(data.view);
    this.group = figure.getAttribute("data-group");
    if (this.group) (Viewer.groups[this.group] = Viewer.groups[this.group] || []).push(this);
    this.reset(true);
    this.controls();
    this.listen();
    this.show(id, options.label);
    figure.classList.add("mn-viewer-live");
  }
  Viewer.count = 0;
  Viewer.groups = {}; // viewers that turn together (the starts of one intermediate, side by side)

  // Hand this viewer's turn and zoom to the others of its group.
  Viewer.prototype.share = function () {
    var self = this;
    (Viewer.groups[this.group] || []).forEach(function (other) {
      if (other === self) return;
      other.view = copy(self.view);
      other.zoom = self.zoom;
      other.draw();
    });
  };

  Viewer.prototype.reset = function (quiet) {
    this.view = copy(this.view0);
    this.zoom = 1;
    if (!quiet) {
      this.draw();
      this.share();
    }
  };

  Viewer.prototype.controls = function () {
    var self = this, bar = document.createElement("div");
    bar.className = "mn-viewer-bar";
    var reset = document.createElement("button");
    reset.type = "button";
    reset.className = "mn-viewer-button";
    reset.textContent = this.compact ? "Reset" : "Reset view";
    reset.setAttribute("aria-label", "Reset the view");
    reset.addEventListener("click", function () { self.reset(); });
    bar.appendChild(reset);
    var hint = document.createElement("span");
    hint.className = "mn-viewer-hint";
    hint.id = "mn-viewer-hint-" + Viewer.count++;
    hint.textContent = "Drag to turn, pinch to zoom; click it first to zoom with the wheel or use the arrow keys, + and -.";
    this.canvas.setAttribute("aria-describedby", hint.id);
    if (!this.compact) {
      var cells = document.createElement("button");
      cells.type = "button";
      cells.className = "mn-viewer-button";
      cells.textContent = "Neighbouring cells";
      cells.setAttribute("aria-pressed", String(this.images));
      cells.title = "Show or hide the periodic images around the cell";
      cells.addEventListener("click", function () {
        self.images = !self.images;
        cells.setAttribute("aria-pressed", String(self.images));
        self.prepare();
        self.draw();
      });
      bar.appendChild(cells);
    } else {
      hint.hidden = true; // one hint above the group says it
    }
    bar.appendChild(hint);
    this.stage.parentNode.insertBefore(bar, this.stage.nextSibling);
  };

  Viewer.prototype.listen = function () {
    var self = this, canvas = this.canvas, pointers = {}, pinch = null;
    function count() { return Object.keys(pointers).length; }
    function spread() {
      var p = Object.keys(pointers).map(function (k) { return pointers[k]; });
      return p.length < 2 ? 0 : Math.hypot(p[0].x - p[1].x, p[0].y - p[1].y);
    }
    canvas.addEventListener("pointerdown", function (e) {
      if (e.button !== undefined && e.button > 0) return;
      canvas.setPointerCapture(e.pointerId);
      pointers[e.pointerId] = { x: e.clientX, y: e.clientY };
      pinch = count() === 2 ? spread() : null;
      canvas.classList.add("mn-dragging");
    });
    canvas.addEventListener("pointermove", function (e) {
      var last = pointers[e.pointerId];
      if (!last) return;
      var dx = e.clientX - last.x, dy = e.clientY - last.y;
      pointers[e.pointerId] = { x: e.clientX, y: e.clientY };
      if (count() === 1) self.rotate(dx * 0.01, dy * 0.01);
      else if (count() === 2 && pinch) {
        var now = spread();
        if (now > 0) self.zoomBy(now / pinch);
        pinch = now;
      }
    });
    function up(e) {
      delete pointers[e.pointerId];
      pinch = count() === 2 ? spread() : null;
      if (!count()) canvas.classList.remove("mn-dragging");
    }
    canvas.addEventListener("pointerup", up);
    canvas.addEventListener("pointercancel", up);
    canvas.addEventListener(
      "wheel",
      function (e) {
        // a pinch on a touchpad comes as a wheel event with ctrlKey; the wheel itself zooms only
        // a picture that has the focus, and scrolls the page otherwise
        if (!e.ctrlKey && document.activeElement !== canvas) return;
        e.preventDefault();
        var step = e.deltaMode === 1 ? e.deltaY * 16 : e.deltaY;
        self.zoomBy(Math.exp(-step * 0.0015));
      },
      { passive: false }
    );
    canvas.addEventListener("keydown", function (e) {
      var turn = Math.PI / 18, done = true;
      if (e.key === "ArrowLeft") self.rotate(-turn, 0);
      else if (e.key === "ArrowRight") self.rotate(turn, 0);
      else if (e.key === "ArrowUp") self.rotate(0, -turn);
      else if (e.key === "ArrowDown") self.rotate(0, turn);
      else if (e.key === "+" || e.key === "=") self.zoomBy(1.15);
      else if (e.key === "-" || e.key === "_") self.zoomBy(1 / 1.15);
      else if (e.key === "0" || e.key === "Home") self.reset();
      else done = false;
      if (done) e.preventDefault();
    });
    if (window.ResizeObserver) new ResizeObserver(function () { self.draw(); }).observe(this.stage);
    else window.addEventListener("resize", function () { self.draw(); });
    new MutationObserver(function () {
      self.colors = null;
      self.draw();
    }).observe(document.documentElement, { attributes: true, attributeFilter: ["data-theme", "class"] });
  };

  Viewer.prototype.rotate = function (around, over) {
    this.view = mul(mul(rotX(over), rotY(around)), this.view);
    this.draw();
    this.share();
  };

  Viewer.prototype.zoomBy = function (factor) {
    this.zoom = Math.max(0.4, Math.min(6, this.zoom * factor));
    this.draw();
    this.share();
  };

  // Show the reference slab ("ref") or a start; `label` says in words what is shown.
  Viewer.prototype.show = function (id, label) {
    this.id = id;
    this.base = atomsOf(this.data, id);
    if (!this.base) return false;
    this.label = label || this.figure.getAttribute("data-label") || "";
    this.canvas.setAttribute("aria-label", this.label);
    this.prepare();
    this.draw();
    return true;
  };

  // Atoms with or without the neighbouring cells; the centre and scale of the default view. It
  // frames the atoms within data.frame[0] Angstrom of the top of the slab and data.frame[1] of the
  // reactive sites' centre (data.focus) in the plane, centred on the sites (as conf.py's still).
  Viewer.prototype.prepare = function () {
    var atoms = this.images ? withImages(this.base, this.data, this.margin) : this.base.slice();
    var n = this.data.normal, focus = this.data.focus, frame = this.data.frame || [1e9, 1e9];
    function height(p) { return p[0] * n[0] + p[1] * n[1] + p[2] * n[2]; }
    function aside(p) { // distance from the focus in the plane of the surface
      var d = [p[0] - focus[0], p[1] - focus[1], p[2] - focus[2]], h = height(d);
      return Math.hypot(d[0] - h * n[0], d[1] - h * n[1], d[2] - h * n[2]);
    }
    var top = Math.max.apply(null, this.base.filter(function (a) { return !a.ads; }).map(function (a) { return height(a.p); }));
    var framed = atoms.map(function (a) { return height(a.p) >= top - frame[0] && (!focus || aside(a.p) <= frame[1]); });
    var low = 1e9, high = -1e9;
    atoms.forEach(function (a, i) {
      if (framed[i]) {
        low = Math.min(low, height(a.p));
        high = Math.max(high, height(a.p));
      }
    });
    var shift = focus ? height(focus) - (low + high) / 2 : 0;
    this.center = focus ? [focus[0] - shift * n[0], focus[1] - shift * n[1], focus[2] - shift * n[2]] : [0, 0, 0];
    var radius = this.data.radius, center = this.center, view0 = this.view0, ext = [0, 0], reach = 0;
    atoms.forEach(function (a, i) {
      var q = apply(view0, [a.p[0] - center[0], a.p[1] - center[1], a.p[2] - center[2]]);
      var r = radius[a.el] || 0.8;
      if (framed[i]) {
        ext[0] = Math.max(ext[0], Math.abs(q[0]) + r);
        ext[1] = Math.max(ext[1], Math.abs(q[1]) + r);
      }
      reach = Math.max(reach, Math.hypot(q[0], q[1], q[2]) + r);
    });
    this.atoms = atoms;
    this.extent = ext;
    this.reach = reach;
    this.cellBox = this.box();
  };

  // The edges of the cell, from the lowest to the highest atom along the normal.
  Viewer.prototype.box = function () {
    var ab = plane(this.data), a = ab[0], b = ab[1], n = this.data.normal;
    var heights = this.base.map(function (x) { return x.p[0] * n[0] + x.p[1] * n[1] + x.p[2] * n[2]; });
    var h0 = Math.min.apply(null, heights) - 0.6, h1 = Math.max.apply(null, heights) + 0.6;
    function at(u, v, h) {
      return [u * a[0] + v * b[0] + h * n[0], u * a[1] + v * b[1] + h * n[1], u * a[2] + v * b[2] + h * n[2]];
    }
    var corners = [[0, 0], [1, 0], [1, 1], [0, 1]], edges = [];
    for (var k = 0; k < 4; k++) {
      var c = corners[k], d = corners[(k + 1) % 4];
      edges.push([at(c[0], c[1], h0), at(d[0], d[1], h0)]);
      edges.push([at(c[0], c[1], h1), at(d[0], d[1], h1)]);
      edges.push([at(c[0], c[1], h0), at(c[0], c[1], h1)]);
    }
    return edges;
  };

  Viewer.prototype.draw = function () {
    var self = this;
    if (this.pending) return;
    this.pending = true;
    (window.requestAnimationFrame || setTimeout)(function () {
      self.pending = false;
      self.paint();
    });
  };

  Viewer.prototype.paint = function () {
    var canvas = this.canvas, stage = this.stage;
    var width = stage.clientWidth || 320;
    var height = Math.round(width * (parseFloat(this.figure.getAttribute("data-aspect")) || 1));
    var dpr = window.devicePixelRatio || 1;
    if (canvas.width !== Math.round(width * dpr) || canvas.height !== Math.round(height * dpr)) {
      canvas.width = Math.round(width * dpr);
      canvas.height = Math.round(height * dpr);
      canvas.style.width = width + "px";
      canvas.style.height = height + "px";
    }
    var ctx = this.ctx;
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, width, height);
    if (!this.atoms) return;
    var colors = this.colors || (this.colors = palette(this.figure));
    var scale = this.zoom * Math.min((width * 0.47) / this.extent[0], (height * 0.47) / this.extent[1]);
    var depth = (this.data.perspective || 6) * this.reach, cx = width / 2, cy = height / 2, view = this.view, center = this.center;
    function project(p) {
      var q = apply(view, [p[0] - center[0], p[1] - center[1], p[2] - center[2]]);
      var f = depth / (depth - q[2]);
      return { x: cx + q[0] * scale * f, y: cy - q[1] * scale * f, z: q[2], f: f };
    }
    // the cell, behind everything
    ctx.save();
    ctx.setLineDash([4, 4]);
    ctx.lineWidth = 1;
    ctx.strokeStyle = css(colors.fg2, 0.55);
    this.cellBox.forEach(function (edge) {
      var p = project(edge[0]), q = project(edge[1]);
      ctx.beginPath();
      ctx.moveTo(p.x, p.y);
      ctx.lineTo(q.x, q.y);
      ctx.stroke();
    });
    ctx.restore();

    var radius = this.data.radius, items = [];
    this.atoms.forEach(function (a) {
      var s = project(a.p);
      items.push({ kind: "atom", atom: a, s: s, z: s.z, r: (radius[a.el] || 0.8) * scale * s.f });
    });
    var byId = {};
    this.base.forEach(function (a) { byId[a.id] = a; });
    var markers = [];
    (this.data.sites || []).forEach(function (site) {
      var atom = byId[site.id]; // the site's own atom, or the one an adsorbate put on an open metal site
      var empty = !atom;
      var p = empty ? site.pos : atom.p;
      var s = project(p);
      var r = (empty ? radius.O || 0.6 : radius[atom.el] || 0.8) * scale * s.f;
      var marker = { kind: "site", site: site, s: s, z: s.z + 0.01, r: r, empty: empty };
      items.push(marker);
      markers.push(marker);
    });
    items.sort(function (p, q) { return p.z - q.z; });
    var zs = items.map(function (i) { return i.z; });
    var zmin = Math.min.apply(null, zs), zmax = Math.max.apply(null, zs), span = zmax - zmin || 1;
    items.forEach(function (item) {
      var fog = 0.35 * (1 - (item.z - zmin) / span);
      if (item.kind === "atom") sphere(ctx, item, colors, fog);
      else ring(ctx, item, colors);
    });
    markers.forEach(function (m) { tag(ctx, m, colors); });
  };

  function sphere(ctx, item, colors, fog) {
    var a = item.atom, s = item.s, r = Math.max(item.r, 1.2);
    var base = colors.element(a.el);
    var fade = a.image ? 0.62 : 0;
    base = mix(base, colors.bg, Math.min(0.85, fade + fog * (a.image ? 0.4 : 1)));
    var g = ctx.createRadialGradient(s.x - 0.35 * r, s.y - 0.38 * r, 0.08 * r, s.x, s.y, r);
    g.addColorStop(0, css(mix(base, [255, 255, 255], 0.55)));
    g.addColorStop(0.5, css(base));
    g.addColorStop(1, css(mix(base, [0, 0, 0], 0.42)));
    ctx.beginPath();
    ctx.arc(s.x, s.y, r, 0, 2 * Math.PI);
    ctx.fillStyle = g;
    ctx.fill();
    if (a.ads && !a.image) {
      ctx.lineWidth = 1.6;
      ctx.strokeStyle = css(colors.fg);
      ctx.stroke();
    }
  }

  function ring(ctx, item, colors) {
    var color = colors.site[item.site.kind] || colors.site.other;
    ctx.save();
    ctx.beginPath();
    ctx.arc(item.s.x, item.s.y, item.r + 4, 0, 2 * Math.PI);
    ctx.lineWidth = 2.4;
    ctx.strokeStyle = css(color);
    if (item.empty) ctx.setLineDash([3, 3]);
    ctx.stroke();
    ctx.restore();
  }

  function tag(ctx, item, colors) {
    var color = colors.site[item.site.kind] || colors.site.other;
    var x = item.s.x + item.r + 5, y = item.s.y - item.r - 3;
    ctx.save();
    ctx.font = "600 12px system-ui, -apple-system, 'Segoe UI', sans-serif";
    ctx.lineJoin = "round";
    ctx.lineWidth = 3.5;
    ctx.strokeStyle = css(colors.bg);
    ctx.strokeText(item.site.n, x, y);
    ctx.fillStyle = css(color);
    ctx.fillText(item.site.n, x, y);
    ctx.restore();
  }

  MN.Viewer = Viewer;

  // Every figure.mn-viewer[data-structure] of the page becomes a viewer.
  function init() {
    var data = MN.structures;
    if (!data) return;
    Array.prototype.forEach.call(document.querySelectorAll("figure.mn-viewer[data-structure]"), function (figure) {
      if (figure.mnViewer) return;
      figure.mnViewer = new Viewer(figure, data, figure.getAttribute("data-structure"));
    });
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
