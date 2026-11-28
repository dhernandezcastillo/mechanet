/* The network explorer of Science > The network, written for these pages.
 *
 * Data: window.MN.network (mn-network.js, written by conf.py from data/ruo2_snapshot.json): every
 * intermediate with its label, whether it is computed and its starts, and every cycle with its
 * steps. The drawing (an SVG laid out at build time) and the two lists are in the page; without
 * JavaScript the page keeps the still drawing. Picking a cycle lights it up; clicking an
 * intermediate shows what it is, the cycles through it and, for a computed one, its starting
 * structures in the 3D viewer of mn-viewer.js. The choice is kept in the address (#cycle=...&node=...).
 */
(function () {
  "use strict";
  var MN = (window.MN = window.MN || {});
  var SVG = "http://www.w3.org/2000/svg";

  function el(tag, attrs, text) {
    var node = document.createElement(tag);
    Object.keys(attrs || {}).forEach(function (k) { node.setAttribute(k, attrs[k]); });
    if (text !== undefined) node.textContent = text;
    return node;
  }
  function svgEl(tag, attrs) {
    var node = document.createElementNS(SVG, tag);
    Object.keys(attrs || {}).forEach(function (k) { node.setAttribute(k, attrs[k]); });
    return node;
  }
  function clear(node) {
    while (node.firstChild) node.removeChild(node.firstChild);
  }
  // the point `distance` from p in the direction of q (as _toward in conf.py)
  function toward(p, q, distance) {
    var dx = q.x - p.x, dy = q.y - p.y, len = Math.hypot(dx, dy) || 1;
    return { x: p.x + (dx / len) * distance, y: p.y + (dy / len) * distance };
  }

  function Explorer(root, data) {
    this.root = root;
    this.data = data;
    this.svg = root.querySelector("svg.mn-net");
    this.ring = this.svg.querySelector(".mn-net-ring");
    this.labels = this.svg.querySelector(".mn-net-labels");
    this.what = (this.svg.getAttribute("aria-label") || "").split(" Highlighted:")[0]; // the network, in words
    this.cycleSelect = root.querySelector(".mn-ex-cycle");
    this.nodeSelect = root.querySelector(".mn-ex-node");
    this.cycleInfo = root.querySelector(".mn-ex-cycle-info");
    this.nodeInfo = root.querySelector(".mn-ex-node-info");
    this.cycles = {};
    var self = this;
    data.cycles.forEach(function (c) { self.cycles[c.id] = c; });
    this.through = {};
    data.cycles.forEach(function (c) {
      c.nodes.forEach(function (n) {
        var list = (self.through[n] = self.through[n] || []);
        if (list.indexOf(c.id) < 0) list.push(c.id);
      });
    });
    this.dots = {};
    Array.prototype.forEach.call(this.svg.querySelectorAll(".mn-node[data-id]"), function (dot) {
      self.dots[dot.getAttribute("data-id")] = dot;
    });
    this.listen();
    var wanted = this.fromAddress();
    this.select(wanted.cycle || root.getAttribute("data-cycle") || "", wanted.node || root.getAttribute("data-node") || "", true);
    root.classList.add("mn-js");
  }

  Explorer.prototype.listen = function () {
    var self = this;
    this.cycleSelect.addEventListener("change", function () { self.select(self.cycleSelect.value, self.node); });
    this.nodeSelect.addEventListener("change", function () { self.select(self.cycle, self.nodeSelect.value); });
    this.svg.addEventListener("click", function (e) {
      var target = e.target.closest ? e.target.closest("[data-id]") : null;
      if (target) self.select(self.cycle, target.getAttribute("data-id"));
    });
    this.root.addEventListener("click", function (e) {
      var button = e.target.closest ? e.target.closest("button[data-cycle], button[data-node]") : null;
      if (!button || !self.root.contains(button)) return;
      if (button.hasAttribute("data-cycle")) self.select(button.getAttribute("data-cycle"), self.node);
      else self.select(self.cycle, button.getAttribute("data-node"));
    });
    window.addEventListener("hashchange", function () {
      var wanted = self.fromAddress();
      if (wanted.cycle || wanted.node) self.select(wanted.cycle || self.cycle, wanted.node || self.node, true);
    });
  };

  function has(object, key) {
    return Object.prototype.hasOwnProperty.call(object, key);
  }

  Explorer.prototype.fromAddress = function () {
    var out = {};
    (location.hash || "").replace(/^#/, "").split("&").forEach(function (part) {
      var kv = part.split("=");
      if ((kv[0] === "cycle" || kv[0] === "node") && kv[1]) {
        try {
          out[kv[0]] = decodeURIComponent(kv[1]);
        } catch (e) {
          // a broken address opens the defaults
        }
      }
    });
    if (out.cycle && !has(this.cycles, out.cycle)) delete out.cycle;
    if (out.node && !has(this.data.nodes, out.node)) delete out.node;
    return out;
  };

  Explorer.prototype.select = function (cycle, node, quiet) {
    this.cycle = has(this.cycles, cycle) ? cycle : "";
    this.node = has(this.data.nodes, node) ? node : "";
    this.cycleSelect.value = this.cycle;
    this.nodeSelect.value = this.node;
    this.drawCycle();
    this.drawNode();
    this.showCycle();
    this.showNode();
    if (!quiet && window.history && history.replaceState) {
      var parts = [];
      if (this.cycle) parts.push("cycle=" + encodeURIComponent(this.cycle));
      if (this.node) parts.push("node=" + encodeURIComponent(this.node));
      try {
        history.replaceState(null, "", location.href.split("#")[0] + (parts.length ? "#" + parts.join("&") : ""));
      } catch (e) {
        // some browsers refuse to change the address of a page opened from disk: keep it as it is
      }
    }
  };

  // ---------------------------------------------------------------- the drawing
  Explorer.prototype.center = function (id) {
    var dot = this.dots[id];
    return { x: +dot.getAttribute("cx"), y: +dot.getAttribute("cy"), r: +dot.getAttribute("r") };
  };

  Explorer.prototype.drawCycle = function () {
    var self = this, cycle = this.cycles[this.cycle];
    clear(this.ring);
    clear(this.labels);
    this.svg.classList.toggle("mn-net-dim", !!cycle);
    this.svg.setAttribute("aria-label", this.what + (cycle ? " Highlighted: the cycle " + cycle.id + ", " +
      cycle.nodes.map(function (id) { return self.data.nodes[id].label; }).join(" → ") : ""));
    Object.keys(this.dots).forEach(function (id) { self.dots[id].classList.remove("mn-node-on"); });
    if (!cycle) return;
    var nodes = cycle.nodes, n = nodes.length;
    var colw = +this.svg.getAttribute("data-colw") || 0, floor = +this.svg.getAttribute("data-floor") || Infinity;
    nodes.forEach(function (id, i) {
      var a = self.center(id), b = self.center(nodes[(i + 1) % n]);
      // the curve of the step as conf.py draws it (_curve): within one column it bends to the right,
      // across two or more columns it bends down, between neighbouring columns it is straight
      var span = colw ? Math.round(Math.abs(b.x - a.x) / colw) : 0, c = null;
      if (span === 0) c = { x: a.x + 16 + 0.3 * Math.abs(b.y - a.y), y: (a.y + b.y) / 2 };
      else if (span >= 2) c = { x: (a.x + b.x) / 2, y: Math.min((a.y + b.y) / 2 + 0.2 * Math.abs(b.x - a.x), floor) };
      var s = toward(a, c || b, a.r + 2), e = toward(b, c || a, b.r + 5);
      var path = svgEl("path", {
        class: cycle.chemical.indexOf(i) >= 0 ? "mn-ring-step mn-ring-chemical" : "mn-ring-step",
        d: "M" + s.x.toFixed(1) + " " + s.y.toFixed(1) +
          (c ? " Q" + c.x.toFixed(1) + " " + c.y.toFixed(1) + " " : " L") + e.x.toFixed(1) + " " + e.y.toFixed(1),
        "marker-end": "url(#mn-net-arrow)",
      });
      self.ring.appendChild(path);
      self.dots[id].classList.add("mn-node-on");
    });
    // labels, pushed away from the middle of the cycle
    var mx = 0, my = 0;
    nodes.forEach(function (id) { var c = self.center(id); mx += c.x / n; my += c.y / n; });
    var done = {};
    nodes.forEach(function (id) {
      if (done[id]) return;
      done[id] = true;
      var c = self.center(id), dx = c.x - mx, dy = c.y - my, len = Math.hypot(dx, dy);
      if (len < 1) { dx = 0; dy = -1; len = 1; }
      var x = c.x + (dx / len) * (c.r + 7), y = c.y + (dy / len) * (c.r + 7) + 4;
      var text = svgEl("text", {
        class: "mn-net-label",
        x: x.toFixed(1),
        y: y.toFixed(1),
        "text-anchor": dx > len * 0.35 ? "start" : dx < -len * 0.35 ? "end" : "middle",
      });
      text.textContent = self.data.nodes[id].label;
      self.labels.appendChild(text);
    });
  };

  Explorer.prototype.drawNode = function () {
    var self = this;
    Object.keys(this.dots).forEach(function (id) { self.dots[id].classList.toggle("mn-node-picked", id === self.node); });
    Array.prototype.forEach.call(this.svg.querySelectorAll(".mn-edge"), function (line) {
      var near = self.node && (line.getAttribute("data-a") === self.node || line.getAttribute("data-b") === self.node);
      line.classList.toggle("mn-edge-near", !!near);
    });
  };

  // ---------------------------------------------------------------- the panel
  function cycleButton(id, text) {
    return el("button", { type: "button", class: "mn-ex-chip", "data-cycle": id }, text || id);
  }
  function nodeButton(id, text) {
    return el("button", { type: "button", class: "mn-ex-chip", "data-node": id }, text);
  }

  Explorer.prototype.showCycle = function () {
    var box = this.cycleInfo, cycle = this.cycles[this.cycle], data = this.data;
    clear(box);
    if (!cycle) {
      box.appendChild(el("p", { class: "mn-ex-hint" }, "Pick a cycle in the list to light it up in the drawing."));
      return;
    }
    var family = data.families[cycle.family] || { title: cycle.family };
    box.appendChild(el("p", { class: "mn-ex-kicker" }, "Cycle"));
    box.appendChild(el("h3", { class: "mn-ex-title" }, cycle.title + (cycle.variant ? " (" + cycle.variant + ")" : "")));
    var meta = el("p", { class: "mn-ex-meta" });
    meta.appendChild(el("code", {}, cycle.id));
    meta.appendChild(document.createTextNode(" · family "));
    if (family.page) meta.appendChild(el("a", { href: family.page }, family.title));
    else meta.appendChild(document.createTextNode(family.title));
    box.appendChild(meta);
    if (cycle.sites.length) {
      var sites = el("ul", { class: "mn-ex-sites" });
      cycle.sites.forEach(function (s) { sites.appendChild(el("li", {}, data.sites[s] || s)); });
      box.appendChild(sites);
    }
    var steps = el("ol", { class: "mn-ex-steps" });
    cycle.steps.forEach(function (equation, i) {
      var li = el("li", {}, equation);
      li.appendChild(el("span", { class: "mn-ex-kind" }, cycle.chemical.indexOf(i) >= 0 ? "chemical" : "electrochemical"));
      steps.appendChild(li);
    });
    box.appendChild(steps);
    var same = cycle.equivalent || [];
    var sym = el("p", { class: "mn-ex-meta" });
    if (cycle.unique) {
      sym.appendChild(document.createTextNode(
        same.length ? "Unique by symmetry. The same cycle on sites that a lattice translation relates: " : "Unique by symmetry."
      ));
      same.forEach(function (id, k) {
        if (k) sym.appendChild(document.createTextNode(" "));
        sym.appendChild(cycleButton(id));
      });
    } else {
      sym.appendChild(document.createTextNode("A symmetry image of "));
      same.slice(0, 1).forEach(function (id) { sym.appendChild(cycleButton(id)); });
      sym.appendChild(document.createTextNode(": the same calculations on sites that a lattice translation relates."));
    }
    box.appendChild(sym);
  };

  Explorer.prototype.showNode = function () {
    var box = this.nodeInfo, id = this.node, data = this.data, self = this;
    clear(box);
    if (!id) {
      box.appendChild(el("p", { class: "mn-ex-hint" }, "Click an intermediate (a dot) or pick one in the list to see what it is and its starting structures."));
      if (this.viewerFigure) this.viewerFigure.hidden = true;
      return;
    }
    var node = data.nodes[id];
    box.appendChild(el("p", { class: "mn-ex-kicker" }, "Intermediate"));
    box.appendChild(el("h3", { class: "mn-ex-title mn-ex-label" }, node.label));
    var meta = el("p", { class: "mn-ex-meta" });
    meta.appendChild(el("code", {}, id));
    if (node.computed) {
      var n = node.starts.length;
      meta.appendChild(document.createTextNode(
        " · computed" + (id === "ref" ? ": the slab as you gave it" : "") +
          (id === "ref" ? "" : ", from " + n + " starting structure" + (n === 1 ? "" : "s"))
      ));
    } else {
      meta.appendChild(document.createTextNode(" · a symmetry image of "));
      meta.appendChild(nodeButton(node.by, data.nodes[node.by].label));
      meta.appendChild(document.createTextNode(": the same calculation moved by a lattice translation, so it is not computed again."));
    }
    box.appendChild(meta);
    var cycles = (this.through[id] || []).slice().sort(function (a, b) {
      var ca = self.cycles[a], cb = self.cycles[b];
      return (cb.unique - ca.unique) || (a < b ? -1 : 1);
    });
    var list = el("p", { class: "mn-ex-meta mn-ex-through" });
    list.appendChild(document.createTextNode(cycles.length === 1 ? "In 1 cycle: " : "In " + cycles.length + " cycles: "));
    var shown = 8;
    cycles.slice(0, shown).forEach(function (c) { list.appendChild(cycleButton(c)); });
    if (cycles.length > shown) list.appendChild(document.createTextNode(" and " + (cycles.length - shown) + " more in the list of cycles."));
    box.appendChild(list);
    this.showStarts(node);
  };

  // The starting structures of a computed intermediate, in the 3D viewer.
  Explorer.prototype.showStarts = function (node) {
    var box = this.nodeInfo, self = this, structures = MN.structures;
    if (!node.computed || !structures || !MN.Viewer) {
      if (this.viewerFigure) this.viewerFigure.hidden = true;
      return;
    }
    var starts = node.starts.filter(function (s) { return s === "ref" || structures.starts[s]; });
    if (!starts.length) return;
    if (!this.viewerFigure) {
      this.viewerFigure = el("figure", { class: "mn-viewer mn-viewer-panel", "data-aspect": "1" });
      this.viewerFigure.appendChild(el("div", { class: "mn-viewer-stage" }));
      this.viewerCaption = el("figcaption", { class: "mn-viewer-caption" });
      this.viewerFigure.appendChild(this.viewerCaption);
    }
    var pick = el("div", { class: "mn-ex-starts", role: "group", "aria-label": "Starting structures" });
    if (starts.length > 1 || starts[0] !== "ref") {
      starts.forEach(function (s, k) {
        var info = structures.starts[s] || {};
        var b = el("button", { type: "button", class: "mn-ex-chip", "aria-pressed": "false", "data-start": s }, "Start " + (k + 1) + (info.kind ? ": " + info.kind : ""));
        b.addEventListener("click", function () { self.showStart(node, starts, k); });
        pick.appendChild(b);
      });
      box.appendChild(pick);
    }
    box.appendChild(this.viewerFigure);
    this.viewerFigure.hidden = false;
    this.pick = pick;
    this.showStart(node, starts, 0);
  };

  Explorer.prototype.showStart = function (node, starts, k) {
    var s = starts[k], info = MN.structures.starts[s] || {};
    var what = s === "ref" ? "The reference slab" : "Start " + (k + 1) + " of " + starts.length + (info.kind ? " (" + info.kind + ")" : "");
    var label = (s === "ref" ? "The reference slab of RuO2(110), the native surface" : what + " of " + node.label + " on RuO2(110)") +
      ", as MechaNet writes it: faded atoms belong to the neighbouring cells, the adsorbate is outlined, rings mark the reactive sites";
    if (!this.viewer) this.viewer = new MN.Viewer(this.viewerFigure, MN.structures, s, { label: label });
    else this.viewer.show(s, label);
    this.viewerCaption.textContent = what + ", " + (s === "ref" ? "state " : "") + s + ".";
    Array.prototype.forEach.call(this.pick.querySelectorAll("button"), function (b, i) {
      b.setAttribute("aria-pressed", String(i === k));
    });
  };

  function init() {
    var root = document.querySelector(".mn-explorer");
    if (!root || !MN.network || root.mnExplorer) return;
    root.mnExplorer = new Explorer(root, MN.network);
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
