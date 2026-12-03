// Runs inst/js/ouroboros-hook.js against a mock NGL stage and prints what
// the hook did as JSON. Used by test-hook.R (needs Node.js).
// Usage: node hook-mock.js <hook.js> <x.json> [rerender]
const fs = require("fs");
const [hookFile, xFile, mode] = process.argv.slice(2);
const x = JSON.parse(fs.readFileSync(xFile, "utf8"));
const calls = { setParameters: [], loadFile: [], reps: [], hidden: [], schemes: [], antialias: [],
                players: [], removed: 0, autoView: 0, align: [], order: [], errors: [],
                images: 0, shapes: [], gallery: null, focus: [], mouseAdd: [], mouseRemove: [],
                keyAdd: [], rotate: [], zRotate: [], turns: [], aligned: [], autoViewArgs: [],
                zoomMove: [], reprParams: [] };
const bindings = {}, keys = {}, domListeners = {};
const ident = () => ({ elements: [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1] });
function Quat() {}
Quat.prototype.clone = function() { return new Quat(); };
Quat.prototype.setFromAxisAngle = function(a, t) { this.axis = [a.x, a.y, a.z]; this.angle = t; return this; };
Quat.prototype.premultiply = function(q) { calls.turns.push({ axis: q.axis, angle: q.angle }); return this; };

function Vec(x, y, z) { this.x = x; this.y = y; this.z = z; }
Vec.prototype.clone = function() { return new Vec(this.x, this.y, this.z); };
Vec.prototype.set = function(x, y, z) { this.x = x; this.y = y; this.z = z; return this; };
function Box() { this.min = new Vec(-1, -1, -1); this.max = new Vec(1, 1, 1); }
Box.prototype.clone = function() { return new Box(); };
Box.prototype.union = function() { return this; };
Box.prototype.isEmpty = function() { return false; };
Box.prototype.expandByScalar = function() { return this; };
Box.prototype.getCenter = function(v) { return v.set(0, 0, 0); };
function Comp(name) { this.name = name; this.reprList = []; }
Comp.prototype.getBox = function() { return new Box(); };
Comp.prototype.addRepresentation = function(type, p) {
  const r = { type: type, param: p, setVisibility: (v) => calls.hidden.push({ comp: this.name, visible: v }),
              getParameters: () => p,
              // a two-sided transparent surface nests its meshes one group deeper
              repr: { bufferList: [{ group: { children: [{ children: [{ renderOrder: 2, material: {} }] }] } }] },
              setParameters: (q) => calls.reprParams.push({ comp: this.name, param: q }) };
  this.reprList.push(r);
  const q = Object.assign({}, p);
  if (q.colorVolume) q.colorVolume = q.colorVolume.name;
  calls.reps.push({ comp: this.name, type: type, param: q });
  return r;
};
Comp.prototype.setVisibility = function(v) { calls.hidden.push({ comp: this.name, visible: v }); };
Comp.prototype.autoView = function(sele, d) { calls.focus.push({ comp: this.name, sele: sele }); };
Comp.prototype.addTrajectory = function() { return { trajectory: { frameCount: 3, name: this.name } }; };

global.Blob = class { constructor(parts) { this.text = parts.join(""); } };
const stage = {
  compList: [],
  setParameters: (p) => calls.setParameters.push(p),
  loadFile: (blob, opts) => {
    calls.order.push("load");
    calls.loadFile.push({ ext: opts.ext, asTrajectory: !!opts.asTrajectory, name: opts.name,
                          bytes: blob.text.length, head: blob.text.slice(0, 20) });
    const c = new Comp(opts.name);
    if (opts.ext === "cube") c.volume = { name: opts.name }; else c.structure = {};
    return new Promise((res) => setTimeout(() => { stage.compList.push(c); res(c); }, 5));
  },
  addComponentFromObject: (obj) => {
    calls.order.push("shape");
    calls.shapes.push(obj.summary());
    const c = new Comp(obj.name); c.shape = obj; stage.compList.push(c); return c;
  },
  removeComponent: (c) => {
    calls.removed++;
    const k = stage.compList.indexOf(c);
    if (k >= 0) stage.compList.splice(k, 1);
  },
  autoView: (d) => { calls.autoView++; calls.autoViewArgs.push(d === undefined ? null : d);
                      calls.order.push("autoView"); },
  viewerControls: { align: (m) => { calls.align.push(m); calls.order.push("align"); },
                    changed: () => {} },
  mouseControls: { add: (k, f) => { calls.mouseAdd.push(k); bindings[k] = f; },
                   remove: (k) => { calls.mouseRemove.push(k); } },
  keyControls: { add: (k, f) => { calls.keyAdd.push(k); keys[k] = f; }, remove: () => {} },
  trackballControls: { rotateSpeed: 2, rotate: (a, b) => calls.rotate.push([a, b]),
                       zRotate: (a, b) => calls.zRotate.push([a, b]) },
  animationControls: { zoomMove: (c, z, d) => { calls.zoomMove.push({ center: [c.x, c.y, c.z], zoom: z });
                                                stage.viewer.cameraDistance = Math.abs(z);
                                                calls.order.push("zoomMove"); } },
  handleResize: () => { calls.resized = (calls.resized || 0) + 1; },
  getZoomForBox: (box) => -10,
  viewer: { camera: { matrixWorld: ident() }, width: 800, height: 450,
            perspectiveCamera: { fov: 40 },
            rotationGroup: { matrix: ident(), quaternion: new Quat(), updateMatrix: () => {} },
            renderer: { domElement: { addEventListener: (t, f) => { domListeners[t] = f; } } } },
  makeImage: (p) => { calls.images++; calls.order.push("image");
                      calls.antialias.push(!!(p && p.antialias));
                      return Promise.resolve({ blob: calls.images }); }
};

// Minimal DOM for the gallery
function Elem(tag) { this.tag = tag; this.children = []; this.style = {}; this.innerHTML = "";
                     this.textContent = ""; this.listeners = {}; }
Elem.prototype.appendChild = function(c) { this.children.push(c); return c; };
// as in the DOM, setting innerHTML replaces the children
Object.defineProperty(Elem.prototype, "innerHTML", {
  get: function() { return this._html; },
  set: function(v) { this._html = v; this.children = []; }
});
Elem.prototype.addEventListener = function(t, f) { this.listeners[t] = f; };
const containers = {};
global.document = {
  createElement: (t) => new Elem(t),
  getElementById: (id) => { if (!containers[id]) containers[id] = new Elem("div"); return containers[id]; }
};
global.URL = { createObjectURL: (b) => "blob:" + b.blob };
global.NGL = {
  ColormakerRegistry: {
    addScheme: (fn, label) => {
      const s = new fn();
      calls.schemes.push({ label: label, colors: [0, 1, 2, 3].map((i) => s.atomColor({ index: i })) });
      return label;
    },
    removeScheme: () => {}
  },
  Shape: function(name) {
    const n = { cylinder: 0, arrow: 0, sphere: 0, text: [] , first: null };
    this.name = name;
    const rec = (k) => (p1, p2, col, r) => { n[k]++; if (!n.first) n.first = { kind: k, p1: p1, p2: p2, color: col, radius: r }; };
    this.addCylinder = rec("cylinder"); this.addArrow = rec("arrow");
    this.addSphere = (p, col, r) => { n.sphere++; };
    n.cone = 0; this.addCone = (p1, p2, col, r) => { n.cone++; if (!n.firstCone) n.firstCone = { p1: p1, p2: p2, radius: r }; };
    this.addText = (p, col, size, text) => { n.text.push(text); };
    this.summary = () => Object.assign({ name: name }, n);
  },
  TrajectoryPlayer: function(traj, p) {
    this.play = () => calls.players.push({ traj: traj.name, params: p });
    this.pause = () => {};
  }
};
console.error = (m) => calls.errors.push(String(m));

const structures = [].concat(x.structures || []).map((s, i) => {
  const c = new Comp("structure " + (i + 1)); c.structure = {}; return c;
});
let loaded = null;
setTimeout(() => { loaded = structures; }, 120);
const widget = { getStage: () => stage, getStructure: () => loaded };
const el = new Elem("div");
const hook = eval("(" + fs.readFileSync(hookFile, "utf8") + ")");
hook.call(widget, el, x);
if (mode === "controls") {
  // a horizontal drag (axis kept while the button is down), a new drag
  // that starts vertically, an in-plane drag, a locked in-plane drag, reset
  setTimeout(() => {
    const L = bindings["drag-alt-left"];
    if (L) { L(stage, 10, 1); L(stage, 0, 5); domListeners.pointerdown(); L(stage, 1, 10); }
    if (bindings["drag-right"]) bindings["drag-right"](stage, 3, 4);
    if (bindings["drag-alt-right"]) bindings["drag-alt-right"](stage, 3, 4);
    calls.align = [];
    if (keys.r) keys.r(stage);
    if (keys["0"]) keys["0"](stage);
  }, 400);
}
if (mode === "reset") {
  // the reset key after a gallery has shown its picture
  setTimeout(() => {
    calls.align = []; calls.focus = []; calls.autoViewArgs = [];
    if (keys.r) keys.r(stage);
  }, 700);
}
if (mode === "resize" || mode === "resize-zoomed") {
  // the viewer becomes narrower after the fit (a frame settling); with
  // "resize-zoomed" the user has zoomed by hand before
  setTimeout(() => {
    calls.zoomMoveBefore = calls.zoomMove.length;
    if (mode === "resize-zoomed") stage.viewer.cameraDistance *= 1.5;
    stage.viewer.width = 600;
    stage.handleResize();
  }, 700);
}
if (mode === "rerender") {
  // A second render starts before the structures of the first have loaded
  calls.reps = []; calls.loadFile = [];
  setTimeout(() => hook.call(widget, el, x), 20);
}
setTimeout(() => {
  const ids = Object.keys(containers);
  if (ids.length) {
    const box = containers[ids[0]];
    const grid = box.children[1];
    calls.gallery = {
      container: ids[0], status: box.children[0].innerHTML || box.children[0].textContent,
      ncolCss: grid.style.gridTemplateColumns,
      cells: grid.children.map((c) => ({ title: c.children[0].innerHTML, src: c.children[1].src,
                                         caption: c.children[2].innerHTML, outline: c.style.outline }))
    };
  }
  if (el.__ouroborosToggleBar) {
    const bar = el.__ouroborosToggleBar;
    calls.buttons = bar.children.map((b) => b.textContent);
    calls.buttonsShown = bar.children.filter((b) => b.style.display !== "none").map((b) => b.textContent);
    if (mode === "scale" && bar.children.length) {
      calls.reprParams = [];
      bar.children[bar.children.length - 1].listeners.click();
      calls.buttonsAfter = bar.children.map((b) => b.textContent);
    }
    if (mode === "toggle" && bar.children[0]) {
      calls.hidden = [];
      bar.children[0].listeners.click();
      calls.buttonsAfter = bar.children.map((b) => b.textContent);
    }
  }
  calls.label = el.__ouroborosLabel ? { html: el.__ouroborosLabel.innerHTML,
                                        display: el.__ouroborosLabel.style.display } : null;
  calls.elStyle = { height: el.style.height || null, aspectRatio: el.style.aspectRatio || null };
  calls.renderOrders = stage.compList.map((c) => ({ comp: c.name,
    orders: c.reprList.map((r) => r.repr ? r.repr.bufferList[0].group.children[0].children[0].renderOrder : null),
    colorWrite: c.reprList.map((r) => r.repr ? r.repr.bufferList[0].group.children[0].children[0].material.colorWrite !== false : null) }));
  process.stdout.write(JSON.stringify(calls));
}, 800);
