// Ouroboros render hook for NGLVieweR widgets (added with htmlwidgets::onRender).
//
// x.ouroboros.actions lists actions written by the R functions:
//   "volume"     addCube(), addOrbital(), addDensity(): a cube file with
//                surface representations
//   "mep"        addMep(): a density surface coloured by a potential cube
//   "atomColors" addAtomValues(): per-atom colours and labels
//   "trajectory" addTrajectory(), addNormalMode(): a multi-model PDB played
//                as a trajectory
//   "structure"  addStructure(): a further structure with representations
//   "focus"      addBindingSite(): zoom to a selection of the first structure
//   "toggle"     addVisibilityToggle(): a Show/Hide button over the viewer
//   "signcolors" addSignToggle(): a button that swaps the colours of the
//                positive and negative surfaces of named components
//   "style"      addStyleToggle(): a button that switches the drawing style
//                (e.g. ball+stick / spacefill); the zoom follows it
//   "bondorder"  addBondOrderToggle(): a button that shows or hides the
//                double and triple bonds (multipleBond)
//   "colorscale" addColorScaleToggle(): a button that switches the colour
//                scale of the MEP surfaces
// x.ouroboros.controls (setControls()): mouse and key bindings, see below.
//   "gallery"    galleries (NGLVieweR_gallery(), grids of orbitals): every
//                item is loaded in turn into this one viewer and saved as a
//                picture with stage.makeImage(); the pictures fill a grid in
//                the element a.container, and clicking one loads that item
//                for interactive viewing. An item holds components (internal
//                galleries) or the structures and actions of a whole viewer
//                (NGLVieweR_gallery()), which are run with the handlers
//                here. One viewer means one WebGL context: browsers allow
//                only about 16 per page, and NGL needs up to 3 per stage, so
//                a grid of separate viewers fails.
// x.ouroboros.view sets the view once all actions have finished: basis (a
// column-major 4 x 4 matrix whose columns are the molecule's principal axes,
// from NGLVieweR_mole(orient = TRUE)) turns the longest axis horizontal and
// the shortest towards the viewer; autoView re-fits the zoom, because
// NGLVieweR fits it to its own structures before the volumes are loaded.
// Volumes are loaded here, not as NGLVieweR structures, because NGLVieweR's
// Shiny code expects every structure to hold atoms. NGLVieweR loads its
// structures asynchronously, so the actions run once widget.getStructure()
// holds all of them. NGLVieweR removes all components when it renders again
// (Shiny); the hook then runs again, and a token stops older runs.
function(el, x) {
  var widget = this;
  var stage = widget.getStage();
  var cfg = x.ouroboros || {};
  var actions = [].concat(cfg.actions || []);
  var token = (el.__ouroborosToken || 0) + 1;
  el.__ouroborosToken = token;
  var current = function() { return el.__ouroborosToken === token; };
  var log = function(msg) { console.error("Ouroboros: " + msg); };

  (el.__ouroborosPlayers || []).forEach(function(p) { p.pause(); });
  el.__ouroborosPlayers = [];
  (el.__ouroborosSchemes || []).forEach(function(id) {
    NGL.ColormakerRegistry.removeScheme(id);
  });
  el.__ouroborosSchemes = [];

  // NGL's default clipDist (10 Angstrom) cuts away the front of small
  // molecules when zoomed in. Use cfg.clipDist (0) unless stageParameters()
  // sets clipDist.
  var sp = x.stageParameters;
  var userClip = sp && !Array.isArray(sp) && sp.clipDist !== undefined;
  if (!userClip && cfg.clipDist !== null && cfg.clipDist !== undefined) {
    stage.setParameters({ clipDist: cfg.clipDist });
  }

  // Mouse and key controls (setControls() in R; on by default):
  //   drag-right         rotation in the screen plane (NGL: translation)
  //   drag-<lock>-left   rotation locked to one axis, chosen when the drag
  //                      starts: mostly horizontal -> about the vertical axis,
  //                      mostly vertical -> about the horizontal axis
  //   drag-<lock>-right  in-plane rotation locked to an axis
  //   <reset key>        back to the starting orientation and zoom
  // With axes = "molecule" the lock uses the molecule's axes (the principal
  // axes of NGLVieweR_mole(), else x, y, z) nearest to the screen axis;
  // with "screen" the screen axes.
  var ctl = cfg.controls || {};
  el.__ouroborosBasis = (cfg.view || {}).basis || null;
  if (ctl.enabled !== false && stage.mouseControls && stage.keyControls) {
    var mc = stage.mouseControls;
    var lock = ctl.axisLock === undefined ? "alt" : ctl.axisLock;
    var frame = ctl.axes || "molecule";
    var speed = function() { return (stage.trackballControls.rotateSpeed || 2) * 0.01; };
    var col = function(m, k) { var e = m.elements; return [e[4 * k], e[4 * k + 1], e[4 * k + 2]]; };
    var dot = function(a, b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; };
    var unit = function(a) { var n = Math.sqrt(dot(a, a)) || 1; return [a[0] / n, a[1] / n, a[2] / n]; };
    // screen axes in world coordinates, as NGL's trackball uses them
    var screenAxis = function(k) {
      var c = col(stage.viewer.camera.matrixWorld, k);
      return k === 1 ? unit(c) : unit([-c[0], -c[1], -c[2]]);
    };
    // the molecule axis (in world coordinates, sign towards w) nearest to w
    var moleculeAxis = function(w) {
      var b = el.__ouroborosBasis;
      var axes = b ? [[b[0], b[1], b[2]], [b[4], b[5], b[6]], [b[8], b[9], b[10]]] :
        [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
      var r = stage.viewer.rotationGroup.matrix.elements;
      var best = null, bd = -1;
      axes.forEach(function(a) {
        var v = unit([r[0] * a[0] + r[4] * a[1] + r[8] * a[2], r[1] * a[0] + r[5] * a[1] + r[9] * a[2],
                      r[2] * a[0] + r[6] * a[1] + r[10] * a[2]]);
        var d = dot(v, w);
        if (Math.abs(d) > bd) { bd = Math.abs(d); best = d < 0 ? [-v[0], -v[1], -v[2]] : v; }
      });
      return best;
    };
    var turn = function(axis, angle) {     // rotation about a world axis
      var rg = stage.viewer.rotationGroup;
      var q = rg.quaternion.clone().setFromAxisAngle({ x: axis[0], y: axis[1], z: axis[2] }, angle);
      rg.quaternion.premultiply(q);
      rg.updateMatrix();
      stage.viewerControls.changed();
    };
    var state = el.__ouroborosLock || (el.__ouroborosLock = { axis: null });
    var dom = stage.viewer.renderer.domElement;
    if (!dom.__ouroborosDown) {
      var reset = function() { state.axis = null; };
      dom.addEventListener("pointerdown", reset);
      dom.addEventListener("mousedown", reset);
      dom.__ouroborosDown = true;
    }
    if (ctl.planeRotation !== false) {
      mc.remove("drag-right");
      mc.add("drag-right", function(s, dx, dy) { s.trackballControls.zRotate(dx, dy); });
    }
    if (lock) {
      mc.remove("drag-" + lock + "-left");
      mc.add("drag-" + lock + "-left", function(s, dx, dy) {
        if (!state.axis) {
          if (Math.abs(dx) + Math.abs(dy) < 1) return;
          state.axis = Math.abs(dx) >= Math.abs(dy) ? "y" : "x";
        }
        if (frame === "screen") {
          if (state.axis === "y") s.trackballControls.rotate(dx, 0);
          else s.trackballControls.rotate(0, dy);
          return;
        }
        if (state.axis === "y") turn(moleculeAxis(screenAxis(1)), -speed() * dx);
        else turn(moleculeAxis(screenAxis(0)), speed() * dy);
      });
      mc.remove("drag-" + lock + "-right");
      mc.add("drag-" + lock + "-right", function(s, dx, dy) {
        var angle = speed() * ((-dx + dy) / -2);
        if (frame === "screen") turn([0, 0, 1], angle);
        else turn(moleculeAxis([0, 0, 1]), angle);
      });
    }
    var key = ctl.resetKey === undefined ? "r" : ctl.resetKey;
    if (key) {
      stage.keyControls.remove(key);
      stage.keyControls.add(key, function(s) {
        var b = el.__ouroborosBasis;
        s.viewerControls.align(b ? [].concat(b) : [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1]);
        // a gallery picture is reset to its own zoom (focus, fit or autoView),
        // as when it was shown, not to the zoom of the widget's structures
        if (el.__ouroborosReset) el.__ouroborosReset(300); else fitView(300);
      });
    }
  }

  // Fit the view: NGL's autoView, then the zoom refitted to the molecules'
  // bounding box plus a margin (cfg.view.margin, default 2.5 A), so that a
  // volume's box (a cube is larger than the molecule) cannot shrink the picture
  function fitView(duration) {
    stage.autoView(duration);
    // Exact fit computed in R (NGLVieweR_mole): the atoms and the visible
    // isosurfaces projected on the screen axes of the starting orientation
    // (half extents in Angstrom) fill the fraction `fill` of the viewer
    var fit = el.__ouroborosFit || (cfg.view || {}).fit;
    if (fit && fit.half && fit.center && stage.animationControls) {
      try {
        var v = stage.viewer, h = [].concat(fit.half), c = [].concat(fit.center);
        var aspect = v.width / v.height;
        var t = Math.tan(v.perspectiveCamera.fov * Math.PI / 360);
        var f = (fit.fill || 0.9) * t;
        var dist = Math.max(h[1], h[0] / aspect) / f + h[2];
        // exact fit with perspective: the smallest camera distance at which
        // every point (x, y, z, radius on the screen axes, relative to the
        // centre) lies within the fill fraction. A sphere's outline is set by
        // the planes through the camera that touch it: in screen x the
        // tangent slope is (|x| d + r sqrt(x^2 + d^2 - r^2)) / (d^2 - r^2) at
        // depth d = dist - z. Close to the camera (small molecules) this is
        // clearly wider than (|x| + r) / d (H2: 0.99 instead of 0.90 of the
        // width), so the distance is found by bisection.
        var stl = el.__ouroborosStyleCtl ? el.__ouroborosStyle : null;
        var pts = [].concat((stl && fit.styles && fit.styles[stl]) || fit.points || []);
        if (pts.length >= 4) {
          var fx = f * aspect, fy = f;
          var slope = function(c, d, r) {
            return (Math.abs(c) * d + r * Math.sqrt(Math.max(c * c + d * d - r * r, 0))) / (d * d - r * r);
          };
          var fits = function(D) {
            for (var k = 0; k + 3 < pts.length; k += 4) {
              var d = D - pts[k + 2], r = pts[k + 3];
              if (d <= r) return false;
              if (slope(pts[k], d, r) > fx || slope(pts[k + 1], d, r) > fy) return false;
            }
            return true;
          };
          var lo = 0;
          for (var k2 = 0; k2 + 3 < pts.length; k2 += 4) lo = Math.max(lo, pts[k2 + 2] + pts[k2 + 3]);
          var hi = Math.max(dist, lo) * 2 + 1;
          for (var g = 0; g < 60 && !fits(hi); g++) hi *= 2;
          for (var it = 0; it < 60; it++) {
            var mid = (lo + hi) / 2;
            if (fits(mid)) hi = mid; else lo = mid;
          }
          dist = hi;
        }
        var structs0 = (widget.getStructure && widget.getStructure()) || [];
        var centre = structs0.length ? structs0[0].getBox().min.clone() : null;
        if (centre) {
          centre.set(c[0], c[1], c[2]);
          stage.animationControls.zoomMove(centre, -dist, duration || 0);
          el.__ouroborosFitDist = dist;
          return;
        }
      } catch (e) {
        log("fitView: " + (e && e.message ? e.message : e));
      }
    }
    try {
      var structs = (widget.getStructure && widget.getStructure()) || [];
      if (!structs.length || !structs[0].getBox || !stage.getZoomForBox ||
          !stage.animationControls) return;
      var box = structs[0].getBox().clone();
      structs.slice(1).forEach(function(c) { box.union(c.getBox()); });
      if (box.isEmpty && box.isEmpty()) return;
      var margin = (cfg.view || {}).margin;
      box.expandByScalar(margin === undefined ? 2.5 : margin);
      var center = box.getCenter(box.min.clone());
      stage.animationControls.zoomMove(center, stage.getZoomForBox(box), duration || 0);
    } catch (e) {
      log("fitView: " + (e && e.message ? e.message : e));
    }
  }

  // Aspect ratio (NGLVieweR_gallery(aspect = )): the height follows the
  // width, so a viewer with a relative width keeps its shape when the page
  // is resized (the refit below keeps the zoom)
  if (cfg.aspect && el.style) {
    el.style.height = "auto";
    el.style.aspectRatio = String(cfg.aspect);
  }

  // A title line at the top of the viewer (gallery labels, e.g. the name of
  // the molecule shown); it does not take mouse events
  var setLabel = function(html) {
    if (!el.appendChild || typeof document === "undefined") return;
    var lab = el.__ouroborosLabel;
    if (!html) { if (lab) lab.style.display = "none"; return; }
    if (!lab) {
      var pos = el.style.position || (typeof window !== "undefined" && window.getComputedStyle ?
        window.getComputedStyle(el).position : "");
      if (!pos || pos === "static") el.style.position = "relative";
      lab = document.createElement("div");
      lab.className = "ouroboros-label";
      lab.style.position = "absolute";
      lab.style.top = "6px";
      lab.style.left = "50%";
      lab.style.transform = "translateX(-50%)";
      lab.style.zIndex = "9";
      lab.style.pointerEvents = "none";
      // plain heading text, no box (a box made it look like a button); a
      // soft white halo keeps it legible where a molecule lies behind it
      lab.style.font = "600 15px sans-serif";
      lab.style.color = "#333";
      lab.style.textShadow = "0 0 3px #fff, 0 0 3px #fff, 0 0 6px #fff";
      lab.style.whiteSpace = "nowrap";
      el.appendChild(lab);
      el.__ouroborosLabel = lab;
    }
    lab.innerHTML = html;
    lab.style.display = "";
  };

  // The fit holds for the viewer's size when it was made: when the viewer
  // is resized later (the page or frame settles, the window changes), the
  // zoom is fitted again, unless it was changed by hand since
  if (!stage.__ouroborosResizeWrapped && stage.handleResize) {
    var origResize = stage.handleResize;
    stage.handleResize = function() {
      var d0 = stage.viewer ? stage.viewer.cameraDistance : null;
      var out = origResize.apply(stage, arguments);
      var fd = el.__ouroborosFitDist;
      if (fd && d0 !== null && Math.abs(d0 - fd) < 1e-3 * fd && !el.__ouroborosGalleryBusy) {
        fitView(0);
      }
      return out;
    };
    stage.__ouroborosResizeWrapped = true;
    // layout changes without a window resize event (e.g. a scroll bar, a
    // frame that grows) also resize the canvas
    if (typeof ResizeObserver !== "undefined" && el.nodeType === 1) {
      try {
        new ResizeObserver(function() { stage.handleResize(); }).observe(el);
      } catch (e) { log("ResizeObserver: " + (e && e.message ? e.message : e)); }
    }
  }

  // Load text as a component; resolves to null if a newer render started
  var load = function(data, ext, opts) {
    var blob = new Blob([data], { type: "text/plain" });
    return stage.loadFile(blob, Object.assign({ ext: ext }, opts || {}))
      .then(function(comp) {
        if (!current()) { stage.removeComponent(comp); return null; }
        return comp;
      });
  };
  // Front layer only (param frontOnly = true on a transparent surface):
  // NGL has no order-independent transparency, so all layers of a
  // transparent surface (its far wall, other lobes behind) blend their
  // colours. A depth pre-pass fixes this: an invisible copy of the surface
  // writes only depth (colorWrite = false); the coloured surface then passes
  // the depth test only for its nearest layer. The copy is formally
  // transparent (opacity 0.99), so three.js draws it after every opaque
  // object (atoms and sticks inside stay visible: NGL's own render orders of
  // opaque meshes cannot put it after them), and with renderOrder
  // DEPTH_ORDER = 2.5 before NGL's transparent surfaces (renderOrder 3).
  var DEPTH_ORDER = 2.5;
  // Meshes may sit in nested groups: a transparent two-sided surface is a
  // DoubleSidedBuffer whose group holds the front and back meshes' groups, so
  // the whole tree is walked. Returns the number of meshes changed (0 = not
  // built yet, try again).
  var depthOnly = function(r) {
    if (!r || !r.repr) return 0;
    var n = 0;
    var visit = function(o) {
      if (!o) return;
      if (o.material) {
        [].concat(o.material).forEach(function(mt) { if (mt) mt.colorWrite = false; });
        o.renderOrder = DEPTH_ORDER;
        n++;
      }
      [].concat(o.children || []).forEach(visit);
    };
    [].concat(r.repr.bufferList || []).forEach(function(b) {
      visit(b.group);
      visit(b.wireframeGroup);
    });
    return n;
  };
  // Resolves when every depth copy on the stage has its meshes built and set
  // to depth only (or after 5 s): the gallery waits for this before taking a
  // picture, as large surfaces are built later than the picture would be.
  var depthReady = function() {
    var t0 = Date.now();
    return new Promise(function(res) {
      var check = function() {
        var pending = 0;
        [].concat(stage.compList || []).forEach(function(c) {
          [].concat(c.reprList || []).forEach(function(r) {
            if (r.__ouroborosDepth && depthOnly(r) === 0) pending++;
          });
        });
        if (!pending || Date.now() - t0 > 5000) res(); else setTimeout(check, 50);
      };
      check();
    });
  };
  var applyDepthOnly = function() {
    if (!stage.compList) return;
    stage.compList.forEach(function(c) {
      [].concat(c.reprList || []).forEach(function(r) { if (r.__ouroborosDepth) depthOnly(r); });
    });
  };
  var addSurfaceRep = function(comp, type, param) {
    var p = Object.assign({}, param || {});
    var front = p.frontOnly === true;
    delete p.frontOnly;
    if (front && type === "surface") {
      var d = Object.assign({}, p, { opacity: 0.99, colorScheme: "uniform", depthWrite: true,
                                     name: (p.name || "surface") + " depth" });
      delete d.colorVolume;
      var dr = comp.addRepresentation(type, d);
      dr.__ouroborosDepth = true;
      // surfaces are built asynchronously (worker): wait for the meshes
      var tries = 0;
      var fix = function() {
        if (depthOnly(dr) > 0) { if (stage.viewer && stage.viewer.requestRender) stage.viewer.requestRender(); }
        else if (dr.repr && tries++ < 100) setTimeout(fix, 100);
      };
      fix();
    }
    return comp.addRepresentation(type, p);
  };
  var addReps = function(comp, reps) {
    [].concat(reps || []).forEach(function(r) {
      addSurfaceRep(comp, r.type, r.param || {});
    });
  };

  // NGL.Shape from flat arrays (Angstrom; colours as r, g, b in 0-1):
  // cylinders/arrows/cones {p1, p2, color, radius}, spheres {position, color,
  // radius}, texts {position, color, size, text}
  var buildShape = function(a) {
    var shape = new NGL.Shape(a.name || "shape", { disableImpostor: false });
    var v3 = function(v, i) { return [v[3 * i], v[3 * i + 1], v[3 * i + 2]]; };
    var each = function(g, f) {
      if (!g || !g.radius && !g.size) return;
      var n = [].concat(g.radius || g.size).length;
      for (var i = 0; i < n; i++) f(i);
    };
    var c = a.cylinders, w = a.arrows, s = a.spheres, t = a.texts, k = a.cones;
    each(k, function(i) {
      shape.addCone(v3(k.p1, i), v3(k.p2, i), v3(k.color, i), [].concat(k.radius)[i], "");
    });
    each(c, function(i) {
      shape.addCylinder(v3(c.p1, i), v3(c.p2, i), v3(c.color, i), [].concat(c.radius)[i], "");
    });
    each(w, function(i) {
      shape.addArrow(v3(w.p1, i), v3(w.p2, i), v3(w.color, i), [].concat(w.radius)[i], "");
    });
    each(s, function(i) {
      shape.addSphere(v3(s.position, i), v3(s.color, i), [].concat(s.radius)[i], "");
    });
    each(t, function(i) {
      shape.addText(v3(t.position, i), v3(t.color, i), [].concat(t.size)[i],
                    String([].concat(t.text)[i]));
    });
    return shape;
  };
  var addShape = function(a) {
    var comp = stage.addComponentFromObject(buildShape(a));
    comp.addRepresentation("buffer", Object.assign({ name: a.name || "shape" }, a.param || {}));
    return comp;
  };

  // Density surface coloured by a potential; resolves to the two components
  var addMep = function(a) {
    return Promise.all([load(a.density, "cube", { name: a.name }),
                        load(a.potential, "cube", { name: a.name + " potential" })])
      .then(function(cs) {
        if (!cs[0] || !cs[1]) return [];
        addSurfaceRep(cs[0], "surface", Object.assign({}, a.param || {}, {
          colorScheme: "volume", colorVolume: cs[1].volume
        }));
        return cs;
      });
  };

  // Visibility toggles: buttons over the viewer; targets are structures of
  // the widget (1-based) or component names. The hidden state is kept on
  // the element and applied again whenever components are (re)loaded.
  el.__ouroborosHidden = el.__ouroborosHidden || {};
  el.__ouroborosSwapped = el.__ouroborosSwapped || {};
  var toggleTargets = function(t) {
    var out = [];
    var structs = widget.getStructure() || [];
    [].concat(t.structure || []).forEach(function(k) { if (structs[k - 1]) out.push(structs[k - 1]); });
    var names = [].concat(t.names || []);
    if (names.length && stage.compList) {
      stage.compList.forEach(function(c) { if (names.indexOf(c.name) >= 0) out.push(c); });
    }
    return out;
  };
  // Colour-scale switch (addColorScaleToggle()): the chosen scale is given
  // to every surface coloured by a volume (MEP surfaces), or only to the
  // named components; kept on the element like the hidden states.
  var applyScale = function() {
    var sc = el.__ouroborosScaleCtl;
    if (!sc || !stage.compList) return;
    var colors = sc.scales[el.__ouroborosScale];
    if (!colors) return;
    var names = [].concat(sc.names || []);
    var count = 0;
    stage.compList.forEach(function(c) {
      if (names.length && names.indexOf(c.name) < 0) return;
      [].concat(c.reprList || []).forEach(function(r) {
        var p = r.getParameters ? r.getParameters() : (r.repr || {});
        if (p && p.colorScheme === "volume" && r.setParameters) {
          r.setParameters({ colorScale: [].concat(colors) });
          count++;
        }
      });
    });
    // the button is shown only while a surface it acts on is in the viewer
    if (el.__ouroborosScaleButton) el.__ouroborosScaleButton.style.display = count ? "" : "none";
  };
  // A representation that does not write depth (depthWrite = false, e.g. a
  // faint DNA frame of reference) is drawn after everything else. NGL ranks
  // transparent objects by kind (mesh renderOrder: transparent 2, transparent
  // surface 3), so a transparent surface would otherwise be painted over the
  // frame even where the frame lies in front of it.
  var FRAME_ORDER = 4;
  var frameOrder = function() {
    if (!stage.compList) return;
    stage.compList.forEach(function(c) {
      [].concat(c.reprList || []).forEach(function(r) {
        var p = r.getParameters ? r.getParameters() : null;
        if (!p || p.depthWrite !== false || !r.repr) return;
        // meshes may sit in nested groups (two-sided transparent buffers)
        var visit = function(o) {
          if (!o) return;
          if (o.material) o.renderOrder = FRAME_ORDER;
          [].concat(o.children || []).forEach(visit);
        };
        [].concat(r.repr.bufferList || []).forEach(function(b) {
          visit(b.group);
          visit(b.wireframeGroup);
        });
      });
    });
  };
  // Multiple bonds (addBondOrderToggle()): multipleBond of the stick
  // representations, the style or "off"; only changed when it differs
  // (the parameter rebuilds the representation)
  var BOND_TYPES = ["ball+stick", "licorice", "line"];
  var applyBondOrder = function() {
    var bc = el.__ouroborosBondCtl;
    if (!bc || !stage.compList) return;
    var want = el.__ouroborosHidden[bc.label] ? "off" : (bc.style || "symmetric");
    stage.compList.forEach(function(c) {
      [].concat(c.reprList || []).forEach(function(r) {
        var type = (r.repr && r.repr.type) || (r.getType && r.getType()) || r.type;
        if (BOND_TYPES.indexOf(type) < 0 || !r.setParameters) return;
        var p = r.getParameters ? r.getParameters() : {};
        if (p && p.multipleBond === want) return;
        r.setParameters({ multipleBond: want });
      });
    });
  };
  // Drawing styles (addStyleToggle()): of the representations whose type is
  // one of the styles, only those of the current style are visible
  var applyStyle = function() {
    var sc = el.__ouroborosStyleCtl;
    if (!sc || !stage.compList) return;
    var styles = [].concat(sc.styles || []);
    var cur = el.__ouroborosStyle;
    stage.compList.forEach(function(c) {
      [].concat(c.reprList || []).forEach(function(r) {
        var type = (r.repr && r.repr.type) || (r.getType && r.getType()) || r.type;
        if (styles.indexOf(type) < 0 || !r.setVisibility) return;
        r.setVisibility(type === cur);
      });
    });
  };
  var applyToggles = function() {
    [].concat(el.__ouroborosToggles || []).forEach(function(t) {
      var hide = !!el.__ouroborosHidden[t.label];
      var targets = toggleTargets(t);
      targets.forEach(function(c) { c.setVisibility(!hide); });
      // a button for named components only is shown while such components
      // are on the stage (e.g. in a gallery, only on the pictures that have
      // them); its state is kept meanwhile
      var b = (el.__ouroborosToggleButtons || {})[t.label];
      if (b && b.style && !(t.structure && [].concat(t.structure).length)) {
        b.style.display = targets.length ? "" : "none";
      }
    });
    // Sign-colour switches (addSignToggle()): the positive surface (no
    // negateIsolevel) gets colors[0] and the negative colors[1], or the other
    // way round when swapped
    [].concat(el.__ouroborosSigns || []).forEach(function(t) {
      var sw = !!el.__ouroborosSwapped[t.label];
      var targets = toggleTargets({ names: t.names });
      targets.forEach(function(c) {
        [].concat(c.reprList || []).forEach(function(r) {
          var p = (r.getParameters ? r.getParameters() : r.param) || {};
          if (!r.setParameters) return;
          var neg = !!p.negateIsolevel;
          r.setParameters({ color: (neg !== sw) ? t.colors[1] : t.colors[0] });
        });
      });
      var b = (el.__ouroborosSignButtons || {})[t.label];
      if (b && b.style) b.style.display = targets.length ? "" : "none";
    });
    applyStyle();
    applyBondOrder();
    applyScale();
    frameOrder();
    applyDepthOnly();
  };
  // The button bar at the top left of the viewer: one button per toggle,
  // then the colour-scale switch
  var drawBar = function() {
    if (!el.appendChild || typeof document === "undefined") return;
    var bar = el.__ouroborosToggleBar;
    if (!bar) {
      // the bar is placed relative to its own viewer, not to the page
      var pos = el.style.position || (typeof window !== "undefined" && window.getComputedStyle ?
        window.getComputedStyle(el).position : "");
      if (!pos || pos === "static") el.style.position = "relative";
      bar = document.createElement("div");
      bar.style.position = "absolute";
      bar.style.top = "6px";
      bar.style.left = "6px";
      bar.style.zIndex = "10";
      el.appendChild(bar);
      el.__ouroborosToggleBar = bar;
    }
    bar.innerHTML = "";
    var button = function(text, click) {
      var b = document.createElement("button");
      b.style.marginRight = "4px";
      b.style.font = "12px sans-serif";
      b.textContent = text();
      b.addEventListener("click", function() { click(); b.textContent = text(); });
      bar.appendChild(b);
      return b;
    };
    el.__ouroborosToggleButtons = {};
    el.__ouroborosSignButtons = {};
    [].concat(el.__ouroborosToggles || []).forEach(function(t) {
      el.__ouroborosToggleButtons[t.label] =
        button(function() { return (el.__ouroborosHidden[t.label] ? "Show " : "Hide ") + t.label; },
               function() {
                 el.__ouroborosHidden[t.label] = !el.__ouroborosHidden[t.label];
                 applyToggles();
               });
    });
    [].concat(el.__ouroborosSigns || []).forEach(function(t) {
      el.__ouroborosSignButtons[t.label] =
        button(function() { return t.label + ": " + t.titles[el.__ouroborosSwapped[t.label] ? 1 : 0]; },
               function() {
                 el.__ouroborosSwapped[t.label] = !el.__ouroborosSwapped[t.label];
                 applyToggles();
               });
    });
    var stc = el.__ouroborosStyleCtl;
    if (stc) {
      var sts = [].concat(stc.styles || []);
      button(function() { return (stc.label || "style") + ": " + el.__ouroborosStyle; },
             function() {
               el.__ouroborosStyle = sts[(sts.indexOf(el.__ouroborosStyle) + 1) % sts.length];
               applyStyle();
               // the zoom follows the radii of the style
               if (el.__ouroborosReset) el.__ouroborosReset(300); else fitView(300);
             });
    }
    var bc = el.__ouroborosBondCtl;
    if (bc) {
      button(function() { return (el.__ouroborosHidden[bc.label] ? "Show " : "Hide ") + bc.label; },
             function() {
               el.__ouroborosHidden[bc.label] = !el.__ouroborosHidden[bc.label];
               applyBondOrder();
             });
    }
    var sc = el.__ouroborosScaleCtl;
    if (sc) {
      var keys = Object.keys(sc.scales);
      el.__ouroborosScaleButton = button(function() {
        var k = el.__ouroborosScale;
        return (sc.label || "Colours") + ": " + ((sc.titles && sc.titles[k]) || k);
      }, function() {
        el.__ouroborosScale = keys[(keys.indexOf(el.__ouroborosScale) + 1) % keys.length];
        applyScale();
      });
    }
  };

  var handlers = {
    toggle: function(comps, a) {
      el.__ouroborosToggles = (el.__ouroborosToggles || []).filter(function(t) {
        return t.label !== a.label;
      }).concat([a]);
      if (!(a.label in el.__ouroborosHidden)) el.__ouroborosHidden[a.label] = a.visible === false;
      drawBar();
      applyToggles();
    },

    style: function(comps, a) {
      el.__ouroborosStyleCtl = a;
      var sts = [].concat(a.styles || []);
      if (sts.indexOf(el.__ouroborosStyle) < 0) el.__ouroborosStyle = sts[0];
      drawBar();
      applyToggles();
    },

    bondorder: function(comps, a) {
      el.__ouroborosBondCtl = a;
      if (!(a.label in el.__ouroborosHidden)) el.__ouroborosHidden[a.label] = a.visible === false;
      drawBar();
      applyToggles();
    },

    signcolors: function(comps, a) {
      el.__ouroborosSwapped = el.__ouroborosSwapped || {};
      el.__ouroborosSigns = (el.__ouroborosSigns || []).filter(function(t) {
        return t.label !== a.label;
      }).concat([a]);
      if (!(a.label in el.__ouroborosSwapped)) el.__ouroborosSwapped[a.label] = false;
      drawBar();
      applyToggles();
    },

    colorscale: function(comps, a) {
      el.__ouroborosScaleCtl = a;
      if (!(el.__ouroborosScale in a.scales)) el.__ouroborosScale = a.start || Object.keys(a.scales)[0];
      drawBar();
      applyScale();
    },

    shape: function(comps, a) {
      if (!current()) return;
      addShape(a);
    },

    volume: function(comps, a) {
      return load(a.data, a.ext || "cube", { name: a.name }).then(function(comp) {
        if (!comp) return;
        addReps(comp, a.representations);
      });
    },

    mep: function(comps, a) { return addMep(a); },

    atomColors: function(comps, a) {
      var comp = comps[a.structure - 1];
      if (!comp || !comp.structure) {
        throw new Error("structure " + a.structure + " is not a molecule");
      }
      if (a.hide) comp.reprList.forEach(function(r) { r.setVisibility(false); });
      var colors = [].concat(a.colors);
      var naColor = a.naColor;
      var id = NGL.ColormakerRegistry.addScheme(function() {
        this.atomColor = function(atom) {
          var c = colors[atom.index];
          return (c === undefined || c === null) ? naColor : c;
        };
      }, "ouroboros-" + token + "-" + a.id);
      el.__ouroborosSchemes.push(id);
      comp.addRepresentation(a.representation,
                             Object.assign({}, a.param || {}, { color: id }));
      if (a.labels) {
        var text = {};
        [].concat(a.labels).forEach(function(t, i) { text[i] = String(t); });
        // Label size follows the atom radius (van der Waals by default, as
        // large as the atom); a fixed size keeps the numbers small.
        comp.addRepresentation("label", Object.assign({
          labelType: "text", labelText: text, color: "black", zOffset: 2,
          attachment: "middle-center", showBackground: false,
          radiusType: "size", radiusSize: 0.5
        }, a.labelParam || {}));
      }
    },

    gallery: function(comps, a) {
      var box = document.getElementById(a.container);
      if (!box) throw new Error("gallery container " + a.container + " not found");
      var items = [].concat(a.items || []);
      box.innerHTML = "";
      var status = document.createElement("div");
      status.style.margin = "4px 0";
      status.style.color = "#555";
      box.appendChild(status);
      var grid = document.createElement("div");
      grid.style.display = "grid";
      grid.style.gridTemplateColumns = "repeat(" + (a.ncol || 3) + ", 1fr)";
      grid.style.gap = "8px";
      box.appendChild(grid);
      var cells = items.map(function(item, i) {
        var cell = document.createElement("div");
        cell.style.border = "1px solid #ddd";
        cell.style.borderRadius = "4px";
        cell.style.padding = "4px";
        cell.style.cursor = "pointer";
        cell.style.textAlign = "center";
        var title = document.createElement("div");
        title.style.fontWeight = "bold";
        title.innerHTML = item.title || "";
        var img = document.createElement("img");
        img.style.width = "100%";
        img.alt = "";
        var caption = document.createElement("div");
        caption.style.fontSize = "80%";
        caption.style.color = "#555";
        caption.innerHTML = item.caption || "";
        cell.appendChild(title);
        cell.appendChild(img);
        cell.appendChild(caption);
        cell.addEventListener("click", function() {
          if (!el.__ouroborosGalleryBusy) show(i);
          if (el.scrollIntoView) el.scrollIntoView({ behavior: "smooth", block: "nearest" });
        });
        grid.appendChild(cell);
        return { cell: cell, img: img };
      });
      if (a.hideBase) comps.forEach(function(c) { c.setVisibility(false); });
      var loaded = [];
      var show = function(i) {
        loaded.forEach(function(c) {
          if (c.__ouroborosPlayer) c.__ouroborosPlayer.pause();
          stage.removeComponent(c);
        });
        loaded = [];
        var item = items[i];
        // everything the item adds to the stage is removed when another
        // item is shown, also components made by the action handlers
        var before = (stage.compList || []).slice();
        var track = function() {
          (stage.compList || []).forEach(function(c) {
            if (before.indexOf(c) < 0 && loaded.indexOf(c) < 0) loaded.push(c);
          });
        };
        // a whole viewer (NGLVieweR_gallery()): its structures, then its
        // actions with those structures as the components
        var viewDone = Promise.all([].concat(item.structures || []).map(function(st) {
          return load(st.data, st.ext, { name: st.name }).then(function(c) {
            if (!c) return null;
            loaded.push(c);
            addReps(c, st.representations);
            return c;
          });
        })).then(function(sc) {
          var pend = [];
          [].concat(item.actions || []).forEach(function(ac) {
            var h = handlers[ac.type];
            if (!h || ac.type === "gallery") { log("unknown gallery action " + ac.type); return; }
            try {
              var p = h(sc, ac);
              if (p && p.then) {
                pend.push(p.catch(function(e) { log(ac.type + ": " + (e && e.message ? e.message : e)); }));
              }
            } catch (e) {
              log(ac.type + ": " + (e && e.message ? e.message : e));
            }
          });
          return Promise.all(pend);
        });
        return Promise.all([viewDone].concat([].concat(item.components || []).map(function(cp) {
          if (cp.ext === "shape") {
            var sc = addShape(cp);
            loaded.push(sc);
            return Promise.resolve(sc);
          }
          if (cp.asTrajectory) {
            return load(cp.data, cp.ext || "pdb", { asTrajectory: true, name: cp.name })
              .then(function(c) {
                if (!c) return null;
                loaded.push(c);
                addReps(c, cp.representations);
                var tr = c.addTrajectory();
                var pl = new NGL.TrajectoryPlayer(tr.trajectory, cp.player || {});
                el.__ouroborosPlayers.push(pl);
                c.__ouroborosPlayer = pl;
                // still pictures are taken of the equilibrium frame; the
                // animation starts when an item is shown
                if (!el.__ouroborosGalleryBusy) pl.play();
                return c;
              });
          }
          if (cp.ext === "mep") {
            return addMep(cp).then(function(cs) {
              cs.forEach(function(c) { if (c) loaded.push(c); });
              return cs[0] || null;
            });
          }
          return load(cp.data, cp.ext, { name: cp.name }).then(function(c) {
            if (!c) return null;
            loaded.push(c);
            addReps(c, cp.representations);
            return c;
          });
        }))).then(function() {
          if (!current()) return;
          track();
          el.__ouroborosBasis = item.basis || el.__ouroborosBasis;
          el.__ouroborosFit = item.fit || null;
          setLabel(item.label || "");
          if (item.basis) stage.viewerControls.align([].concat(item.basis));
          applyToggles();
          var fc = item.focus ? loaded.filter(function(c) { return c.name === item.focus; })[0] : null;
          el.__ouroborosReset = function(d) {
            if (fc) fc.autoView(d); else if (item.fit) fitView(d); else stage.autoView(d);
          };
          el.__ouroborosReset(0);
          cells.forEach(function(c, k) {
            c.cell.style.outline = k === i ? "2px solid #2166ac" : "none";
          });
        });
      };
      el.__ouroborosGalleryBusy = true;
      var chain = Promise.resolve();
      items.forEach(function(item, i) {
        chain = chain.then(function() {
          if (!current()) return;
          status.textContent = "Rendering picture " + (i + 1) + " of " + items.length + " ...";
          return show(i).then(depthReady).then(function() {
            // NGL's anti-aliased pictures are rendered several times into an
            // off-screen target and averaged; with a front-only surface
            // (depth copy) the opaque sticks inside did not survive that, so
            // such pictures are taken without it, by the live-view path
            var front = [].concat(stage.compList || []).some(function(c) {
              return [].concat(c.reprList || []).some(function(r) { return !!r.__ouroborosDepth; });
            });
            return stage.makeImage({ factor: a.factor || 1, antialias: !front,
                                     trim: false, transparent: false });
          }).then(function(blob) {
            if (blob) cells[i].img.src = URL.createObjectURL(blob);
          });
        });
      });
      return chain.then(function() {
        el.__ouroborosGalleryBusy = false;
        if (!current()) return;
        status.innerHTML = a.hint || "Click a picture to view it in the viewer above.";
        return show(a.start ? a.start - 1 : 0);
      });
    },

    structure: function(comps, a) {
      return load(a.data, a.ext || "pdb", { name: a.name }).then(function(comp) {
        if (!comp) return;
        addReps(comp, a.representations);
      });
    },

    focus: function(comps, a) {
      var comp = comps[a.component || 0];
      if (comp && comp.autoView) comp.autoView(a.sele, a.duration || 0);
    },

    trajectory: function(comps, a) {
      return load(a.data, a.ext || "pdb", { asTrajectory: true, name: a.name })
        .then(function(comp) {
          if (!comp) return;
          addReps(comp, a.representations);
          var traj = comp.addTrajectory();
          var player = new NGL.TrajectoryPlayer(traj.trajectory, a.player || {});
          el.__ouroborosPlayers.push(player);
          comp.__ouroborosPlayer = player;
          comp.__ouroborosAutoplay = !!a.play;
          // in a gallery, still pictures are taken of the first frame and
          // the animation starts when the item is shown
          if (a.play && !el.__ouroborosGalleryBusy) player.play();
          if (!el.__ouroborosGalleryBusy) stage.autoView();
        });
    }
  };

  var view = cfg.view || {};
  if (actions.length === 0 && !view.basis && !view.autoView && !view.fit) return;
  var expected = [].concat(x.structures || []).length;
  var started = Date.now();
  var run = function() {
    if (!current()) return;
    var comps = widget.getStructure();
    if (!comps || comps.length !== expected) {
      if (Date.now() - started < 60000) setTimeout(run, 50);
      else log("the structures did not load; actions skipped");
      return;
    }
    var pending = [];
    actions.forEach(function(a) {
      var handler = handlers[a.type];
      if (!handler) { log("unknown action " + a.type); return; }
      try {
        var p = handler(comps, a);
        if (p && p.then) {
          pending.push(p.catch(function(e) {
            log(a.type + ": " + (e && e.message ? e.message : e));
          }));
        }
      } catch (e) {
        log(a.type + ": " + (e && e.message ? e.message : e));
      }
    });
    Promise.all(pending).then(function() {
      if (!current()) return;
      // Volumes and structures load asynchronously, so components named by
      // a toggle may not have existed when the toggle action ran: apply the
      // hidden states again now that everything has loaded.
      applyToggles();
      // a gallery sets the view of each picture itself: the widget's own view
      // would override the first picture once the gallery has shown it
      var gallery = actions.some(function(a) { return a && a.type === "gallery"; });
      if (gallery) return;
      if (view.basis) stage.viewerControls.align([].concat(view.basis));
      if (view.basis || view.autoView || view.fit) fitView(0);
    });
  };
  run();
}
