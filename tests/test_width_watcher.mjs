// Run with node --test tests/test_width_watcher.mjs (no browser dependencies).
import assert from "node:assert/strict";
import test from "node:test";
import watcher from "../src/scsketch/static/widgets/width_watcher.js";

test("PCA fits on resize and reset, but keeps an interactive camera", () => {
  const observers = new Map();
  globalThis.ResizeObserver = class {
    constructor(callback) { this.callback = callback; }
    observe(node) { this.node = node; observers.set(node, this.callback); }
    disconnect() { observers.delete(this.node); }
  };
  globalThis.requestAnimationFrame = (callback) => callback();
  globalThis.cancelAnimationFrame = () => {};

  const events = new Map();
  const cameraView = Float32Array.from({ length: 16 }, (_, i) => i % 5 === 0 ? 1 : 0);
  const canvas = { clientWidth: 460, clientHeight: 612 };
  let fits = 0;
  const api = {
    get: (key) => ({ canvas, cameraView })[key],
    subscribe: (event, fn) => events.set(event, fn),
    unsubscribe: (event) => events.delete(event),
    zoomToArea(area) {
      assert.deepEqual(area, { x: -1.08, y: -1.08, width: 2.16, height: 2.16 });
      fits++;
      cameraView[0] = cameraView[5] = 0.7;
    },
  };
  canvas.parentElement = { api };
  const box = { querySelector: () => canvas };
  const root = {
    dataset: {},
    getBoundingClientRect: () => ({ width: 1642 }),
    querySelectorAll: (selector) => selector === ".sc-pca-view" ? [box] : [],
  };
  const cleanup = watcher.render({ el: { style: {}, closest: () => root } });
  const resize = observers.get(canvas);
  resize();
  assert.equal(fits, 1);
  canvas.clientWidth = 345;
  resize();
  assert.equal(fits, 2);
  canvas.clientWidth = 0;
  resize();
  assert.equal(fits, 2);

  canvas.clientWidth = 460;
  cameraView[12] = 0.25; // A pan mutates the renderer's matrix in place.
  resize();
  assert.equal(fits, 2);
  cameraView[12] = 0;
  cameraView[0] = cameraView[5] = 2;
  events.get("transitionEnd")();
  assert.equal(fits, 2);
  cameraView[0] = cameraView[5] = 0.9999;
  events.get("transitionEnd")();
  assert.equal(fits, 3);
  cleanup();
  assert.equal(observers.size, 0);
  assert.equal(events.size, 0);
});
