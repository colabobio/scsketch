// Sets data-sc-width="wide" | "medium" | "narrow" on the nearest .sc-root
// ancestor, following that element's width. Breakpoints match scsketch.css.
const MEDIUM_MAX = 1000;
const NARROW_MAX = 760;

function bucket(width) {
  if (width <= NARROW_MAX) return "narrow";
  if (width <= MEDIUM_MAX) return "medium";
  return "wide";
}

// jupyter-scatter normalizes both axes to [-1, 1]. Fit that extent with 8%
// padding in the browser, without copying cell data or changing the embedding.
function watchPca(box) {
  let frame;
  let attempts = 0;
  let plot;
  let lastFit;
  const fit = () => {
    const canvas = plot.get("canvas");
    if (!canvas?.clientWidth || !canvas.clientHeight) return;

    // Only follow resizes at the default camera (including Reset View) or
    // our last automatic fit. Preserve explicit camera settings, pan and zoom.
    const view = plot.get("cameraView");
    if (!view) return;
    // Animated resets can finish just short of the identity matrix.
    const atDefault = view.every((v, i) => Math.abs(v - (i % 5 === 0 ? 1 : 0)) < 0.01);
    if (!atDefault && !lastFit?.every((v, i) => v === view[i])) return;
    plot.zoomToArea({ x: -1.08, y: -1.08, width: 2.16, height: 2.16 });
    lastFit = plot.get("cameraView").slice();
  };
  const schedule = () => {
    // Let the renderer update its aspect ratio first.
    cancelAnimationFrame(frame);
    frame = requestAnimationFrame(fit);
  };
  const observer = new ResizeObserver(schedule);
  const attach = () => {
    // jupyter-scatter publishes the renderer on its canvas container.
    const canvas = box.querySelector("canvas");
    let node = canvas?.parentElement;
    while (node && node !== box && !node.api) node = node.parentElement;
    if (!node?.api?.zoomToArea || !node.api.get) {
      if (attempts++ < 60) frame = requestAnimationFrame(attach);
      return;
    }
    plot = node.api;
    observer.observe(canvas);
    plot.subscribe("transitionEnd", schedule);
  };
  attach();
  return () => {
    plot?.unsubscribe("transitionEnd", schedule);
    observer.disconnect();
    cancelAnimationFrame(frame);
  };
}

function render({ el }) {
  el.style.display = "none";
  let observer = null;
  let frame = null;
  let attempts = 0;
  let cleanups = [];

  const attach = () => {
    const root = el.closest(".sc-root");
    if (!root) {
      // Not attached to the DOM yet; try again for a short while.
      if (attempts++ < 60) frame = requestAnimationFrame(attach);
      return;
    }
    const apply = () => {
      root.dataset.scWidth = bucket(root.getBoundingClientRect().width);
    };
    apply();
    observer = new ResizeObserver(apply);
    observer.observe(root);
    cleanups = Array.from(root.querySelectorAll(".sc-pca-view"), watchPca);
  };
  attach();

  return () => {
    if (frame !== null) cancelAnimationFrame(frame);
    if (observer) observer.disconnect();
    for (const cleanup of cleanups) cleanup();
  };
}
export default { render };
