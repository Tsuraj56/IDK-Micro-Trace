/* Native-scroll conductor (adapted from build-threejs-scroll-worlds/references/scroll-conductor.js).
 * Native scroll is the source of truth; Lenis only smooths how the page scrolls, so the exact state stays
 * reproducible forward, backward, after jumps and after reload.
 *
 * No loop of its own: the shared GSAP ticker calls update(dt) right after Lenis has moved the page, so the camera
 * always reads this frame's scroll. Lenis already eases the scroll, so damping here is light (it only softens
 * keyboard jumps and anchor links). */
const clamp = (v, a, b) => Math.min(b, Math.max(a, v));
const damp = (c, t, l, dt) => c + (t - c) * (1 - Math.exp(-l * dt));

export function createScrollConductor({ sections, damping = 10, reducedMotion = false, getScrollY = () => scrollY, onUpdate, onChapterChange }) {
  sections = Array.from(sections);
  let anchors = [], exact = 0, smooth = 0, direction = 1, prevY = 0, active = -1, running = false, widthAt = 0, ro = null;
  const reduce = Boolean(reducedMotion);
  const maxScroll = () => Math.max(1, document.documentElement.scrollHeight - innerHeight);

  function measure() {
    const max = maxScroll(); widthAt = innerWidth;
    anchors = sections.map((el, i) => {
      if (i === 0) return 0;
      if (i === sections.length - 1) return max;
      const top = el.getBoundingClientRect().top + scrollY;
      return clamp(top + el.offsetHeight * 0.5 - innerHeight * 0.5, 0, max);
    });
    for (let i = 1; i < anchors.length; i++) anchors[i] = Math.max(anchors[i], anchors[i - 1] + 1);
  }
  function progressAt(y) {
    y = clamp(y, 0, maxScroll());
    if (y <= anchors[0]) return 0;
    for (let i = 0; i < anchors.length - 1; i++) if (y <= anchors[i + 1]) return i + clamp((y - anchors[i]) / Math.max(1, anchors[i + 1] - anchors[i]), 0, 1);
    return anchors.length - 1;
  }
  // the active chapter is the nearest one: it takes over halfway through the approach, and resting on an anchor
  // never leaves the page one chapter behind because of sub-pixel scroll rounding (11.9999 -> 12)
  const state = () => ({ exact, smooth, index: clamp(Math.round(exact), 0, sections.length - 1), direction });

  function update(dt) {
    if (!running) return;
    const y = getScrollY();
    if (Math.abs(y - prevY) > 0.25) direction = y > prevY ? 1 : -1;
    prevY = y;
    exact = progressAt(y);
    smooth = reduce ? Math.round(exact) : damp(smooth, exact, damping, Math.min(dt || 1 / 60, 1 / 20));
    if (Math.abs(smooth - exact) < 1e-4) smooth = exact;
    const s = state();
    if (s.index !== active) { active = s.index; onChapterChange?.(active, s); }
    onUpdate?.(s);
  }
  const onResize = () => { const coarse = matchMedia("(pointer: coarse)").matches; if (coarse && innerWidth === widthAt) return; measure(); };

  return {
    start() {
      if (running) return; running = true; measure(); prevY = getScrollY(); exact = progressAt(prevY); smooth = exact;
      addEventListener("resize", onResize, { passive: true }); addEventListener("pageshow", onResize); addEventListener("hashchange", onResize);
      ro = new ResizeObserver(() => measure()); sections.forEach((s) => ro.observe(s));
      active = -1;
    },
    stop() {
      running = false;
      removeEventListener("resize", onResize); removeEventListener("pageshow", onResize); removeEventListener("hashchange", onResize);
      ro?.disconnect(); ro = null;
    },
    update, measure, getState: state, anchors: () => anchors.slice(),
  };
}
