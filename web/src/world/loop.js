/* One frame loop for the whole site.
 * GSAP's ticker drives, in order: Lenis (smooth scroll) -> scroll conductor -> the R3F render (frameloop="never").
 * Three separate requestAnimationFrame loops used to run in arbitrary order, so the camera sometimes read last
 * frame's scroll; that alternation is what reads as judder. */
export const loop = {
  advance: null, // set by <LoopBridge/> inside the Canvas: (timeSeconds) => void
};
