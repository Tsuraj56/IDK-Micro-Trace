import * as THREE from "three";

/* Meshopt quantization stores positions in a normalized integer volume and moves the real scale/offset into the
 * glTF node transform. Anything that reuses a node's geometry outside its node (custom meshes, InstancedMesh)
 * must bake that transform in. This converts every attribute to float32 and applies the node's world matrix. */
export function bakeNodeGeometry(node) {
  node.updateWorldMatrix(true, false);
  const src = node.geometry;
  const g = new THREE.BufferGeometry();
  for (const [name, attr] of Object.entries(src.attributes)) {
    const n = attr.count, size = attr.itemSize, arr = new Float32Array(n * size);
    for (let i = 0; i < n; i++) for (let c = 0; c < size; c++) arr[i * size + c] = attr.getComponent(i, c);
    g.setAttribute(name, new THREE.BufferAttribute(arr, size));
  }
  if (src.index) g.setIndex(src.index.clone());
  g.applyMatrix4(node.matrixWorld);
  if (g.attributes.normal) g.normalizeNormals();
  g.computeBoundingBox(); g.computeBoundingSphere();
  return g;
}
