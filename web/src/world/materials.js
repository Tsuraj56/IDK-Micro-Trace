import * as THREE from "three";

export const PALETTE = {
  bg: new THREE.Color("#0d060b"), ink: new THREE.Color("#ffffff"), bone: new THREE.Color("#f3e6e9"),
  accent: new THREE.Color("#ff488b"), plum: new THREE.Color("#470c35"), muted: new THREE.Color("#9a8f97"),
  CD: new THREE.Color("#ff488b"), UC: new THREE.Color("#f6d7de"), nonIBD: new THREE.Color("#8a6f80"),
};

/* Emissive filament material: reveal along uv.x, travelling pulses, fog-aware. Used for trajectories and threads. */
export function filamentMaterial({ color = PALETTE.ink, intensity = 1.6, pulse = 0, pulseSpeed = 0.15, opacity = 1 } = {}) {
  return new THREE.ShaderMaterial({
    uniforms: {
      uColor: { value: color.clone() }, uIntensity: { value: intensity }, uReveal: { value: 1 }, uTime: { value: 0 },
      uPulse: { value: pulse }, uPulseSpeed: { value: pulseSpeed }, uOpacity: { value: opacity },
      fogColor: { value: new THREE.Color() }, fogDensity: { value: 0 },
    },
    vertexShader: /* glsl */ `
      varying vec2 vUv; varying float vFogDepth;
      void main() { vUv = uv; vec4 mv = modelViewMatrix * vec4(position, 1.0); vFogDepth = -mv.z; gl_Position = projectionMatrix * mv; }`,
    fragmentShader: /* glsl */ `
      uniform vec3 uColor; uniform float uIntensity, uReveal, uTime, uPulse, uPulseSpeed, uOpacity;
      uniform vec3 fogColor; uniform float fogDensity;
      varying vec2 vUv; varying float vFogDepth;
      void main() {
        if (vUv.x > uReveal) discard;
        float head = smoothstep(uReveal - 0.06, uReveal, vUv.x) * step(uReveal, 0.999);
        float p = uPulse * pow(0.5 + 0.5 * sin((vUv.x * 18.0 - uTime * uPulseSpeed * 18.0)), 8.0);
        vec3 col = uColor * (uIntensity * (0.75 + p * 2.2) + head * 3.0);
        float f = 1.0 - exp(-fogDensity * fogDensity * vFogDepth * vFogDepth);
        gl_FragColor = vec4(mix(col, fogColor, clamp(f, 0.0, 1.0)), uOpacity);
        #include <tonemapping_fragment>
        #include <colorspace_fragment>
      }`,
    transparent: opacity < 1, depthWrite: opacity >= 1, toneMapped: false, fog: true,  // renderer refreshes fogColor/fogDensity per render (portal pass too)
  });
}

export function syncFog(mat, scene) {
  if (!scene.fog || !mat.uniforms?.fogColor) return;
  mat.uniforms.fogColor.value.copy(scene.fog.color); mat.uniforms.fogDensity.value = scene.fog.density;
}

/* Inflammation patch for the mucosal floor (MeshPhysicalMaterial). uInflam: 0 healthy .. 1 severe flare.
 * Erythema darkens and reddens the epithelium, oedema lifts the surface, erosions open as fibrin-pale patches. */
export function patchMucosa(material, uniforms) {
  material.onBeforeCompile = (shader) => {
    Object.assign(shader.uniforms, uniforms);
    // the three noise fields are evaluated per vertex (62k, dense enough) and interpolated: per-pixel simplex
    // noise was the single largest cost on integrated GPUs whenever the mucosa filled the screen
    shader.vertexShader = shader.vertexShader
      .replace("#include <common>", `#include <common>\nuniform float uInflam; uniform float uTime; varying vec3 vMuN;\n${NOISE}`)
      .replace("#include <begin_vertex>", `#include <begin_vertex>
        vMuN = vec3(snoise(position * 1.3) * 0.5 + 0.5, snoise(position * 4.7 + 11.0) * 0.5 + 0.5, abs(snoise(position * vec3(2.4, 0.6, 2.4))));
        transformed += normal * uInflam * 0.09 * (0.6 + 0.4 * snoise(position * 0.9 + vec3(0.0, uTime * 0.05, 0.0)));`);
    shader.fragmentShader = shader.fragmentShader
      .replace("#include <common>", `#include <common>\nuniform float uInflam; uniform float uTime; varying vec3 vMuN;`)
      .replace("#include <color_fragment>", `#include <color_fragment>
        float n1 = vMuN.x, n2 = vMuN.y;
        vec3 erythema = vec3(0.62, 0.05, 0.09);
        diffuseColor.rgb = mix(diffuseColor.rgb, erythema, clamp(uInflam * (0.55 + 0.45 * n1), 0.0, 1.0));
        float erosion = smoothstep(1.0 - uInflam * 0.42, 1.04 - uInflam * 0.42, n1 * 0.7 + n2 * 0.3) * step(0.35, uInflam);
        diffuseColor.rgb = mix(diffuseColor.rgb, vec3(0.86, 0.78, 0.62), erosion * 0.85);
        float vascular = smoothstep(0.45, 0.5, vMuN.z) * (1.0 - uInflam);
        diffuseColor.rgb = mix(diffuseColor.rgb, vec3(0.55, 0.12, 0.2), vascular * 0.35);`)
      .replace("#include <roughnessmap_fragment>", `#include <roughnessmap_fragment>\nroughnessFactor = mix(roughnessFactor, 0.75, uInflam * 0.6);`);
  };
  material.customProgramCacheKey = () => "mucosa-inflam";
  material.needsUpdate = true;
}

/* Villous blunting + gentle sway for the instanced ileal villi. */
export function patchVilli(material, uniforms) {
  material.onBeforeCompile = (shader) => {
    Object.assign(shader.uniforms, uniforms);
    shader.vertexShader = shader.vertexShader
      .replace("#include <common>", "#include <common>\nuniform float uInflam; uniform float uTime;")
      .replace("#include <begin_vertex>", `#include <begin_vertex>
        float h = transformed.y;
        transformed.y *= mix(1.0, 0.38, uInflam);
        transformed.xz *= mix(1.0, 1.35, uInflam * smoothstep(0.0, 0.6, h));
        #ifdef USE_INSTANCING
          vec2 ip = vec2(instanceMatrix[3].x, instanceMatrix[3].z);
        #else
          vec2 ip = vec2(0.0);
        #endif
        float sway = sin(uTime * 0.7 + ip.x * 1.3 + ip.y * 0.9) * 0.05 * h * h;
        transformed.x += sway; transformed.z += sway * 0.6;`);
    shader.fragmentShader = shader.fragmentShader
      .replace("#include <common>", "#include <common>\nuniform float uInflam;")
      .replace("#include <color_fragment>", "#include <color_fragment>\ndiffuseColor.rgb = mix(diffuseColor.rgb, vec3(0.6, 0.06, 0.1), uInflam * 0.7);");
  };
  material.customProgramCacheKey = () => "villi-inflam";
  material.needsUpdate = true;
}

export const NOISE = /* glsl */ `
vec3 mod289(vec3 x){return x-floor(x*(1.0/289.0))*289.0;} vec4 mod289(vec4 x){return x-floor(x*(1.0/289.0))*289.0;}
vec4 permute(vec4 x){return mod289(((x*34.0)+1.0)*x);} vec4 taylorInvSqrt(vec4 r){return 1.79284291400159-0.85373472095314*r;}
float snoise(vec3 v){ const vec2 C=vec2(1.0/6.0,1.0/3.0); const vec4 D=vec4(0.0,0.5,1.0,2.0);
  vec3 i=floor(v+dot(v,C.yyy)); vec3 x0=v-i+dot(i,C.xxx); vec3 g=step(x0.yzx,x0.xyz); vec3 l=1.0-g; vec3 i1=min(g.xyz,l.zxy); vec3 i2=max(g.xyz,l.zxy);
  vec3 x1=x0-i1+C.xxx; vec3 x2=x0-i2+C.yyy; vec3 x3=x0-D.yyy; i=mod289(i);
  vec4 p=permute(permute(permute(i.z+vec4(0.0,i1.z,i2.z,1.0))+i.y+vec4(0.0,i1.y,i2.y,1.0))+i.x+vec4(0.0,i1.x,i2.x,1.0));
  float n_=0.142857142857; vec3 ns=n_*D.wyz-D.xzx; vec4 j=p-49.0*floor(p*ns.z*ns.z); vec4 x_=floor(j*ns.z); vec4 y_=floor(j-7.0*x_);
  vec4 x=x_*ns.x+ns.yyyy; vec4 y=y_*ns.x+ns.yyyy; vec4 h=1.0-abs(x)-abs(y); vec4 b0=vec4(x.xy,y.xy); vec4 b1=vec4(x.zw,y.zw);
  vec4 s0=floor(b0)*2.0+1.0; vec4 s1=floor(b1)*2.0+1.0; vec4 sh=-step(h,vec4(0.0)); vec4 a0=b0.xzyw+s0.xzyw*sh.xxyy; vec4 a1=b1.xzyw+s1.xzyw*sh.zzww;
  vec3 p0=vec3(a0.xy,h.x); vec3 p1=vec3(a0.zw,h.y); vec3 p2=vec3(a1.xy,h.z); vec3 p3=vec3(a1.zw,h.w);
  vec4 norm=taylorInvSqrt(vec4(dot(p0,p0),dot(p1,p1),dot(p2,p2),dot(p3,p3))); p0*=norm.x; p1*=norm.y; p2*=norm.z; p3*=norm.w;
  vec4 m=max(0.6-vec4(dot(x0,x0),dot(x1,x1),dot(x2,x2),dot(x3,x3)),0.0); m=m*m;
  return 42.0*dot(m*m,vec4(dot(p0,x0),dot(p1,x1),dot(p2,x2),dot(p3,x3))); }`;
