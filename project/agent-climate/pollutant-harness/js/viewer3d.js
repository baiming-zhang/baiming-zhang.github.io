import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';
import { GLTFLoader } from 'three/addons/loaders/GLTFLoader.js';
import { Sky } from 'three/addons/objects/Sky.js';

const mount = document.getElementById('viewer3d-mount');
if (mount) {
  initViewer3D().catch(err => {
    console.error('[Viewer3D] Init error:', err);
    const statusEl = document.getElementById('v3d-status');
    if (statusEl) {
      statusEl.textContent = '3D 引擎初始化失败：请确认浏览器已开启 WebGL 支持';
      statusEl.style.display = 'flex';
    }
  });
}

function createCloudTexture() {
  const size = 256;
  const canvas = document.createElement('canvas');
  canvas.width = size;
  canvas.height = size;
  const ctx = canvas.getContext('2d');
  const img = ctx.createImageData(size, size);
  const d = img.data;

  // Deterministic pseudo-random multi-octave FBM puff texture with soft radial falloff
  function hash(x, y) {
    const s = Math.sin(x * 127.1 + y * 311.7) * 43758.5453123;
    return s - Math.floor(s);
  }
  function noise(x, y) {
    const ix = Math.floor(x);
    const iy = Math.floor(y);
    const fx = x - ix;
    const fy = y - iy;
    const ux = fx * fx * (3 - 2 * fx);
    const uy = fy * fy * (3 - 2 * fy);
    const a = hash(ix, iy);
    const b = hash(ix + 1, iy);
    const c = hash(ix, iy + 1);
    const e = hash(ix + 1, iy + 1);
    return a + (b - a) * ux + (c - a) * uy + (a - b - c + e) * ux * uy;
  }
  function fbm(x, y) {
    let val = 0;
    let amp = 0.5;
    let freq = 1;
    for (let i = 0; i < 4; i++) {
      val += amp * noise(x * freq, y * freq);
      freq *= 2.02;
      amp *= 0.5;
    }
    return val;
  }

  const half = size * 0.5;
  for (let py = 0; py < size; py++) {
    for (let px = 0; px < size; px++) {
      const dx = (px - half) / half;
      const dy = (py - half) / half;
      const r = Math.sqrt(dx * dx + dy * dy);
      const radial = Math.max(0, 1 - r);
      const f = fbm((px / size) * 5.2 + 1.3, (py / size) * 5.2 + 2.7);
      const alpha = Math.pow(radial, 1.55) * THREE.MathUtils.clamp(0.42 + 0.85 * f, 0, 1);
      const shade = Math.round(THREE.MathUtils.clamp(215 + 38 * f - 24 * dy, 175, 255));
      const idx = (py * size + px) * 4;
      d[idx] = shade;
      d[idx + 1] = shade;
      d[idx + 2] = Math.min(255, shade + 4);
      d[idx + 3] = Math.round(alpha * 255);
    }
  }
  ctx.putImageData(img, 0, 0);
  const tex = new THREE.CanvasTexture(canvas);
  tex.colorSpace = THREE.SRGBColorSpace;
  return tex;
}

function samplePolyline(pts, u) {
  if (!pts || pts.length === 0) return new THREE.Vector3();
  if (pts.length === 1) return new THREE.Vector3(pts[0][0], pts[0][1], pts[0][2]);
  const t = THREE.MathUtils.clamp(u, 0, 1) * (pts.length - 1);
  const i0 = Math.floor(t);
  const i1 = Math.min(pts.length - 1, i0 + 1);
  const f = t - i0;
  const p0 = pts[i0];
  const p1 = pts[i1];
  return new THREE.Vector3(
    p0[0] + (p1[0] - p0[0]) * f,
    p0[1] + (p1[1] - p0[1]) * f,
    p0[2] + (p1[2] - p0[2]) * f
  );
}

async function loadMeta() {
  if (window.__SCENES_META__ && Array.isArray(window.__SCENES_META__.scenes)) {
    return window.__SCENES_META__;
  }
  const resp = await fetch('models/scenes_meta.json');
  if (!resp.ok) throw new Error(`HTTP ${resp.status} loading scenes_meta.json`);
  return await resp.json();
}

async function initViewer3D() {
  const meta = await loadMeta();
  const scenes = meta.scenes || [];
  if (!scenes.length) throw new Error('No scenes defined');

  const statusEl = document.getElementById('v3d-status');
  const progressFill = document.getElementById('v3d-progress-fill');
  const sceneTabsEl = document.getElementById('v3d-scene-tabs');
  const camBtns = Array.from(document.querySelectorAll('[data-v3d-cam]'));
  const playBtn = document.getElementById('v3d-play');
  const sunSlider = document.getElementById('v3d-sun');
  const sunValEl = document.getElementById('v3d-sun-val');
  const opacitySlider = document.getElementById('v3d-opacity');
  const opacityValEl = document.getElementById('v3d-opacity-val');
  const resetBtn = document.getElementById('v3d-reset');
  const tourBtn = document.getElementById('v3d-tour');
  const fullscreenBtn = document.getElementById('v3d-fullscreen');
  const subtitleEl = document.getElementById('v3d-subtitle');

  // Renderer
  const renderer = new THREE.WebGLRenderer({ antialias: true, powerPreference: 'high-performance' });
  renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
  renderer.setSize(mount.clientWidth, mount.clientHeight);
  renderer.toneMapping = THREE.ACESFilmicToneMapping;
  renderer.toneMappingExposure = 0.72;
  renderer.shadowMap.enabled = true;
  renderer.shadowMap.type = THREE.PCFSoftShadowMap;
  mount.innerHTML = '';
  mount.appendChild(renderer.domElement);

  const scene = new THREE.Scene();
  const camera = new THREE.PerspectiveCamera(34, mount.clientWidth / Math.max(1, mount.clientHeight), 0.05, 800);
  const controls = new OrbitControls(camera, renderer.domElement);
  controls.enableDamping = true;
  controls.dampingFactor = 0.065;
  controls.maxPolarAngle = Math.PI * 0.492;
  controls.screenSpacePanning = false;

  // Physical Sky + Sun + Hemisphere fill
  const sky = new Sky();
  sky.scale.setScalar(1000);
  scene.add(sky);
  const skyUniforms = sky.material.uniforms;
  skyUniforms['turbidity'].value = 3.6;
  skyUniforms['rayleigh'].value = 1.65;
  skyUniforms['mieCoefficient'].value = 0.0055;
  skyUniforms['mieDirectionalG'].value = 0.82;

  const hemiLight = new THREE.HemisphereLight(0xdbeafe, 0x6b6252, 0.72);
  scene.add(hemiLight);

  const sunLight = new THREE.DirectionalLight(0xfff1dc, 2.65);
  sunLight.castShadow = true;
  sunLight.shadow.mapSize.set(2048, 2048);
  sunLight.shadow.bias = -0.00035;
  scene.add(sunLight);
  scene.add(sunLight.target);

  // Containers
  const modelRoot = new THREE.Group();
  const plumeRoot = new THREE.Group();
  scene.add(modelRoot);
  scene.add(plumeRoot);

  const cloudTex = createCloudTexture();
  const loader = new GLTFLoader();
  const glbCache = new Map();

  let currentSceneCfg = scenes[0];
  let currentPreset = 'hero';
  let isPlaying = true;
  let plumeOpacityMul = 1.0;
  let activePlumeSystems = [];
  let camAnim = null;
  let tourActive = false;
  let tourPhase = 0;
  let tourCurves = null;
  let sunAzimuthDeg = 141;

  function stopTour() {
    tourActive = false;
    if (tourBtn) {
      tourBtn.classList.remove('active');
      tourBtn.textContent = '🎬 电影运镜';
    }
  }

  function applySun(elevDeg, azimDeg, targetVec, distScale) {
    sunAzimuthDeg = azimDeg;
    const phi = THREE.MathUtils.degToRad(90 - elevDeg);
    const theta = THREE.MathUtils.degToRad(azimDeg);
    const sunDir = new THREE.Vector3().setFromSphericalCoords(1, phi, theta);
    skyUniforms['sunPosition'].value.copy(sunDir);

    const span = Math.max(8, distScale);
    sunLight.position.copy(targetVec).addScaledVector(sunDir, span * 2.4);
    sunLight.target.position.copy(targetVec);
    sunLight.target.updateMatrixWorld();

    const sc = span * 0.95;
    sunLight.shadow.camera.left = -sc;
    sunLight.shadow.camera.right = sc;
    sunLight.shadow.camera.top = sc;
    sunLight.shadow.camera.bottom = -sc;
    sunLight.shadow.camera.near = span * 0.2;
    sunLight.shadow.camera.far = span * 6.0;
    sunLight.shadow.camera.updateProjectionMatrix();

    // Warm golden tint at low sun elevation
    const warmMix = THREE.MathUtils.clamp((28 - elevDeg) / 22, 0, 1);
    sunLight.color.setRGB(1.0, 0.97 - 0.08 * warmMix, 0.93 - 0.16 * warmMix);
  }

  function buildPlumes(sceneCfg) {
    while (plumeRoot.children.length) {
      const ch = plumeRoot.children.pop();
      if (ch.material) ch.material.dispose();
    }
    activePlumeSystems = [];
    const plumes = sceneCfg.plumes || [];
    for (const pl of plumes) {
      const count = pl.puffCount || 72;
      const baseColor = new THREE.Color(pl.color || '#e7ebef');
      const particles = [];
      const minScaleRef = Math.max(pl.spreadStart || 0.05, 0.002);
      const endScaleRef = Math.max(pl.spreadEnd || minScaleRef * 4, minScaleRef * 1.8);
      const isSteam = pl.type === 'steam';
      const isReflect = Boolean(pl.groundReflection);

      for (let i = 0; i < count; i++) {
        const mat = new THREE.SpriteMaterial({
          map: cloudTex,
          color: baseColor.clone(),
          transparent: true,
          opacity: 0,
          depthWrite: false,
        });
        const sprite = new THREE.Sprite(mat);
        sprite.material.rotation = ((i * 1.6180339) % 1) * Math.PI * 2;
        plumeRoot.add(sprite);

        const seedA = Math.sin(i * 12.9898) * 43758.5453;
        const seedB = Math.sin(i * 78.233) * 21345.6789;
        const rA = (seedA - Math.floor(seedA)) * 2 - 1;
        const rB = (seedB - Math.floor(seedB)) * 2 - 1;

        particles.push({
          sprite,
          phase: i / count,
          anchoredIdx: i < 4 ? i : -1,
          rA,
          rB,
          rotSpeed: (rA * 0.14) + (isSteam ? 0.08 : 0.03),
          jitterPhase: i * 0.73,
        });
      }

      activePlumeSystems.push({
        cfg: pl,
        particles,
        minScaleRef,
        endScaleRef,
        isSteam,
        isReflect,
        speed: isSteam ? 0.14 : (pl.type === 'hill_puff' ? 0.075 : 0.06),
      });
    }
  }

  function updatePlumes(dt, elapsed) {
    for (const sys of activePlumeSystems) {
      const pl = sys.cfg;
      const cl = pl.centerline;
      const wx = (pl.windDir && pl.windDir[0]) || 1;
      const wz = (pl.windDir && pl.windDir[1]) || 0;
      const px = -wz;
      const pz = wx;
      const baseOp = (pl.opacity ?? 0.6) * plumeOpacityMul;

      for (const p of sys.particles) {
        if (isPlaying) {
          p.phase = (p.phase + dt * sys.speed) % 1.0;
          p.sprite.material.rotation += dt * p.rotSpeed;
        }
        const u = p.anchoredIdx >= 0
          ? 0.002 + 0.008 * p.anchoredIdx + 0.004 * Math.sin(elapsed * 2.1 + p.jitterPhase)
          : p.phase;
        const pos = samplePolyline(cl, u);
        const spread = THREE.MathUtils.lerp(sys.minScaleRef, sys.endScaleRef, Math.pow(u, 0.78));
        const turb = 0.24 * Math.sin(elapsed * 0.8 + p.jitterPhase + u * 5.0);
        const throatTight = THREE.MathUtils.smoothstep(u, 0.0, 0.05);
        pos.x += px * spread * throatTight * (p.rA * 0.42 + turb * 0.18);
        pos.z += pz * spread * throatTight * (p.rA * 0.42 + turb * 0.18);
        pos.y += spread * (p.rB * 0.34 * throatTight + 0.08 * Math.cos(elapsed * 0.6 + p.jitterPhase));

        const puffDia = Math.max(spread * 2.15, sys.minScaleRef * 2.2);
        if (sys.isReflect && pos.y < puffDia * 0.32) {
          pos.y = puffDia * 0.32;
        }
        p.sprite.position.copy(pos);
        p.sprite.scale.set(puffDia, puffDia * (sys.isSteam ? 1.05 : 0.78), 1);

        const fadeIn = u < 0.03 ? 0.88 + 0.12 * (u / 0.03) : 1.0;
        const fadeOut = 1.0 - THREE.MathUtils.smoothstep(u, 0.72, 1.0);
        const coreBoost = 1.0 - 0.32 * Math.abs(p.rA);
        p.sprite.material.opacity = THREE.MathUtils.clamp(baseOp * fadeIn * fadeOut * coreBoost, 0, 0.88);
      }
    }
  }

  function moveToPreset(presetName, animate = true) {
    stopTour();
    currentPreset = presetName;
    camBtns.forEach(b => b.classList.toggle('active', b.dataset.v3dCam === presetName));
    const camDef = currentSceneCfg.cameras[presetName] || currentSceneCfg.cameras.hero;
    const toPos = new THREE.Vector3(...camDef.pos);
    const toTarget = new THREE.Vector3(...camDef.target);

    if (!animate) {
      camera.position.copy(toPos);
      controls.target.copy(toTarget);
      controls.update();
      camAnim = null;
      return;
    }
    camAnim = {
      fromPos: camera.position.clone(),
      fromTarget: controls.target.clone(),
      toPos,
      toTarget,
      t: 0,
      duration: 0.75,
    };
  }

  async function selectScene(sceneId) {
    const cfg = scenes.find(s => s.id === sceneId) || scenes[0];
    currentSceneCfg = cfg;
    if (subtitleEl) subtitleEl.textContent = `${cfg.label} — ${cfg.subtitle}`;
    Array.from(sceneTabsEl.children).forEach(b => b.classList.toggle('active', b.dataset.sceneId === cfg.id));

    if (statusEl) {
      statusEl.style.display = 'flex';
      statusEl.querySelector('.v3d-msg').textContent = `正在加载 3D 实景：${cfg.label}...`;
      if (progressFill) progressFill.style.width = '12%';
    }

    let gltfRoot = glbCache.get(cfg.id);
    if (!gltfRoot) {
      const gltf = await new Promise((resolve, reject) => {
        loader.load(
          cfg.glb,
          resolve,
          evt => {
            if (progressFill && evt.total > 0) {
              const pct = Math.min(95, Math.round((evt.loaded / evt.total) * 100));
              progressFill.style.width = `${pct}%`;
            }
          },
          reject
        );
      });
      gltfRoot = gltf.scene;
      gltfRoot.traverse(obj => {
        if (obj.isMesh) {
          obj.castShadow = true;
          obj.receiveShadow = true;
          if (obj.material) {
            obj.material.needsUpdate = true;
          }
        }
      });
      glbCache.set(cfg.id, gltfRoot);
    }

    while (modelRoot.children.length) modelRoot.remove(modelRoot.children[0]);
    modelRoot.add(gltfRoot);

    const b = cfg.bounds || {};
    controls.minDistance = Math.max(0.02, b.minDistance || 0.5);
    controls.maxDistance = Math.max(5.0, b.maxDistance || 100);
    camera.fov = (cfg.cameras && cfg.cameras.fov) || 34;
    camera.near = Math.max(0.01, controls.minDistance * 0.25);
    camera.far = Math.max(400, (b.maxRadius || 120) * 6);
    camera.updateProjectionMatrix();

    const fogCol = (cfg.sky && cfg.sky.fogColor) || '#c9d4de';
    const fogDen = (cfg.sky && cfg.sky.fogDensity) ?? 0.008;
    scene.fog = new THREE.FogExp2(fogCol, cfg.id === 'analytic_point3d' ? fogDen * 0.65 : fogDen * 0.85);

    const targetPos = new THREE.Vector3(...(cfg.cameras.hero.target || [0, 0, 0]));
    const elev = (cfg.sky && cfg.sky.elevationDeg) || 18;
    const azim = (cfg.sky && cfg.sky.azimuthDeg) || 140;
    if (sunSlider) sunSlider.value = String(elev);
    if (sunValEl) sunValEl.textContent = `${elev}°`;
    const heroDist = targetPos.distanceTo(new THREE.Vector3(...cfg.cameras.overview.pos));
    applySun(elev, azim, targetPos, Math.max(4, heroDist * 0.55));

    if (cfg.cinematicPath && Array.isArray(cfg.cinematicPath.pos) && cfg.cinematicPath.pos.length >= 2) {
      tourCurves = {
        posCurve: new THREE.CatmullRomCurve3(cfg.cinematicPath.pos.map(p => new THREE.Vector3(...p))),
        tgtCurve: new THREE.CatmullRomCurve3(cfg.cinematicPath.target.map(p => new THREE.Vector3(...p))),
      };
    } else {
      tourCurves = null;
    }

    buildPlumes(cfg);
    updatePlumes(0.016, 0);
    moveToPreset('hero', false);

    if (statusEl) statusEl.style.display = 'none';
  }

  // Build scene selector pills
  if (sceneTabsEl) {
    sceneTabsEl.innerHTML = '';
    for (const sc of scenes) {
      const btn = document.createElement('button');
      btn.type = 'button';
      btn.className = 'v3d-pill';
      btn.dataset.sceneId = sc.id;
      btn.textContent = sc.label;
      btn.addEventListener('click', () => selectScene(sc.id));
      sceneTabsEl.appendChild(btn);
    }
  }

  camBtns.forEach(btn => {
    btn.addEventListener('click', () => moveToPreset(btn.dataset.v3dCam, true));
  });

  if (playBtn) {
    playBtn.addEventListener('click', () => {
      isPlaying = !isPlaying;
      playBtn.textContent = isPlaying ? '⏸ 暂停扩散' : '▶ 继续扩散';
      playBtn.classList.toggle('active', isPlaying);
    });
  }

  if (sunSlider) {
    sunSlider.addEventListener('input', () => {
      const elev = Number(sunSlider.value);
      if (sunValEl) sunValEl.textContent = `${elev}°`;
      const targetPos = new THREE.Vector3(...(currentSceneCfg.cameras.hero.target || [0, 0, 0]));
      const dist = targetPos.distanceTo(new THREE.Vector3(...currentSceneCfg.cameras.overview.pos));
      applySun(elev, sunAzimuthDeg, targetPos, Math.max(4, dist * 0.55));
    });
  }

  if (opacitySlider) {
    opacitySlider.addEventListener('input', () => {
      const pct = Number(opacitySlider.value);
      plumeOpacityMul = pct / 100;
      if (opacityValEl) opacityValEl.textContent = `${pct}%`;
    });
  }

  if (resetBtn) {
    resetBtn.addEventListener('click', () => moveToPreset(currentPreset, true));
  }

  if (tourBtn) {
    tourBtn.addEventListener('click', () => {
      if (!tourCurves) return;
      if (tourActive) {
        stopTour();
        return;
      }
      camAnim = null;
      tourActive = true;
      tourPhase = 0;
      tourBtn.classList.add('active');
      tourBtn.textContent = '⏹ 退出运镜';
    });
  }

  controls.addEventListener('start', () => {
    if (tourActive) stopTour();
  });

  if (fullscreenBtn) {
    const shell = document.getElementById('viewer3d-shell');
    fullscreenBtn.addEventListener('click', () => {
      if (!document.fullscreenElement && shell?.requestFullscreen) {
        shell.requestFullscreen();
      } else if (document.fullscreenElement && document.exitFullscreen) {
        document.exitFullscreen();
      }
    });
  }

  const ro = new ResizeObserver(() => {
    const w = mount.clientWidth;
    const h = Math.max(1, mount.clientHeight);
    camera.aspect = w / h;
    camera.updateProjectionMatrix();
    renderer.setSize(w, h);
  });
  ro.observe(mount);

  await selectScene(scenes[0].id);

  let lastT = performance.now();
  let elapsed = 0;
  function animate(now) {
    requestAnimationFrame(animate);
    const dt = Math.min(0.05, (now - lastT) * 0.001);
    lastT = now;
    elapsed += isPlaying ? dt : 0;

    if (tourActive && tourCurves) {
      tourPhase += dt / 11.0;
      const u = 0.5 - 0.5 * Math.cos(Math.PI * tourPhase);
      camera.position.copy(tourCurves.posCurve.getPoint(u));
      controls.target.copy(tourCurves.tgtCurve.getPoint(u));
    } else if (camAnim) {
      camAnim.t += dt / camAnim.duration;
      const k = camAnim.t >= 1 ? 1 : 1 - Math.pow(1 - camAnim.t, 3);
      camera.position.lerpVectors(camAnim.fromPos, camAnim.toPos, k);
      controls.target.lerpVectors(camAnim.fromTarget, camAnim.toTarget, k);
      if (camAnim.t >= 1) camAnim = null;
    }

    updatePlumes(dt, elapsed);
    controls.update();
    renderer.render(scene, camera);
  }
  requestAnimationFrame(animate);
}
