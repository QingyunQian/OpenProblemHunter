// One particle cloud that morphs into a different shape for each section.
(() => {
  const canvas = document.getElementById('particles');
  const gl = canvas.getContext('webgl', { antialias: false, alpha: false });
  if (!gl) return;

  const COLS = 150, ROWS = 96, N = COLS * ROWS, TAU = Math.PI * 2;
  const rand = (a = 1, b = 0) => b + Math.random() * (a - b);
  const gauss = s => s * (Math.random() + Math.random() + Math.random() - 1.5);

  // Points spread evenly over a unit sphere.
  const fibonacci = (i, n) => {
    const y = 1 - 2 * (i + .5) / n, r = Math.sqrt(1 - y * y), a = i * 2.399963;
    return [r * Math.cos(a), y, r * Math.sin(a)];
  };

  const lorenz = (() => {
    let x = 1, y = 1, z = 20;
    const path = [], dt = .004;
    for (let i = -2000; i < N; i++) {
      const dx = 10 * (y - x), dy = x * (28 - z) - y, dz = x * y - 8 / 3 * z;
      x += dx * dt; y += dy * dt; z += dz * dt;
      if (i >= 0) path.push([(x + y) / 31, (z - 25) / 23, (y - x) / 31, 50 + 8 * i / N]); // wings face the viewer
    }
    return path;
  })();

  const shapes = {
    // Flat grid. The vertex shader adds the waves.
    wave: i => [(i % COLS - COLS / 2 + .5) * .3, 0, Math.floor(i / COLS) * .3],

    // Toric code patch: qubits on the edges, X stars (tag 1) and Z plaquettes (tag 2) as blocks.
    // The fourth number is a tag that the shader uses for colour and motion.
    qi: (() => {
      const L = 4, at = k => (k - L / 2) * .48, edges = [];
      for (let x = 0; x <= L; x++) for (let y = 0; y <= L; y++) {
        if (x < L) edges.push([x + .5, y, 1, 0]);
        if (y < L) edges.push([x, y + .5, 0, 1]);
      }
      const stars = [[1, 3], [3, 1]], plaquettes = [[0, 0], [2, 2]];
      const near = (x, y, cx, cy) => Math.abs(x - cx) + Math.abs(y - cy) === .5;
      const tag = ([x, y]) => stars.some(([a, b]) => near(x, y, a, b)) ? 1
        : plaquettes.some(([a, b]) => near(x, y, a + .5, b + .5)) ? 2 : 0;
      // Each block is a faint fill with its letter drawn on top.
      const s = .17, letters = {
        1: [[-s, -s, s, s], [-s, s, s, -s]],
        2: [[-s, s, s, s], [s, s, -s, -s], [-s, -s, s, -s]],
      };
      const BLOCK = 1500, QUBIT = 80, blocks = 4 * BLOCK, qubits = edges.length * QUBIT;
      return i => {
        if (i < blocks) {
          const k = Math.floor(i / BLOCK), t = k < 2 ? 1 : 2;
          const [cx, cy] = k < 2 ? stars[k] : plaquettes[k - 2].map(c => c + .5);
          let dx, dy;
          if (i % 4 === 0) {
            const u = rand(.36, -.36), v = rand(.36, -.36);
            [dx, dy] = t === 1 ? [(u + v) / 2, (u - v) / 2] : [u, v];
          } else {
            const g = letters[t], [x0, y0, x1, y1] = g[i % g.length], f = Math.random();
            [dx, dy] = [x0 + (x1 - x0) * f + gauss(.02), y0 + (y1 - y0) * f + gauss(.02)];
          }
          return [at(cx + dx), at(cy + dy), gauss(.03), t];
        }
        if (i < blocks + qubits) {
          const e = edges[Math.floor((i - blocks) / QUBIT)];
          return [at(e[0]) + gauss(.05), at(e[1]) + gauss(.05), gauss(.05), tag(e)];
        }
        const [x, y, dx, dy] = edges[i % edges.length], t = rand(.5, -.5);
        return [at(x + dx * t), at(y + dy * t), 0, 3];
      };
    })(),

    // Two-band model with Dirac cones at kx = ±π/2: points hold (kx, 0, kz). The shader computes the
    // energy of the upper (tag 14) and lower (tag 15) band and of the two edge modes (tags 16, 17).
    cm: i => {
      if (i < 1400) return [rand(Math.PI / 2, -Math.PI / 2), gauss(.02), gauss(.03), 16 + i % 2];
      const j = i - 1400, g = j >> 1;
      return [(g % 100 / 99 - .5) * 5.2, 0, (Math.floor(g / 100) / 64 - .5) * 2.4, 14 + j % 2];
    },

    // Kissing spheres: twelve unit balls touch a central one. Points hold the surface normal and
    // 20 + the ball's number; the shader moves the balls, shades them and hides what lies behind.
    pk: i => [...fibonacci(Math.floor(i / 13), Math.ceil(N / 13)), 20 + i % 13],

    // Lorenz attractor. The fourth number is 50 + 8 × the position along the path, so the shader can
    // send one light along it.
    dy: i => lorenz[i],

    // A monitored quantum circuit: qubit worldlines run upward through a brickwork of two-qubit gates
    // (both tag 4), and orange dots mark mid-circuit measurements (tag 8). The shader sweeps time upward.
    qp: (() => {
      const Q = 10, T = 8, x = q => (q - 4.5) * .22, y = t => (t - 3.5) * .26;
      const gates = [], marks = [];
      for (let t = 0; t < T; t++) {
        for (let q = t % 2; q + 1 < Q; q += 2) gates.push([(x(q) + x(q + 1)) / 2, y(t)]);
        for (let q = 0; q < Q; q++) if (Math.random() < .25) marks.push([x(q), y(t) + .13]);
      }
      const GATE = 230, MARK = 60, g = gates.length * GATE, m = g + marks.length * MARK;
      return i => {
        if (i < g) {
          const [cx, cy] = gates[Math.floor(i / GATE)];
          return [cx + rand(.15, -.15), cy + rand(.06, -.06), gauss(.02), 4];
        }
        if (i < m) {
          const [cx, cy] = marks[Math.floor((i - g) / MARK)], a = rand(TAU), r = .045 * Math.sqrt(Math.random());
          return [cx + r * Math.cos(a), cy + r * Math.sin(a), gauss(.01), 8];
        }
        return [x(i % Q) + gauss(.006), rand(1.1, -1.1), 0, 4];
      };
    })(),

    // Double slit: a laser (tag 18) lights two slits in a barrier (tag 9) and hits build up fringes on
    // the screen (tag 5). The light in between (tag 6) alternates between a wave and photons: its points
    // hold a place in the wave (along, across) and where the photon lands. Slits at ±.3, wavelength .13.
    am: (() => {
      const intensity = w => {
        const a = Math.hypot(1.15, w - .3), b = Math.hypot(1.15, w + .3);
        return Math.cos(Math.PI * (a - b) / .13) ** 2 * Math.exp(-w * w * 2.5);
      };
      const hit = () => {
        for (;;) {
          const w = rand(.75, -.75);
          if (Math.random() < intensity(w)) return w;
        }
      };
      return i => {
        if (i < 4500) return [hit(), rand(.45, -.45), 0, 5];
        if ((i -= 4500) < 4500) return [-.18 + 1.11 * Math.floor(i / 75) / 59, (i % 75 / 74 - .5) * 1.5, hit(), 6];
        if ((i -= 4500) < 1000) {
          const f = Math.floor(i / 25) / 39;
          return [-.93 + .71 * f, (i % 25 / 24 - .5) * (.12 + .64 * f), hit(), 6];
        }
        if ((i -= 1000) < 3000) {
          const w = (i % 75 / 74 - .5) * 1.5, y = (Math.floor(i / 75) / 39 - .5);
          const off = Math.abs(w) - .3; // points in a slit move to its edge
          return [Math.abs(off) < .035 ? Math.sign(w) * (.3 + (off < 0 ? -.035 : .035)) : w, y, 0, 9];
        }
        return i % 6 === 0 ? [-.95, rand(TAU), .07 * Math.sqrt(Math.random()), 18] : [rand(-.95, -1.35), rand(TAU), .11, 18];
      };
    })(),

    // Ising spins on a square lattice; the shader picks each spin's sign (tag 7).
    st: i => [(i % 120 / 119 - .5) * 2.2, 0, (Math.floor(i / 120) / 119 - .5) * 2.2, 7],

    // A collision seen along the beam: tracks curl in the magnetic field, two jets fly apart and the
    // calorimeter around them records the energy. The fourth number is -(kind + fraction), where kind
    // is 1 track, 2 jet track, 3 calorimeter tower, 4 detector frame, 5 the collision point.
    he: (() => {
      const points = [], TRACKS = 64, PER = 160, CELLS = 72, towers = {};
      for (let k = 0; k < TRACKS; k++) {
        const jet = k < 22, q = Math.random() < .5 ? 1 : -1;
        const phi = jet ? (k % 2 ? .6 : .6 + Math.PI) + gauss(.3) : rand(TAU);
        const R = jet ? rand(8, 3) : Math.exp(rand(Math.log(3), Math.log(.18))), dip = gauss(jet ? .3 : .9);
        const at = a => [R * q * (Math.sin(phi + q * a) - Math.sin(phi)), R * q * (Math.cos(phi) - Math.cos(phi + q * a)), dip * R * a];
        let end = 0;
        while (end < 3 * Math.PI && Math.hypot(...at(end).slice(0, 2)) < 1 && Math.abs(at(end)[2]) < .62) end += .01 / R;
        for (let j = 0; j < PER; j++) points.push([...at(end * j / PER), -(jet ? 2 : 1) - .98 * j / PER]);
        const [x, y, z] = at(end);
        if (Math.hypot(x, y) < .98) continue;
        const cell = [Math.round(Math.atan2(y, x) / TAU * CELLS), Math.round(z / .16)];
        towers[cell] = Math.min(.42, (towers[cell] || 0) + (jet ? rand(.34, .18) : rand(.16, .08)));
      }
      const cells = Object.entries(towers).map(([key, tall]) => [...key.split(',').map(Number), tall]);
      for (let i = 0; i < 2600; i++) {
        const [cell, slice, tall] = cells[i % cells.length], f = Math.random();
        const a = (cell + rand(.2, -.2)) * TAU / CELLS, r = 1.09 + tall * f;
        points.push([r * Math.cos(a), r * Math.sin(a), (slice + rand(.12, -.12)) * .16, -3 - .98 * f]);
      }
      for (let i = 0; i < 300; i++) points.push([gauss(.1), gauss(.1), gauss(.1), -5]);
      while (points.length < N) {
        const a = rand(TAU);
        points.push([1.05 * Math.cos(a), 1.05 * Math.sin(a), (points.length % 3 - 1) * .62, -4]);
      }
      return i => points[i];
    })(),

    // Black hole: an accretion disk (tag 12) and the photon ring (tag 13), in Schwarzschild radii.
    // Points hold (radius, angle, image), where image 1 is the light that went around the far side.
    gr: i => {
      if (i < 1100) return [2.6 + Math.abs(gauss(.03)), rand(TAU), 0, 13];
      const second = i < 3400;
      return [3 + (second ? 3 : 6.2) * Math.random() ** 1.5, rand(TAU), second ? 1 : 0, 12];
    },

    // B-form DNA being transcribed. Points hold (height, angle or width, fraction across the pair).
    // Tags: 34 and 35 the backbones, 36-39 bases A T G C on strand one, 40-43 on strand two,
    // 44 hydrogen bonds, 45 the new RNA. The shader builds the helix and moves the open bubble.
    bi: (() => {
      const PAIRS = 25, STEP = .116, pairs = Array.from({ length: PAIRS }, () => Math.floor(rand(4)));
      return i => {
        if (i < 8000) return [rand(1.45, -1.45), rand(TAU), 0, 34 + i % 2];
        if (i < 9000) return [Math.random(), rand(TAU), 0, 45];
        const k = i % PAIRS, base = pairs[k], y = (k - (PAIRS - 1) / 2) * STEP, large = base % 2 === 0;
        const meet = large ? .57 : .43, kind = Math.random();
        if (kind < .07) {
          const bonds = base < 2 ? 2 : 3, b = Math.floor(rand(bonds)) - (bonds - 1) / 2;
          return [y, b * .045 + gauss(.004), meet + rand(.035, -.035), 44];
        }
        const first = kind < .07 + .93 * meet, t = first ? rand(meet - .04, .05) : rand(.95, meet + .04);
        const wide = Math.abs(t - (first ? 0 : 1)) < .16 ? .018 : .065;
        return [y + rand(.012, -.012), rand(wide, -wide), t, first ? 36 + base : 40 + (base ^ 1)];
      };
    })(),
  };

  const vertex = `
    attribute vec4 a, b;
    attribute float seed;
    uniform float time, morph, flatA, flatB, height, narrow;
    uniform vec2 pointer, view;
    varying float light, squash;
    varying vec3 low, high;

    vec3 bench(float u, float w, float y) {
      return vec3(u * cos(.75) - w * sin(.75), y, u * sin(.75) + w * cos(.75));
    }

    // A drifting field with structure on many scales. Its sign is the spin.
    float ising(vec2 q) {
      float f = 0.;
      for (int i = 0; i < 12; i++) {
        float k = 2.5 * pow(1.35, float(i)), a = float(i) * 2.39996;
        f += sin(dot(q, vec2(cos(a), sin(a))) * k + time * (.25 + .04 * float(i)) + float(i) * 1.7) / sqrt(k);
      }
      return f;
    }

    // Where light from the disk point q = (radius, angle, image) reaches the viewer's sky.
    // The bending angle uses Beloborodov's approximation for the Schwarzschild metric.
    vec2 lensed(vec3 q, float tilt) {
      float r = q.x, away = -sin(q.y) * sin(tilt), k = 1. - 1. / r;
      vec2 dir = normalize(vec2(cos(q.y), sin(q.y) * cos(tilt)));
      float c = 1. - (1. - away) * k, b = r * sqrt(max(0., 1. - c * c) / k);
      if (q.z < .5) return dir * b;
      float far = 1. - 2. * k, ring = r * sqrt((1. - far * far) / k);
      return -dir * mix(2.62, ring, exp(-2.5 * (3.1416 - acos(away))));
    }

    // Centre of ball k. The twelve outer balls sit at (0, ±s, ±c) and its cyclic permutations: s² = 1/2
    // is the cuboctahedron of the densest packing, and the icosahedron lies on the way to s = 1/2.
    vec3 ball(float k, float s, float c) {
      if (k < .5) return vec3(0.);
      float g = floor((k - 1.) / 4.), m = mod(k - 1., 4.), late = k * .012;
      float u = mod(m, 2.) < .5 ? s : -s, v = (m < 1.5 ? 1. : -1.) * sqrt(1. - s * s);
      float away = 1. - smoothstep(late, late + .14, c) + smoothstep(.88, .99, c);
      return (g < .5 ? vec3(0., u, v) : g < 1.5 ? vec3(v, 0., u) : vec3(u, v, 0.)) * (1. + .8 * away);
    }

    vec3 tumble(vec3 q) {
      float a = time * .3, t = .5;
      q.xz = mat2(cos(a), sin(a), -sin(a), cos(a)) * q.xz;
      q.yz = mat2(cos(t), sin(t), -sin(t), cos(t)) * q.yz;
      return q;
    }

    // Right-handed helix with unequal grooves: strand two is 2.5 radians behind, not half a turn.
    vec3 strand(float y, float which, out vec3 side) {
      float a = y * 5.2 + time * .5 + which * 2.5;
      side = vec3(sin(a), 0., cos(a));
      return .42 * side + vec3(0., y, 0.);
    }

    void colours(float tag, out vec3 lo, out vec3 hi) {
      lo = vec3(0., .62, .22); hi = vec3(.40, 1., .50);
      if (tag == 1.) { lo = vec3(.80, .38, 0.); hi = vec3(1., .82, .40); }
      if (tag == 2.) { lo = vec3(.05, .35, .85); hi = vec3(.50, .80, 1.); }
      if (tag == 9. || tag == 18.) { lo = vec3(.16, .30, .34); hi = vec3(.72, .92, .90); }
      if (tag == 12.) { lo = vec3(.90, .28, .02); hi = vec3(1., .80, .45); }
      if (tag == 13.) { lo = vec3(1., .62, .25); hi = vec3(1., .95, .82); }
      if (tag == 15.) { lo = vec3(.05, .35, .85); hi = vec3(.50, .80, 1.); }
      if (tag > 24.5 && tag < 28.5) { lo = vec3(.05, .35, .85); hi = vec3(.50, .80, 1.); }
      if (tag > 28.5 && tag < 32.5) { lo = vec3(.42, .20, .85); hi = vec3(.85, .70, 1.); }
      if (tag > 33.5 && tag < 35.5 || tag == 44.) { lo = vec3(.10, .50, .48); hi = vec3(.78, 1., .94); }
      if (tag == 37. || tag == 41.) { lo = vec3(.85, .45, 0.); hi = vec3(1., .84, .35); }
      if (tag == 38. || tag == 42.) { lo = vec3(.05, .35, .85); hi = vec3(.50, .80, 1.); }
      if (tag == 39. || tag == 43.) { lo = vec3(.50, .20, .85); hi = vec3(.85, .65, 1.); }
      if (tag == 45.) { lo = vec3(.90, .20, .25); hi = vec3(1., .70, .58); }
      if (tag == 7. || tag == 8. || tag == 16. || tag == 17. || tag == 20.) { lo = vec3(.85, .30, 0.); hi = vec3(1., .66, .22); }
    }

    vec4 plane(vec3 p, out float size, out float glow) {
      float z = p.z + .9 - mod(time * .25, .3);
      float w = sin(p.x * .55 + time * .7) * cos(z * .42 - time * .5) + .5 * sin(p.x * .21 - z * .33 + time * .4);
      vec2 at = vec2(p.x / z / view.x, 0.) - vec2(pointer.x, 0.);
      float near = exp(-18. * at.x * at.x) * exp(-.05 * (z - 5.) * (z - 5.));
      float y = -1.15 + .2 * w + .5 * near * step(-5., pointer.x);
      size = .12 * (1. + .35 * w);
      glow = (.5 + .3 * w + .45 * near) * smoothstep(29., 6., z) * smoothstep(2.2, 7., z);
      return vec4(p.x * 1.5 / view.x, y * 1.5 + .62 * z, 0., z);
    }

    float drift = .012;
    vec4 project(vec3 p, out float size, out float glow) {
      p += drift * sin(time * 1.3 + seed * 40. + p.yzx * 4.);
      float z = 3.4 - p.z;
      size = .019 * (.7 + .6 * seed) * mix(1., .6, narrow);
      glow = clamp(.5 + .45 * p.z, .1, 1.) * mix(1., .8, narrow);
      float zoom = mix(2.05, 1.4 * min(1., view.x * 1.7), narrow);
      return vec4(p.x * zoom / view.x + mix(.46, 0., narrow) * z, p.y * zoom + mix(0., .42, narrow) * z, 0., z);
    }

    vec4 solid(vec3 p, float sway, float t, out float size, out float glow) {
      float s = sway * (.9 * sin(time * .22) + pointer.x * .25 * step(-5., pointer.x));
      p.xz = mat2(cos(s), sin(s), -sin(s), cos(s)) * p.xz;
      p.yz = mat2(cos(t), sin(t), -sin(t), cos(t)) * p.yz;
      return project(p, size, glow);
    }

    vec4 place(vec4 p, float flatness, out float size, out float glow, out vec3 lo, out vec3 hi) {
      drift = .012;
      colours(floor(p.w + .5), lo, hi);
      if (flatness > .5) return plane(p.xyz, size, glow);
      float tag = floor(p.w + .5), boost = 1.;
      if (p.w < -.5) {
        float kind = floor(-p.w), f = -p.w - kind, c = fract(time / 7.) * 1.5, fade = smoothstep(1.5, 1.32, c);
        if (kind < 2.5) boost = step(f, c) * (.4 + 1.6 * exp(-(c - f) * 25.)) * fade;
        else if (kind < 3.5) {
          float grow = smoothstep(.94, 1.12, c), r = length(p.xy);
          p.xy *= (1.09 + (r - 1.09) * grow) / r;
          boost = grow * (.5 + .7 * f) * fade;
        }
        else if (kind < 4.5) boost = .4;
        else { p.xyz *= 1. + 9. * c; boost = 2.5 * exp(-c * 9.); }
        if (kind == 2.) { lo = vec3(.85, .30, 0.); hi = vec3(1., .72, .30); boost *= 1.3; }
        if (kind == 3.) { lo = vec3(.05, .35, .85); hi = vec3(.50, .80, 1.); }
        if (kind == 5.) { lo = vec3(1., .72, .30); hi = vec3(1., .97, .88); }
        vec4 put = solid(p.xyz * .85, .8, .3, size, glow);
        size *= .85; glow *= boost;
        return put;
      }
      if (tag == 12. || tag == 13.) {
        vec2 sky;
        if (tag == 13.) { sky = p.x * vec2(cos(p.y), sin(p.y)); boost = .75; }
        else {
          float tilt = 1.4 + .06 * sin(time * .25), speed = sqrt(.5 / (p.x - 1.));
          p.y += time * 2.2 * pow(3. / p.x, 1.5);
          sky = lensed(p.xyz, tilt);
          // Hot inner edge, and the side turning towards us is brighter.
          float doppler = 1. / (1. + speed * cos(p.y) * sin(tilt));
          boost = 1.5 * pow(3. / p.x, 1.05) * pow(doppler, 2.) * (p.z > .5 ? .5 : 1.);
        }
        float roll = -.16;
        sky = mat2(cos(roll), sin(roll), -sin(roll), cos(roll)) * sky * .125;
        vec4 at = project(vec3(sky, 0.), size, glow);
        size *= tag == 13. ? .55 : .8; glow *= boost;
        return at;
      }
      if (tag == 5. || tag == 6. || tag == 9. || tag == 18.) {
        vec3 at;
        float cycle = fract(time / 16.), photon = smoothstep(.44, .54, cycle) * (1. - smoothstep(.94, 1., cycle));
        if (tag == 5.) {
          float c = cycle * 1.1;
          at = bench(.95, p.x, p.y);
          boost = step(seed, c) * (.6 + 2. * exp(-(c - seed) * 60.)) * smoothstep(1.1, 1.03, c);
        } else if (tag == 9.) {
          at = bench(-.2, p.x, p.y);
          float edge = step(abs(abs(p.x) - .3), .036) * exp(-7. * p.y * p.y);
          boost = .42 + 1.6 * edge;
          lo = mix(lo, vec3(.40, 1., .50), edge); hi = mix(hi, vec3(.80, 1., .84), edge);
        } else if (tag == 6.) {
          float k = 48.3, t = time * 6., wave, one = length(p.xy - vec2(-.2, .3)), two = length(p.xy - vec2(-.2, -.3));
          if (p.x < -.2) wave = cos(k * length(p.xy + vec2(1.1, 0.)) - t);
          else wave = .5 * (cos(k * one - t) / sqrt(one + .15) + cos(k * two - t) / sqrt(two + .15)) * exp(-p.y * p.y * 1.2);
          // Photons fill the whole beam. The barrier stops those that miss the slits.
          float f = fract(time * .25 + seed * 9.), a = seed * 977., r = .42 * sqrt(fract(seed * 313.)), up = fract(seed * 71.) - .5;
          bool through = fract(seed * 57.) < .35;
          vec3 from = bench(-.95, 0., 0.), gate = through ? bench(-.2, fract(seed * 131.) < .5 ? -.3 : .3, up * .35) : bench(-.2, r * cos(a), r * sin(a));
          vec3 fly = f < .4 ? mix(from, gate, f / .4) : through ? mix(gate, bench(.95, p.z, up * .9), (f - .4) / .6) : gate;
          at = mix(bench(p.x, p.y, .03 * wave), fly, photon);
          float seen = f < .4 ? (through ? .3 : .8) : through ? .9 : .8 * exp(-(f - .4) * 40.);
          boost = mix(.05 + 1.5 * pow(max(0., wave), 2.), seen, photon);
        } else {
          vec3 n = bench(0., cos(p.y), sin(p.y));
          at = bench(p.x, 0., 0.) + n * p.z;
          boost = p.z < .1 ? 2.5 : step(0., dot(n, vec3(0., .4, .92))) * (.5 + 2.2 * max(0., dot(n, vec3(-.2, .72, .66))));
          if (p.z < .1) { lo = vec3(.40, 1., .50); hi = vec3(.92, 1., .94); }
        }
        vec4 put = solid(at, .1, .58, size, glow);
        size *= .8; glow *= boost;
        return put;
      }
      if (tag > 19.5 && tag < 32.5) {
        float s = .6036 - .1035 * cos(time * .7), c = fract(time / 18.), me = tag - 20., spark = 0., seen = 1.;
        vec3 n = tumble(p.xyz), at = tumble(ball(me, s, c)) * .62 + n * .31, eye = normalize(vec3(0., 0., 3.4) - at);
        for (int i = 0; i < 13; i++) {
          if (abs(float(i) - me) < .5) continue;
          vec3 to = tumble(ball(float(i), s, c)) * .62 - at;
          float along = dot(to, eye);
          if (along > 0. && length(to - eye * along) < .31) seen = 0.;
          spark = max(spark, exp(-60. * abs(length(to) - .31)));
        }
        float facing = dot(n, eye);
        boost = seen * step(0., facing) * (.12 + 1.1 * max(0., dot(n, vec3(-.45, .72, .53))) + .5 * pow(1. - abs(facing), 3.) + 1.6 * spark);
        vec4 put = project(at, size, glow);
        size *= 1.2; glow *= boost;
        return put;
      }
      if (tag == 7.) {
        // Up spins stand higher and brighter. The walls between domains, which carry the energy, glow.
        float f = ising(p.xz), slope = length(vec2(ising(p.xz + vec2(.01, 0.)), ising(p.xz + vec2(0., .01))) - f) * 100.;
        float off = f / slope, up = smoothstep(-.012, .012, off), wall = exp(-off * off * 2500.); // off: distance to the wall
        drift = .003;
        vec4 put = solid(vec3(p.x, .09 * up - .045, p.z) * .87, 1., .42, size, glow);
        hi = mix(hi, vec3(1., .93, .72), wall);
        size *= .92 + .12 * wall; glow = glow * mix(.15, 1.15, up) + .4 * wall;
        return put;
      }
      if (p.w > 49.) {
        float gap = fract(time / 60.) * 1.02 - (p.w - 50.) / 8., lit = step(0., gap) * exp(-gap * 110.);
        lo = mix(lo, hi, lit); hi = mix(hi, vec3(.92, 1., .94), lit);
        drift = .003;
        vec4 put = solid(p.xyz * .88, .4, .2, size, glow);
        put.y -= .07 * put.w; // room for the equations
        size *= .8 + 1.1 * lit * lit; glow = glow * .6 + lit;
        return put;
      }
      if (tag > 33.5) {
        float c = fract(time / 14.), bubble = mix(-1.75, 1.75, c), y = p.x, shade = 1.;
        vec3 at, out1, out2;
        if (tag > 44.5) {
          // RNA: the new end sits in the bubble on strand one, the older part trails away.
          float back = p.x * 1.05, leave = smoothstep(.22, .8, back);
          y = bubble + .16 - min(back, .42);
          at = strand(y, 0., out1) * vec3(.62, 1., .62);
          at += vec3(.62, -.35, .25) * leave * back + .05 * leave * vec3(sin(back * 11. - time * 2.), cos(back * 9. - time * 1.6), sin(back * 7.));
          float bead = .016 + .014 * pow(abs(sin(back * 27.)), .6);
          at += bead * vec3(cos(p.y), sin(p.y), 0.);
          shade = step(back, (bubble + 1.45) * .75) * (.8 + .8 * exp(-back * 9.));
          y = clamp(y, -1.2, 1.2);
        } else {
          float open = exp(-pow((y - bubble) / .27, 2.));
          vec3 one = strand(y, 0., out1), two = strand(y, 1., out2);
          if (tag < 35.5) {
            vec3 side = tag < 34.5 ? out1 : out2, along = normalize(vec3(side.z * 2.1, 1., -side.x * 2.1)), n;
            n = cos(p.y) * side + sin(p.y) * cross(along, side);
            float bead = fract(y / .116) * 2. - 1.;
            at = (tag < 34.5 ? one : two) + side * open * .2 + n * (.02 + .036 * sqrt(max(0., 1. - bead * bead * 1.3)));
            shade = step(0., n.z) * (.15 + 1.1 * max(0., dot(n, vec3(-.45, .55, .70))) + .5 * pow(1. - abs(n.z), 3.)) + .5 * open;
          } else {
            vec3 across = two - one;
            at = one + across * p.z + p.y * normalize(cross(across, vec3(0., 1., 0.)));
            if (tag > 43.5) shade = 1.6 * (1. - smoothstep(.1, .5, open));
            else { at += (tag < 39.5 ? out1 : out2) * open * .2; shade = .75 + .9 * open; }
          }
        }
        float roll = -.32;
        at.xy = mat2(cos(roll), sin(roll), -sin(roll), cos(roll)) * at.xy;
        at = at * .78 - vec3(0., .08, 0.);
        vec4 put = project(at, size, glow);
        size *= .72; glow *= shade * smoothstep(1.45, 1.15, abs(y));
        return put;
      }
      if (tag >= 14.) {
        // Trivial insulator, then gapless cones, then a Chern insulator whose edge modes cross the gap.
        float c = fract(time / 16.), trivial = 1. - smoothstep(.10, .30, c) + smoothstep(.96, 1., c);
        float chern = smoothstep(.38, .56, c) * (1. - smoothstep(.90, .95, c)), e;
        if (tag > 15.5) {
          float way = tag == 16. ? 1. : -1.;
          e = way * .5 * chern * sin(p.x) + p.y;
          boost = chern * (.7 + 1.6 * pow(.5 + .5 * sin(p.x * 3. - way * time * 4.), 4.));
        } else {
          float mass = .5 * trivial + .5 * chern * sin(p.x);
          e = length(vec3(1. - cos(p.x) - cos(p.z), sin(p.z), mass)) * (tag == 14. ? 1. : -1.);
          boost = .3 + .7 * exp(-2.5 * abs(e));
        }
        vec4 at = solid(vec3(p.x * .42, e * .46, p.z * .5), .45, .2, size, glow);
        glow *= boost;
        return at;
      }
      if (tag == 1. || tag == 2.) boost = .2 + .4 * (.5 + .5 * sin(time * 1.6 + (tag - 1.) * 3.1416));
      else if (tag == 3.) boost = .35;
      else if (tag == 4. || tag == 8.) {
        float c = fract(time / 9.) * 2.6 - 1.3, done = step(p.y, c);
        boost = tag == 4. ? mix(.15, .9, done) : done * (.7 + 2.5 * exp(-(c - p.y) * 12.));
      }
      vec4 at = solid(p.xyz, tag == 4. || tag == 8. ? .3 : 1., .38, size, glow);
      glow *= boost;
      return at;
    }

    void main() {
      float k = clamp(morph * 1.6 - seed * .6, 0., 1.);
      k = k * k * (3. - 2. * k);
      float sa, sb, ga, gb;
      vec3 la, ha, lb, hb;
      vec4 pa = place(a, flatA, sa, ga, la, ha), pb = place(b, flatB, sb, gb, lb, hb);
      gl_Position = mix(pa, pb, k);
      gl_PointSize = clamp(mix(sa, sb, k) * height / gl_Position.w, 1.5, 64.);
      squash = mix(mix(1., .55, flatA), mix(1., .55, flatB), k);
      light = mix(ga, gb, k);
      low = mix(la, lb, k); high = mix(ha, hb, k);
    }`;

  const fragment = `
    precision mediump float;
    varying float light, squash;
    varying vec3 low, high;
    void main() {
      vec2 p = abs(gl_PointCoord * 2. - 1.), box = vec2(.9, .9 * squash);
      float r = .55 * squash;
      float d = length(max(p - box + r, 0.)) - r;
      float alpha = (1. - smoothstep(-.12, .04, d)) * light;
      if (alpha < .01) discard;
      gl_FragColor = vec4(mix(low, high, clamp(light, 0., 1.)), alpha);
    }`;

  const program = gl.createProgram();
  for (const [type, source] of [[gl.VERTEX_SHADER, vertex], [gl.FRAGMENT_SHADER, fragment]]) {
    const shader = gl.createShader(type);
    gl.shaderSource(shader, source);
    gl.compileShader(shader);
    if (!gl.getShaderParameter(shader, gl.COMPILE_STATUS)) return console.error(gl.getShaderInfoLog(shader));
    gl.attachShader(program, shader);
  }
  gl.linkProgram(program);
  gl.useProgram(program);
  gl.enable(gl.BLEND);
  gl.blendFunc(gl.SRC_ALPHA, gl.ONE);
  gl.clearColor(7 / 255, 11 / 255, 9 / 255, 1);

  const buffer = data => {
    const b = gl.createBuffer();
    gl.bindBuffer(gl.ARRAY_BUFFER, b);
    gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(data), gl.STATIC_DRAW);
    return b;
  };
  const attribute = (name, b, size) => {
    const at = gl.getAttribLocation(program, name);
    gl.bindBuffer(gl.ARRAY_BUFFER, b);
    gl.enableVertexAttribArray(at);
    gl.vertexAttribPointer(at, size, gl.FLOAT, false, 0, 0);
  };
  const uniform = name => gl.getUniformLocation(program, name);
  const u = Object.fromEntries(['time', 'morph', 'flatA', 'flatB', 'height', 'narrow', 'pointer', 'view'].map(n => [n, uniform(n)]));

  const clouds = {};
  for (const [name, point] of Object.entries(shapes)) {
    clouds[name] = buffer(Array.from({ length: N }, (_, i) => { const p = point(i); return p.length < 4 ? [...p, 0] : p; }).flat());
  }
  attribute('seed', buffer(Array.from({ length: N }, () => Math.random())), 1);

  let from = 'wave', to = 'wave', morph = 1, last = 0, time = 0;
  const pointer = [-9, 0];
  const still = matchMedia('(prefers-reduced-motion: reduce)');
  const sections = [...document.querySelectorAll('[data-shape]')];
  const links = [...document.querySelectorAll('#nav a, #field-drawer a')];
  const formulas = [...document.querySelectorAll('.formula')];

  function resize() {
    const ratio = Math.min(devicePixelRatio || 1, 2);
    canvas.width = innerWidth * ratio;
    canvas.height = innerHeight * ratio;
    gl.viewport(0, 0, canvas.width, canvas.height);
    gl.uniform1f(u.height, canvas.height);
    gl.uniform1f(u.narrow, innerWidth <= 800 ? 1 : 0);
    gl.uniform2f(u.view, innerWidth / innerHeight, 1);
  }

  // The section crossing the middle of the screen decides the shape.
  function wanted() {
    let name = 'wave';
    for (const s of sections) if (s.getBoundingClientRect().top < innerHeight * .55) name = s.dataset.shape;
    return name;
  }

  function frame(now) {
    const dt = Math.min((now - last) / 1000, .2);
    last = now;
    if (!still.matches) time += dt;
    morph = still.matches ? 1 : Math.min(1, morph + dt / 1.3);

    const next = wanted();
    if (morph === 1 && next !== to) {
      from = to; to = next; morph = still.matches ? 1 : 0;
    }
    links.forEach(a => a.classList.toggle('on', a.hash === '#' + next));
    formulas.forEach(f => f.classList.toggle('on', to === f.dataset.for && morph === 1));

    attribute('a', clouds[from], 4);
    attribute('b', clouds[to], 4);
    gl.uniform1f(u.time, time);
    gl.uniform1f(u.morph, morph);
    gl.uniform1f(u.flatA, from === 'wave' ? 1 : 0);
    gl.uniform1f(u.flatB, to === 'wave' ? 1 : 0);
    gl.uniform2f(u.pointer, ...pointer);
    gl.clear(gl.COLOR_BUFFER_BIT);
    gl.drawArrays(gl.POINTS, 0, N);
    requestAnimationFrame(frame);
  }

  addEventListener('resize', resize);
  addEventListener('pointermove', e => {
    pointer[0] = e.clientX / innerWidth * 2 - 1;
    pointer[1] = 1 - e.clientY / innerHeight * 2;
  });
  resize();
  requestAnimationFrame(frame);
})();
