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
      if (i >= 0) path.push([x / 22, (z - 25) / 22, y / 26]);
    }
    return path;
  })();

  const shapes = {
    // Flat grid. The vertex shader adds the waves.
    wave: i => [(i % COLS - COLS / 2 + .5) * .3, 0, Math.floor(i / COLS) * .3],

    // Torus, the surface behind the toric code.
    qi: i => {
      const u = (i % 160) / 160 * TAU, v = Math.floor(i / 160) / 90 * TAU;
      const r = .78 + .36 * Math.cos(v);
      return [r * Math.cos(u), .36 * Math.sin(v), r * Math.sin(u)];
    },

    // Crystal: a small cluster of particles on every lattice site.
    cm: i => {
      const s = i % 343, at = k => (k - 3) * .27;
      return [at(s % 7) + gauss(.04), at(Math.floor(s / 7) % 7) + gauss(.04), at(Math.floor(s / 49)) + gauss(.04)];
    },

    // Circular caps packed on a sphere.
    pk: i => {
      const caps = 72, c = fibonacci(i % caps, caps), k = Math.floor(i / caps) / (N / caps);
      const len = Math.hypot(c[0], c[2]), t = [c[2] / len, 0, -c[0] / len];
      const b = [c[1] * t[2], c[2] * t[0] - c[0] * t[2], -c[1] * t[0]];
      const r = .175 * Math.sqrt(k), a = Math.floor(i / caps) * 2.399963;
      const p = c.map((v, j) => v + r * (Math.cos(a) * t[j] + Math.sin(a) * b[j]));
      const m = 1.05 / Math.hypot(...p);
      return p.map(v => v * m);
    },

    // Lorenz attractor.
    dy: i => lorenz[i],

    // Gravitational well with a ring of light.
    fl: i => {
      const a = rand(TAU);
      if (i % 6 === 0) { const r = .42 + gauss(.03); return [r * Math.cos(a), .32 + gauss(.02), r * Math.sin(a)]; }
      const r = .16 + 1.15 * Math.floor(i / 120) / (N / 120), b = (i % 120) / 120 * TAU;
      return [r * Math.cos(b), .42 - .2 / r, r * Math.sin(b)];
    },

    // d orbital: two lobes and a ring.
    am: () => {
      for (;;) {
        const x = rand(1, -1), y = rand(1, -1), z = rand(1, -1), r = Math.hypot(x, y, z);
        const angular = Math.abs(1.5 * (y / r) ** 2 - .5) ** 2.5;
        const radial = Math.exp(-(((r - .58) / .2) ** 2));
        if (r < 1 && Math.random() < angular * radial) return [x * 1.3, y * 1.3, z * 1.3];
      }
    },

    // Double helix with rungs.
    bi: i => {
      const y = rand(1, -1), a = y * 6;
      if (i % 4) { const s = i % 2 ? 0 : Math.PI; return [.42 * Math.cos(a + s) + gauss(.05), y * 1.15, .42 * Math.sin(a + s) + gauss(.05)]; }
      const q = Math.round(y * 13) / 13, k = rand(.42, -.42);
      return [k * Math.cos(q * 6), q * 1.15, k * Math.sin(q * 6)];
    },
  };

  const vertex = `
    attribute vec3 a, b;
    attribute float seed;
    uniform float time, morph, flatA, flatB, height, narrow;
    uniform vec2 pointer, view;
    varying float light, squash;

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

    vec4 solid(vec3 p, out float size, out float glow) {
      float s = .9 * sin(time * .22) + pointer.x * .25 * step(-5., pointer.x), t = .38;
      p.xz = mat2(cos(s), sin(s), -sin(s), cos(s)) * p.xz;
      p.yz = mat2(cos(t), sin(t), -sin(t), cos(t)) * p.yz;
      p += .012 * sin(time * 1.3 + seed * 40. + p.yzx * 4.);
      float z = 3.4 - p.z;
      size = .019 * (.7 + .6 * seed) * mix(1., .6, narrow);
      glow = clamp(.5 + .45 * p.z, .1, 1.) * mix(1., .8, narrow);
      float zoom = mix(2.05, 1.4 * min(1., view.x * 1.7), narrow);
      return vec4(p.x * zoom / view.x + mix(.46, 0., narrow) * z, p.y * zoom + mix(0., .42, narrow) * z, 0., z);
    }

    vec4 place(vec3 p, float flatness, out float size, out float glow) {
      if (flatness > .5) return plane(p, size, glow);
      return solid(p, size, glow);
    }

    void main() {
      float k = clamp(morph * 1.6 - seed * .6, 0., 1.);
      k = k * k * (3. - 2. * k);
      float sa, sb, ga, gb;
      vec4 pa = place(a, flatA, sa, ga), pb = place(b, flatB, sb, gb);
      gl_Position = mix(pa, pb, k);
      gl_PointSize = clamp(mix(sa, sb, k) * height / gl_Position.w, 1.5, 64.);
      squash = mix(mix(1., .55, flatA), mix(1., .55, flatB), k);
      light = mix(ga, gb, k);
    }`;

  const fragment = `
    precision mediump float;
    varying float light, squash;
    void main() {
      vec2 p = abs(gl_PointCoord * 2. - 1.), box = vec2(.9, .9 * squash);
      float r = .55 * squash;
      float d = length(max(p - box + r, 0.)) - r;
      float alpha = (1. - smoothstep(-.12, .04, d)) * light;
      if (alpha < .01) discard;
      gl_FragColor = vec4(mix(vec3(0., .62, .22), vec3(.40, 1., .50), clamp(light, 0., 1.)), alpha);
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
  for (const [name, point] of Object.entries(shapes)) clouds[name] = buffer(Array.from({ length: N }, (_, i) => point(i)).flat());
  attribute('seed', buffer(Array.from({ length: N }, () => Math.random())), 1);

  let from = 'wave', to = 'wave', morph = 1, last = 0, time = 0;
  const pointer = [-9, 0];
  const still = matchMedia('(prefers-reduced-motion: reduce)');
  const sections = [...document.querySelectorAll('[data-shape]')];
  const links = [...document.querySelectorAll('#nav a')];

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

    attribute('a', clouds[from], 3);
    attribute('b', clouds[to], 3);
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
