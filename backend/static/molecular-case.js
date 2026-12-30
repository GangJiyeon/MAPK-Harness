(() => {
  'use strict';
  const get = id => document.getElementById(id);
  const panel = get('molecularCase'), canvas = get('bindingCanvas');
  const context = canvas.getContext('2d');
  const data = JSON.parse(get('molecularData').textContent), structure = data.structure;
  const form = get('ssaForm');
  let yaw = -.3, pitch = .25, zoom = 1, hydrogen = false, drag;
  const colors = {C:'#52617b', H:'#b9c8db', N:'#5079e9', O:'#d66d80', S:'#d3a537', F:'#59a88f'};
  const center = [0, 1, 2].map(j => structure.xyz.reduce((sum, p) => sum + p[j], 0) / structure.xyz.length);
  const radius = Math.max(...structure.xyz.map(p => Math.hypot(...p.map((v, j) => v - center[j])))) + .8;
  function draw() {
    if (panel.hidden) return;
    if (!context) { get('bindingViewStatus').textContent = '구조 표시를 사용할 수 없습니다. 계산 결과와 구조 좌표 JSON은 계속 확인할 수 있습니다.'; return; }
    const w = canvas.clientWidth, h = canvas.clientHeight;
    if (!w || !h) return;
    const ratio = window.devicePixelRatio || 1;
    canvas.width = Math.round(w * ratio); canvas.height = Math.round(h * ratio);
    context.setTransform(ratio, 0, 0, ratio, 0, 0); context.clearRect(0, 0, w, h);
    const scale = Math.min(w, h) * .44 / radius * zoom;
    const points = structure.xyz.map(p => {
      const [x, y, z] = p.map((v, j) => v - center[j]);
      const xx = x * Math.cos(yaw) + z * Math.sin(yaw), zz = z * Math.cos(yaw) - x * Math.sin(yaw);
      return [w / 2 + xx * scale, h / 2 + (y * Math.cos(pitch) - zz * Math.sin(pitch)) * scale,
        y * Math.sin(pitch) + zz * Math.cos(pitch)];
    });
    const visible = i => hydrogen || structure.elements[i] !== 'H';
    const objects = points.flatMap((p, i) => visible(i) ? [{p, i, z:p[2]}] : []);
    for (const [a, b] of structure.bonds) {
      if (!visible(a) || !visible(b)) continue;
      const special = structure.bond_centers.includes(a) && structure.bond_centers.includes(b);
      for (let step = 0; step < 8; step++) {
        const fraction = step / 8, end = (step + 1) / 8;
        const p = points[a].map((v, j) => v + (points[b][j] - v) * fraction);
        const q = points[a].map((v, j) => v + (points[b][j] - v) * end);
        objects.push({p, q, z:(p[2] + q[2]) / 2 - .05, special});
      }
    }
    context.lineCap = 'round';
    for (const o of objects.sort((a, b) => a.z - b.z)) {
      const [x, y] = o.p;
      if (o.i === undefined) {
        context.strokeStyle = o.special ? '#b69032' : '#bbc8dd';
        context.lineWidth = Math.max(1.5, scale * (o.special ? .2 : .1));
        context.beginPath(); context.moveTo(x, y); context.lineTo(o.q[0], o.q[1]); context.stroke(); continue;
      }
      const symbol = structure.elements[o.i], r = Math.max(2, scale * (symbol === 'H' ? .16 : .29));
      const fill = context.createRadialGradient(x - r * .3, y - r * .4, 0, x, y, r);
      fill.addColorStop(0, '#fff'); fill.addColorStop(.5, colors[symbol] || '#888'); fill.addColorStop(1, '#69768d');
      context.fillStyle = fill; context.beginPath(); context.arc(x, y, r, 0, 2 * Math.PI); context.fill();
      if (structure.bond_centers.includes(o.i)) {
        context.strokeStyle = '#b88f31'; context.lineWidth = 2; context.beginPath(); context.arc(x, y, r + 4, 0, 2 * Math.PI); context.stroke();
        context.fillStyle = '#344362'; context.font = 'bold 12px system-ui'; context.fillText(symbol, x + r + 7, y - 5);
      }
    }
  }
  function setZoom(factor) { zoom = Math.max(.5, Math.min(3, zoom * factor)); draw(); }
  get('chooseSotorasib').addEventListener('click', () => {
    if (get('ssaRun').disabled) return;
    const fromG12D = form.elements.label.value.startsWith('G12D 예측값') || form.elements.source.value.startsWith('RF G');
    if (fromG12D) form.elements.ic50_nM.value = 10;
    form.elements.label.value = 'Sotorasib · 신호 억제 가정';
    form.elements.activity_kind.value = 'assumed';
    form.elements.source.value = fromG12D
      ? 'G12C 기본 가정 IC50 10 nM · 이전 G12D 예측값 미사용 · 전자 에너지에서 환산하지 않음'
      : 'G12C 분자 구조 사례와 별도인 사용자 가정 · 전자 에너지에서 환산하지 않음';
    form.dispatchEvent(new Event('input', {bubbles:true}));
    if (window.MapkWorkspace) window.MapkWorkspace.selectMolecule();
    else panel.hidden = false;
    draw();
    if (window.matchMedia('(max-width: 900px)').matches) panel.scrollIntoView({behavior:'smooth', block:'start'});
  });
  document.querySelectorAll('[data-example-ic50]').forEach(button => button.addEventListener('click', () => {panel.hidden = true; window.MapkWorkspace?.selectScenario();}));
  form.addEventListener('input', () => { if (!form.elements.label.value.startsWith('Sotorasib ·')) {panel.hidden = true; window.MapkWorkspace?.selectScenario();} });
  get('bindingReset').addEventListener('click', () => {yaw = -.3; pitch = .25; zoom = 1; draw();});
  get('bindingHydrogen').addEventListener('click', () => {
    hydrogen = !hydrogen; get('bindingHydrogen').setAttribute('aria-pressed', String(hydrogen)); draw();
  });
  canvas.addEventListener('pointerdown', e => {drag = {id:e.pointerId, x:e.clientX, y:e.clientY}; canvas.setPointerCapture(e.pointerId);});
  canvas.addEventListener('lostpointercapture', () => {drag = undefined;});
  canvas.addEventListener('pointermove', e => {
    if (!drag || drag.id !== e.pointerId) return;
    yaw += (e.clientX - drag.x) * .01; pitch += (e.clientY - drag.y) * .01;
    drag = {id:e.pointerId, x:e.clientX, y:e.clientY}; draw();
  });
  canvas.addEventListener('wheel', e => {e.preventDefault(); setZoom(Math.exp(-e.deltaY * .002));}, {passive:false});
  canvas.addEventListener('keydown', e => {
    const arrows = {ArrowLeft:[-.15,0], ArrowRight:[.15,0], ArrowUp:[0,-.15], ArrowDown:[0,.15]};
    if (arrows[e.key]) {yaw += arrows[e.key][0]; pitch += arrows[e.key][1]; draw();}
    else if (['+','=','-'].includes(e.key)) setZoom(e.key === '-' ? .85 : 1.15);
    else return;
    e.preventDefault();
  });
  window.MapkMolecular = {draw};
  new ResizeObserver(draw).observe(canvas);
})();
