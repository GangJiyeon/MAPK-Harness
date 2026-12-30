(() => {
  const el = id => document.getElementById(id);
  const ic = Number(document.querySelector('.sim').dataset.ic);
  const plot = el('erkPlot'), dose = el('dose'), mek = el('mek');
  let data, timer, request;

  function draw() {
    if (!data) return;
    const w = plot.clientWidth, h = plot.clientHeight;
    const x = minutes => 36 + minutes / 120 * (w - 56);
    const y = value => h - 32 - value / 300 * (h - 62);
    let svg = '<g font-size="12" fill="#596883"><text x="3" y="13">ERK-PP (nM)</text>';
    for (let v=0; v<=300; v+=75) {
      svg += `<path d="M36 ${y(v)} H${w-20}" stroke="#dbe3f3"/><text x="29" y="${y(v)+4}" text-anchor="end">${v}</text>`;
    }
    for (let m=0; m<=120; m+=w<460?30:15) {
      svg += `<text x="${x(m)}" y="${h-12}" text-anchor="middle">${m}분</text>`;
    }
    const points = series => series.values.map((v,i) =>
      x(i*data.step_s/60).toFixed(2)+','+y(v).toFixed(2)).join(' ');
    plot.innerHTML = svg + `</g><g fill="none" stroke-linejoin="round">
      <polyline points="${points(data.control)}" stroke="#77879f" stroke-width="2" stroke-dasharray="6 4"/>
      <polyline points="${points(data.treated)}" stroke="#355bd9" stroke-width="2.5"/></g>`;
  }

  function update() {
    clearTimeout(timer);
    request?.abort();
    const controller = new AbortController();
    request = controller;
    const scale = mek.value/100;
    const ratio = dose.value == 0 ? 0 : 10**(dose.value/50-1);
    const concentration = ic*ratio;
    el('doseLabel').textContent = Number(concentration.toPrecision(4))+' nM · '+Number(ratio.toPrecision(3))+'×';
    el('mekLabel').textContent = Math.round(300*scale)+' nM · '+scale+'×';
    dose.setAttribute('aria-valuetext',el('doseLabel').textContent);
    mek.setAttribute('aria-valuetext',el('mekLabel').textContent);
    el('simStatus').textContent = '계산 중…';
    el('plotArea').style.opacity = '.4';
    timer = setTimeout(async () => {
      try {
        const response = await fetch('/api/simulate',{
          method:'POST', headers:{'Content-Type':'application/json'}, signal:controller.signal,
          body:JSON.stringify({dose_nM:concentration, ic50_nM:ic, mek_scale:scale})
        });
        const result = await response.json();
        if (controller.signal.aborted) return;
        if (!response.ok) throw new Error(result.error);
        data = result;
        el('plotArea').hidden = false;
        el('plotArea').style.opacity = '1';
        draw();
        el('simPeak').textContent = data.treated.peak.toFixed(2)+' nM';
        el('simTime').textContent = (data.treated.peak_s/60).toFixed(2)+'분';
        el('simAuc').textContent = (100*data.auc_reduction).toFixed(1)+'%';
        el('simStatus').textContent = ratio === 0 ? '농도 0 nM · 두 곡선이 일치합니다.' :
          '상위 활성화 속도 계수 '+(100*data.drive).toFixed(1)+'% · 5초 간격 계산';
      } catch (err) {
        if (controller.signal.aborted) return;
        el('plotArea').hidden = true;
        el('simStatus').textContent = '계산 실패 · '+err.message;
      }
    }, 160);
  }
  dose.oninput = mek.oninput = update;
  el('simReset').onclick = () => { dose.value=50; mek.value=100; update(); };
  new ResizeObserver(draw).observe(plot);
  update();
})();
