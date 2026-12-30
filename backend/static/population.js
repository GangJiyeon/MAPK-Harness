(() => {
  const get = id => document.getElementById(id);
  const form = get('populationForm');
  const scene = new window.PopulationScene();
  let result, revision = 0, view = 'population';
  function setView(next) {
    view = next;
    get('populationGroupView').hidden = view !== 'population';
    get('populationInsideView').hidden = view !== 'inside';
    get('populationViewTitle').textContent = view === 'population' ? '가상 세포 집단' : '선택한 세포의 MAPK 신호';
    document.querySelectorAll('[data-pop-view]').forEach(button => button.setAttribute('aria-pressed', String(button.dataset.popView === view)));
    scene.draw();
  }
  function clearResult() {
    result = undefined; scene.clear();
    get('results').hidden = true; get('populationEmpty').hidden = false;
    get('populationReport').hidden = true; get('populationReport').open = false;
    get('populationOpenReport').disabled = true;
    get('populationQuickSummary').textContent = '계산 후 세포별 누적 활성 감소율을 요약합니다.';
    get('populationState').textContent = '계산 대기';
    get('populationState').dataset.state = 'idle';
  }
  document.querySelectorAll('[data-pop-view]').forEach(button => button.addEventListener('click', () => setView(button.dataset.popView)));
  if (scene.renderer) scene.renderer.onSelect = index => {get('sceneCell').value=index;setView('inside');};
  form.addEventListener('input', () => {revision++;clearResult();get('runStatus').textContent='입력 조건이 변경됐습니다. 새 조건을 적용해 주세요.';});
  form.addEventListener('invalid', event => {revision++;clearResult();const details=event.target.closest('details');if(details)details.open=true;get('runStatus').textContent='입력 범위를 확인해 주세요.';}, true);
  get('populationOpenReport').addEventListener('click', () => {if(!result)return;get('populationReport').open=true;get('populationReport').scrollIntoView({behavior:'smooth',block:'start'});});
  get('numericCharts').addEventListener('toggle', () => draw());
  get('populationReport').addEventListener('toggle', () => draw());
  const colors = {control: '#77879f', treated: '#355bd9'};

  function setup(id, ymin, ymax, xmin, xmax, xlabel, ylabel) {
    const canvas = get(id), width = canvas.clientWidth, height = canvas.clientHeight;
    const ratio = window.devicePixelRatio || 1;
    canvas.width = width * ratio;
    canvas.height = height * ratio;
    const context = canvas.getContext('2d');
    context.scale(ratio, ratio);
    const x = value => 58 + (value - xmin) / (xmax - xmin) * (width - 78);
    const y = value => height - 44 - (value - ymin) / (ymax - ymin) * (height - 76);
    context.font = '12px system-ui';
    context.fillStyle = '#596883';
    context.fillText(ylabel, 6, 15);
    for (let i = 0; i <= 4; i++) {
      const value = ymin + i / 4 * (ymax - ymin);
      context.strokeStyle = '#e0e6f0';
      context.beginPath(); context.moveTo(x(xmin), y(value)); context.lineTo(x(xmax), y(value)); context.stroke();
      context.textAlign = 'right';
      context.fillText(value.toFixed(1), 51, y(value) + 4);
      const tick = xmin + i / 4 * (xmax - xmin);
      context.textAlign = 'center';
      context.fillText(Number(tick.toPrecision(4)), x(tick), height - 25);
    }
    context.fillText(xlabel, width / 2, height - 5);
    return {context, x, y};
  }

  function timeChart(id, population) {
    const {context: c, x, y} = setup(id, 0, 300, 0, 120, '시간 (분)', 'ERK-PP (nM)');
    for (const condition of ['control', 'treated']) {
      const series = population ? result[condition] : result.single[condition];
      if (population) {
        c.fillStyle = condition === 'control' ? '#77879f22' : '#355bd933';
        c.beginPath();
        series.p90.forEach((v, i) => i ? c.lineTo(x(result.time_s[i] / 60), y(v)) : c.moveTo(x(0), y(v)));
        for (let i = series.p10.length - 1; i >= 0; i--) c.lineTo(x(result.time_s[i] / 60), y(series.p10[i]));
        c.closePath(); c.fill();
      }
      c.strokeStyle = colors[condition]; c.lineWidth = 2;
      c.setLineDash(condition === 'control' ? [6, 4] : []);
      c.beginPath();
      (population ? series.median : series.values).forEach((v, i) =>
        i ? c.lineTo(x(result.time_s[i] / 60), y(v)) : c.moveTo(x(0), y(v)));
      c.stroke(); c.setLineDash([]);
    }
  }

  function draw() {
    if (!result || !get('singleChart').clientWidth) return;
    timeChart('singleChart', false);
    timeChart('populationChart', true);
    const cells = result.cells;
    const scales = cells.map(cell => cell.mek_total_nM);
    const values = cells.map(cell => 100 * cell.auc_reduction);
    const xmin = Math.min(...scales), xmax = Math.max(...scales);
    const ymin = Math.min(0, ...values), ymax = Math.max(0, ...values);
    const {context: c, x, y} = setup('responseChart', ymin - 2, ymax + 2,
      xmin - Math.max(1, (xmax - xmin) * .05), xmax + Math.max(1, (xmax - xmin) * .05),
      'MEK 총량 (nM)', 'AUC 감소율 (%)');
    c.fillStyle = '#355bd9aa';
    cells.forEach(cell => {c.beginPath(); c.arc(x(cell.mek_total_nM), y(100 * cell.auc_reduction), 3.5, 0, 2 * Math.PI); c.fill();});
  }

  const percent = value => (100 * value).toFixed(1) + '%';
  form.addEventListener('submit', async event => {
    event.preventDefault();
    const body = Object.fromEntries(new FormData(form));
    for (const name of ['dose_nM', 'ic50_nM', 'mek_scale', 'mek_min', 'mek_max', 'cells', 'seed']) body[name] = Number(body[name]);
    if (body.mek_min > body.mek_max) {
      clearResult();
      get('runStatus').textContent = 'MEK 하한은 상한 이하여야 합니다.';
      return;
    }
    const submittedRevision = revision;
    clearResult();
    get('runButton').disabled = true;
    get('populationState').textContent='계산 중';
    get('populationState').dataset.state='busy';
    get('runStatus').textContent = '계산 중…';
    get('results').hidden = true;
    result = undefined;
    scene.clear();
    try {
      const response = await fetch('/api/population', {method: 'POST', headers: {'Content-Type': 'application/json'}, body: JSON.stringify(body)});
      let data;
      try {data = await response.json();} catch {throw new Error('서버 응답을 읽지 못했습니다. 다시 실행해 주세요.');}
      if (submittedRevision !== revision) {get('runStatus').textContent='계산 중 입력이 바뀌었습니다. 새 조건을 적용해 주세요.';return;}
      if (!response.ok) throw new Error(data.error || '계산 실패');
      result = data;
      const input = result.inputs;
      get('resultTitle').textContent = input.label || '직접 입력 결과';
      const kinds = {assumed: '가정한 IC50', binding: '결합 실험 IC50 · 사용자 제공', cellular: '세포 실험 IC50 · 사용자 제공'};
      get('inputSummary').textContent = kinds[input.activity_kind] + ' ' + input.ic50_nM + ' nM · 약물 농도 ' + input.dose_nM +
        ' nM · 상류 활성화 계수 ' + result.drive.toPrecision(4) + ' · 시드 ' + input.seed +
        ' · 출처 ' + (input.source || '미기재') + ' · 출처 진위 미검증';
      get('singleSummary').textContent = 'MEK ' + (300 * input.mek_scale).toFixed(1) + ' nM · 처리 최대 ERK-PP ' +
        result.single.treated.peak.toFixed(2) + ' nM · 누적 활성 감소율 ' + percent(result.single.auc_reduction);
      get('populationSummary').textContent = input.cells + '개 가상 세포 · 누적 활성 감소율 중앙값 ' +
        percent(result.auc_reduction.median) + ' · 10~90백분위 ' + percent(result.auc_reduction.p10) + ' ~ ' + percent(result.auc_reduction.p90);
      get('numericalStatus').textContent = result.numerical_checks;
      get('assumptionList').replaceChildren(...result.assumptions.map(text => {
        const item = document.createElement('li'); item.textContent = text; return item;
      }));
      get('cellRows').replaceChildren(...result.cells.map(cell => {
        const row = document.createElement('tr');
        for (const text of [cell.cell, cell.mek_total_nM.toFixed(2), cell.peak_nM.toFixed(2), (100 * cell.auc_reduction).toFixed(2)]) {
          const td = document.createElement('td'); td.textContent = text; row.append(td);
        }
        return row;
      }));
      get('results').hidden = false;
      get('populationEmpty').hidden = true;
      get('populationReport').hidden = false;
      get('populationOpenReport').disabled = false;
      get('populationQuickSummary').textContent = input.cells + '개 세포 · 감소율 중앙값 ' + percent(result.auc_reduction.median) + ' · 10~90백분위 ' + percent(result.auc_reduction.p10) + ' ~ ' + percent(result.auc_reduction.p90);
      get('populationState').textContent='계산 완료';get('populationState').dataset.state='ready';
      setView('population');
      scene.setResult(result);
      get('populationObservation').scrollIntoView({behavior:window.matchMedia('(prefers-reduced-motion: reduce)').matches?'auto':'smooth',block:'start'});
      draw();
      get('runStatus').textContent = '계산 완료 · ' + input.cells + '개 가상 세포의 짝지은 조건 비교';
    } catch (error) {
      clearResult();
      if (submittedRevision !== revision) {get('runStatus').textContent='계산 중 입력이 바뀌었습니다. 새 조건을 적용해 주세요.';return;}
      get('populationState').textContent='계산 실패';get('populationState').dataset.state='error';
      get('runStatus').textContent = '계산 실패 · ' + (error instanceof TypeError ? '서버에 연결할 수 없습니다. 다시 시도해 주세요.' : error.message);
    } finally {
      get('runButton').disabled = false;
    }
  });
  get('downloadResult').onclick = () => {
    if (!result) return;
    const url = URL.createObjectURL(new Blob([JSON.stringify(result, null, 2)], {type: 'application/json'}));
    const link = document.createElement('a');
    link.href = url; link.download = 'mapk-population.json'; link.click();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  };
  new ResizeObserver(draw).observe(get('singleChart'));
})();
