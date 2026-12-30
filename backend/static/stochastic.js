(() => {
  'use strict';
  const get = id => document.getElementById(id);
  let result;
  let revision = 0;
  const journey = new window.DrugJourney();
  window.MapkWorkspace?.attachJourney(journey);
  const presetButtons = [...document.querySelectorAll('[data-example-ic50]')];
  const setBusy = busy => {
    get('ssaRun').disabled = busy;
    const molecularChoice = get('chooseSotorasib');
    if (molecularChoice) molecularChoice.disabled = busy;
    presetButtons.forEach(button => button.disabled = busy);
    get('ssaForm').setAttribute('aria-busy', String(busy));
    window.MapkWorkspace?.setBusy(busy);
  };
  const clearResult = () => {
    result = undefined;
    window.MapkFollowup?.invalidate();
    window.MapkSeries?.invalidate();
    journey.clear();
    get('ssaResults').hidden = true;
    window.MapkWorkspace?.invalidate();
  };
  const percent = value => (100 * value).toFixed(1) + '%';
  function explain(data) {
    const input = data.inputs, comparison = data.response_comparison;
    const protein = comparison.protein.sd * 100, reaction = comparison.reaction.sd * 100;
    get('ssaZeroDoseNote').hidden = input.dose_nM !== 0;
    get('ssaRunNarrative').textContent = `${input.label || '이번 시나리오'}의 입력으로 ${input.duration_min}분을 계산했습니다. 같은 초기 조건의 ODE와 ${input.repeats}회 Gillespie 반복을 비교합니다. 약물 없는 대조 조건도 상류 자극을 유지하므로 신호가 진동합니다.`;
    get('ssaDrugStep').textContent = data.activity_prediction
      ? `AGS3시간 pERK IC50 예측 ${data.activity_prediction.cellular_ic50_nM.toPrecision(4)} nM · 농도 ${input.dose_nM} nM`
      : `IC50 ${input.ic50_nM} nM · 농도 ${input.dose_nM} nM`;
    get('ssaDriveStep').textContent = `활성화 속도 ${percent(data.drive)} 유지${data.activity_bridge?' · 배율1·기울기1 가정':''}`;
    get('ssaCalculationStep').textContent = `ODE 1개 기준 · 확률 반응 ${input.repeats}회`;
    get('ssaProteinSd').textContent = protein.toFixed(2);
    get('ssaReactionSd').textContent = reaction.toFixed(2);
    const maximum = Math.max(protein, reaction);
    get('ssaProteinBar').style.width = maximum ? (100 * protein / maximum) + '%' : '0%';
    get('ssaReactionBar').style.width = maximum ? (100 * reaction / maximum) + '%' : '0%';
    get('ssaProteinDetail').textContent = `MEK ${comparison.mek_min}~${comparison.mek_max}배 안의 8개 수준 · 각 수준의 무처리와 비교`;
    get('ssaReactionDetail').textContent = `MEK ${input.mek_scale}배 고정 · ${input.repeats}회 반복 · 평균 감소율 ${percent(comparison.reaction.mean)}`;
    const ranking = Math.max(protein, reaction) < .005
      ? '이번 표시 자릿수에서는 두 실험 모두 흔들림이 매우 작게 나타났습니다.'
      : protein === reaction ? '이번 계산에서 두 실험의 흔들림이 같게 나타났습니다.'
      : `이번 계산에서는 ${reaction > protein ? '반응의 우연성' : 'MEK 양 차이'} 쪽의 흔들림이 더 크게 나타났습니다.`;
    get('ssaInterpretation').textContent = `${ranking} 기준 MEK의 구간 누적 ODE 감소율은 ${percent(comparison.ode_reduction)}입니다. 이 순위는 현재 범위·시스템 크기·반복 수에서의 관찰이며 통계적 유의성이나 실제 세포의 원인 순위를 뜻하지 않습니다.`;
  }
  function setup(id, maxX, maxY, xLabel, yLabel, minY = 0) {
    const canvas = get(id), width = canvas.clientWidth, height = canvas.clientHeight;
    if (!width) return null;
    const ratio = window.devicePixelRatio || 1;
    canvas.width = width * ratio; canvas.height = height * ratio;
    const c = canvas.getContext('2d'); c.scale(ratio, ratio);
    const x = v => 72 + v / maxX * (width - 94);
    const y = v => height - 42 - (v - minY) / (maxY - minY) * (height - 74);
    c.font = '11px system-ui'; c.fillStyle = '#596883';
    c.fillText(yLabel, 4, 15);
    for (let i = 0; i <= 4; i++) {
      const v = minY + i / 4 * (maxY - minY);
      c.strokeStyle = '#e0e6f0'; c.beginPath(); c.moveTo(x(0), y(v)); c.lineTo(x(maxX), y(v)); c.stroke();
      c.textAlign = 'right'; c.fillText(Number(v.toPrecision(3)), 65, y(v) + 4);
      c.textAlign = 'center'; c.fillText(Number((i / 4 * maxX).toPrecision(3)), x(i / 4 * maxX), height - 22);
    }
    c.fillText(xLabel, width / 2, height - 3);
    return {c, x, y};
  }
  function network() {
    if (!result) return;
    const i = Number(get('ssaRepeat').value), t = Number(get('ssaTime').value);
    const states = result.trajectories[i].active_states;
    const initial = result.effective_initial_nM;
    const totals = [initial[0] + initial[1], initial[2] + initial[3] + initial[4], initial[5] + initial[6] + initial[7]];
    ['Mos', 'Mek', 'Erk'].forEach((name, j) => {
      const key = ['mos_p', 'mek_pp', 'erk_pp'][j];
      const fraction = states[key][t] / totals[j];
      const rgb = window.MapkSignalColor?.(fraction);
      get('ssa' + name).style.fill = rgb ? `rgb(${rgb.map(v => Math.round(v*255)).join(',')})` : `hsl(${215 - 175 * fraction} 75% ${93 - 24 * fraction}%)`;
      get('ssa' + name + 'Value').textContent = (fraction * 100).toFixed(1) + '%';
    });
    get('ssaTimeLabel').textContent = (result.visual_time_s[t] / 60).toFixed(1) + '분';
  }
  function draw() {
    if (!result) return;
    network();
    const total = result.effective_initial_nM.slice(5).reduce((a, b) => a + b, 0);
    const plot = setup('ssaChart', result.inputs.duration_min, total, '시간 (분)', 'ERK-PP (nM)');
    if (!plot) return;
    const {c, x, y} = plot, times = result.time_s;
    const line = (values, color, width, step) => {
      c.strokeStyle = color; c.lineWidth = width; c.beginPath();
      values.forEach((v, i) => {
        if (!i) c.moveTo(x(times[i] / 60), y(v));
        else { if (step) c.lineTo(x(times[i] / 60), y(values[i - 1])); c.lineTo(x(times[i] / 60), y(v)); }
      }); c.stroke();
    };
    c.fillStyle = '#486ce225'; c.beginPath();
    result.ssa.p90.forEach((v, i) => i ? c.lineTo(x(times[i] / 60), y(v)) : c.moveTo(x(0), y(v)));
    for (let i = times.length - 1; i >= 0; i--) c.lineTo(x(times[i] / 60), y(result.ssa.p10[i]));
    c.closePath(); c.fill();
    result.trajectories.forEach(r => line(r.values, '#486ce21c', 1, true));
    line(result.ssa.mean, '#486ce2', 2, true);
    line(result.ode.values, '#283e69', 2, false);
    line(result.trajectories[Number(get('ssaRepeat').value)].values, '#d78b32', 1.5, true);
    const values = result.trajectories.map(r => r.sampled_auc / 60);
    const ode = result.ode.auc / 60;
    const low = Math.min(ode, ...values), high = Math.max(ode, ...values);
    const pad = Math.max(1, (high - low) * .15);
    const q = setup('ssaAucChart', values.length, high + pad, '반복 번호', 'AUC (nM·분)', Math.max(0, low - pad));
    q.c.strokeStyle = '#283e69'; q.c.setLineDash([6, 4]); q.c.beginPath(); q.c.moveTo(q.x(0), q.y(ode)); q.c.lineTo(q.x(values.length), q.y(ode)); q.c.stroke(); q.c.setLineDash([]);
    q.c.fillStyle = '#486ce2';
    values.forEach((v, i) => {q.c.beginPath(); q.c.arc(q.x(i + 1), q.y(v), 3.5, 0, 2 * Math.PI); q.c.fill();});
  }
  function renderResult(data) {
      result = data;
      window.MapkSeries?.ready(data);
      const kinds = {assumed: '가정한 활성값', binding: '사용자 제공 결합 실험값', cellular: '사용자 제공 세포 실험값'};
      const activityDescription = data.activity_prediction?.endpoint==='cellular_pERK_IC50'
        ? 'RF 세포 pERK 활성 추정 · 신호 연결 가정'
        : data.inputs.source.startsWith('RF') ? 'RF 활성 추정 · 신호 연결 가정' : kinds[data.inputs.activity_kind];
      get('ssaInputSummary').textContent = `${activityDescription} · 출처 ${data.inputs.source || '미기재'} (진위 미검증) · Ω ${data.inputs.omega} · 시드 ${data.inputs.seed} · 환산 부피 ${data.equivalent_volume_fL.toPrecision(4)} fL (실제 세포 추정 아님)`;
      explain(data);
      get('ssaRepeat').replaceChildren(...data.trajectories.map((r, i) => {
        const option = document.createElement('option'); option.value = i; option.textContent = r.repeat + '회'; return option;
      }));
      get('ssaTime').max = data.visual_time_s.length - 1; get('ssaTime').value = 0;
      const stats = [
        [Number((data.ode.auc / 60).toFixed(1)), 'ODE AUC · nM·분'],
        [Number((data.sampled_auc.mean / 60).toFixed(1)), 'Gillespie 평균 AUC · nM·분'],
        [Number((data.sampled_auc.mcse / 60).toFixed(1)), '평균 AUC의 MCSE · nM·분']
      ];
      get('ssaStats').replaceChildren(...stats.map(([value, label]) => {
        const box = document.createElement('div'), b = document.createElement('b'), small = document.createElement('small');
        b.textContent = value; small.textContent = label; box.append(b, small); return box;
      }));
      get('ssaChecks').textContent = data.numerical_checks;
      get('ssaAssumptions').replaceChildren(...[...data.assumptions, ...data.response_comparison.limitations].map(text => {const li = document.createElement('li'); li.textContent = text; return li;}));
      get('ssaInitialRows').replaceChildren(...data.species.map((name, i) => {
        const row = document.createElement('tr');
        [name, data.requested_initial_nM[i], data.initial_counts[i], Number(data.effective_initial_nM[i].toFixed(4))].forEach(value => {
          const td = document.createElement('td'); td.textContent = value; row.append(td);
        }); return row;
      }));
      get('ssaResults').hidden = false; window.MapkWorkspace?.ready(data); draw(); journey.setResult(data);
      (get('observation') || get('ssaResults')).scrollIntoView({behavior: window.matchMedia('(prefers-reduced-motion: reduce)').matches ? 'auto' : 'smooth', block: 'start'});
      get('ssaStatus').textContent = `${data.computation.completed_repeats}회 완료 · ${data.computation.events.toLocaleString()}개 사건 · ${data.computation.elapsed_s}초`;
  }
  window.MapkFollowup?.attachView(renderResult);
  get('ssaForm').addEventListener('input', () => {
    revision++;
    clearResult();
    get('ssaStatus').textContent = '입력 조건이 변경됐습니다. 다시 실행하면 새 조건으로 비교합니다.';
  });
  // Native validation happens before submit, including controls inside details.
  get('ssaForm').addEventListener('invalid', event => {
    revision++;
    clearResult();
    const details = event.target.closest('details');
    if (details) details.open = true;
    get('ssaStatus').textContent = '입력 범위를 확인해 주세요. 오류가 있는 항목을 표시했습니다.';
  }, true);
  get('ssaForm').addEventListener('submit', async event => {
    event.preventDefault();
    const body = Object.fromEntries(new FormData(event.currentTarget));
    ['ic50_nM', 'dose_nM', 'mek_scale', 'mek_min', 'mek_max', 'omega', 'repeats', 'duration_min', 'seed'].forEach(k => body[k] = Number(body[k]));
    if (!(body.mek_min <= body.mek_scale && body.mek_scale <= body.mek_max)) {
      clearResult();
      get('ssaForm').querySelector('.advanced-settings').open = true;
      get('ssaForm').elements.mek_scale.focus();
      get('ssaStatus').textContent = '계산 설정에서 MEK 하한 ≤ 기준 배수 ≤ 상한으로 맞춰 주세요.';
      return;
    }
    const submittedRevision = revision;
    clearResult(); setBusy(true);
    get('ssaStatus').textContent = '반응 사건을 반복 계산하는 중… 큰 계에서는 더 오래 걸립니다.';
    try {
      const restricted = get('ssaForm').dataset?.mode === 'g12d';
      const submitted = restricted ? Object.fromEntries(Object.entries(body).filter(([k]) => !['ic50_nM','label','source','activity_kind'].includes(k))) : body;
      const response = await fetch(restricted ? '/api/g12d/experiment' : '/api/stochastic', {method: 'POST', headers: {'Content-Type': 'application/json'}, body: JSON.stringify(submitted)});
      let data;
      try { data = await response.json(); }
      catch { throw new Error('서버 응답을 읽지 못했습니다. 잠시 후 다시 실행해 주세요.'); }
      if (submittedRevision !== revision) {
        get('ssaStatus').textContent = '계산 중 입력이 바뀌었습니다. 새 조건으로 다시 실행해 주세요.';
        return;
      }
      if (!response.ok) throw new Error(data.error || '계산 실패');
      renderResult(data);
      window.MapkFollowup?.setBaseline(data);
    } catch (error) {
      clearResult();
      if (submittedRevision === revision) window.MapkWorkspace?.fail();
      get('ssaStatus').textContent = submittedRevision !== revision
        ? '계산 중 입력이 바뀌었습니다. 새 조건으로 다시 실행해 주세요.'
        : '계산 실패 · ' + (error instanceof TypeError
          ? '서버에 연결할 수 없습니다. 서버 상태를 확인한 뒤 다시 시도해 주세요.' : error.message);
    } finally { setBusy(false); }
  });
  get('ssaRepeat').addEventListener('change', draw);
  get('ssaTime').addEventListener('input', network);
  get('ssaNumericCharts').addEventListener('toggle', draw);
  get('ssaReport')?.addEventListener('toggle', draw);
  presetButtons.forEach(button => {
    button.addEventListener('click', () => {
      if (get('ssaRun').disabled) return;
      const form = get('ssaForm');
      form.elements.label.value = button.dataset.exampleLabel;
      form.elements.ic50_nM.value = button.dataset.exampleIc50;
      form.elements.activity_kind.value = 'assumed';
      form.elements.source.value = '기능 확인용 가정값 · 실제 약물 아님';
      form.dispatchEvent(new Event('input', {bubbles:true}));
      window.MapkWorkspace?.selectScenario();
    });
  });
  get('ssaDownload').addEventListener('click', () => {
    if (!result) return;
    const url = URL.createObjectURL(new Blob([JSON.stringify(result, null, 2)], {type: 'application/json'}));
    const link = document.createElement('a'); link.href = url; link.download = 'mapk-gillespie.json'; link.click();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  });
  new ResizeObserver(draw).observe(get('ssaChart'));
})();
