(() => {
  'use strict';
  const get = id => document.getElementById(id);
  const tabs = [...document.querySelectorAll('[data-workspace-view]')];
  let view = 'population', result, molecule = get('ssaForm').dataset.mode === 'g12d', busy = false, failed = false, journey;
  const titles = {binding:'입력한 G12D 화합물 구조', population:'가상 집단의 신호 활성', inside:'선택한 세포의 MAPK 신호'};
  function render() {
    const binding = view === 'binding' && molecule;
    const response = view !== 'binding' && Boolean(result);
    get('workspaceTitle').textContent = titles[view];
    get('workspaceBackToPopulation').hidden = view === 'population';
    get('workspaceViewHint').textContent = view === 'inside' ? '선택한 세포 · 같은 시각의 신호 비교'
      : view === 'binding' ? '입력 구조 상세' : result ? '세포를 클릭하면 내부 신호를 볼 수 있습니다.' : '계산 후 세포를 선택해 보세요.';
    get('workspaceInspectMolecule').disabled = busy || !result;
    get('molecularCase').hidden = !binding;
    get('ssaResults').hidden = !response;
    get('workspacePopulation').hidden = view !== 'population';
    get('workspaceInside').hidden = view !== 'inside';
    get('workspaceEmpty').hidden = binding || response;
    tabs.forEach(button => button.setAttribute('aria-pressed', String(button.dataset.workspaceView === view)));
    const label = get('ssaForm').elements.label.value || '입력 시나리오';
    get('workspaceSelection').textContent = label + (result ? ` · ${result.inputs.dose_nM} nM` : ' · 입력 조건 검토');
    get('workspaceState').textContent = busy ? '계산 중' : failed ? '계산 실패' : binding ? '입력 분자 구조' : result ? '계산 완료' : '계산 대기';
    get('workspaceState').dataset.state = busy ? 'busy' : failed ? 'error' : result ? 'ready' : 'idle';
    get('workspaceEmptyTitle').textContent = failed ? '조건을 확인하고 다시 실행해 주세요.' : busy ? '반응을 계산하고 있습니다.' : view === 'binding' ? '분자 사례를 선택해 주세요.' : '실험 조건을 적용해 주세요.';
    get('workspaceEmptyText').textContent = failed ? '오른쪽의 실패 안내를 확인해 주세요. 이전 계산 결과는 표시하지 않습니다.' : busy ? '계산이 끝나면 같은 집단의 처리 전후 반응을 표시합니다.' : view === 'binding' ? 'G12D 기본 계산을 실행하면 입력 화합물의 구조를 볼 수 있습니다.' : '오른쪽에서 약물과 투여 조건을 선택한 뒤 계산을 적용하면 이곳에서 변화를 관찰할 수 있습니다.';
    get('workspaceExplanation').textContent = view === 'binding'
      ? '현재 입력 분자의 구조입니다. 펼쳐 보는 MRTX1133 국소 VQE 사례는 별도 대표 계산이며 신호 입력으로 환산하지 않습니다.'
      : view === 'inside' ? '같은 가상 세포·같은 시각의 순간 활성을 비교합니다. 약물 없는 조건도 상류 자극을 유지하며 진동합니다. 누적 감소율과 구분해 주세요.'
      : '색은 선택한 시각의 ERK 활성입니다. 누적 감소율과 다른 지표이며, 세포 사멸이나 치료 효과를 뜻하지 않습니다.';
    if (binding) window.MapkMolecular?.draw();
    if (response) journey?.draw();
  }
  function setView(next) {
    if (!(next in titles)) return;
    view = next;
    if (view === 'binding') journey?.stop();
    render();
  }
  function selectButtons() {
    const label = get('ssaForm').elements.label.value;
    document.querySelectorAll('[data-example-ic50]').forEach(button => button.setAttribute('aria-pressed', String(label === button.dataset.exampleLabel)));
    get('chooseSotorasib')?.setAttribute('aria-pressed', String(molecule));
  }
  window.MapkWorkspace = {
    attachJourney(value) {journey = value;},
    invalidate() {
      result = undefined; failed = false; view = 'population';
      get('ssaReport').hidden = true; get('ssaReport').open = false;
      get('workspaceMetrics').hidden = true;
      get('workspaceInspectCell').disabled = true; get('workspaceOpenReport').disabled = true;
      get('workspaceSummary').textContent = '계산 후 누적 신호 변화와 두 조건의 반응 차이를 확인합니다.';
      render(); selectButtons();
    },
    ready(data) {
      result = data; failed = false;
      get('ssaReport').hidden = false;
      get('workspaceMetrics').hidden = false;
      get('workspaceInspectCell').disabled = false; get('workspaceOpenReport').disabled = false;
      const sd=value=>value>0&&value<.01?'<0.01':value.toFixed(2);
      get('workspaceProtein').textContent = sd(100 * data.response_comparison.protein.sd);
      get('workspaceReaction').textContent = sd(100 * data.response_comparison.reaction.sd);
      const reduction=data.response_comparison.ode_reduction;
      get('workspaceReduction').textContent=`${Math.abs(100*reduction).toFixed(2)}% ${reduction>=0?'감소':'증가'}`;
      get('workspaceReductionCaption').textContent=`${data.inputs.duration_min}분 누적 ERK 활성 · 약물 없는 ODE 대비`;
      get('workspaceSummary').textContent = 'MEK 양 차이(외재적 변동의 예시)와 반응 사건의 우연성(내재적 변동)을 모형 안에서 따로 비교합니다. 수치는 감소율의 퍼짐이며 실제 원인의 기여율은 아닙니다.';
      setView('population');
    },
    setBusy(value) {busy = value; render();},
    fail() {failed = true; render();},
    selectMolecule() {molecule = true; selectButtons(); setView('binding');},
    selectScenario() {molecule = false; selectButtons(); if (view === 'binding') view = 'population'; render();},
    setView
  };
  tabs.forEach(button => button.addEventListener('click', () => setView(button.dataset.workspaceView)));
  get('workspaceInspectCell').addEventListener('click', () => {
    if (!result) return;
    if (journey?.inspectCell) journey.inspectCell(Number(get('journeyCell').value));
    else {setView('inside'); get('journeyCell').focus();}
    if (window.matchMedia('(max-width: 900px)').matches) get('observation').scrollIntoView({behavior:'smooth', block:'start'});
  });
  get('workspaceBackToPopulation').addEventListener('click',()=>setView('population'));
  get('workspaceInspectMolecule').addEventListener('click',()=>{
    if(!result||busy)return;
    setView('binding');
    if(window.matchMedia('(max-width: 900px)').matches)get('observation').scrollIntoView({behavior:window.matchMedia('(prefers-reduced-motion: reduce)').matches?'auto':'smooth',block:'start'});
  });
  get('workspaceOpenReport').addEventListener('click', () => {
    if (!result) return;
    get('ssaReport').open = true;
    get('ssaReport').scrollIntoView({behavior:window.matchMedia('(prefers-reduced-motion: reduce)').matches ? 'auto' : 'smooth', block:'start'});
  });
  render();
})();
