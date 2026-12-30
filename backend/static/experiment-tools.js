(() => {
  'use strict';
  const get=id=>document.getElementById(id),form=get('ssaForm');
  const dialog=get('experimentToolDialog'),frame=get('experimentToolFrame');
  let kind, opener;
  const numeric=['ic50_nM','dose_nM','mek_scale','mek_min','mek_max','seed'];
  const isG12C=()=>form.elements.label.value.startsWith('Sotorasib ·');
  function scope() {
    get('openActivityTool').disabled=get('ssaRun').disabled || isG12C();
    get('activityToolScope').hidden=!isG12C();
    get('openPopulationTool').disabled=get('ssaRun').disabled;
  }
  function close() {dialog.close();frame.src='about:blank';opener?.focus();}
  function open(next,button) {
    if (get('ssaRun').disabled || (next==='activity' && isG12C())) return;
    kind=next;opener=button;
    get('experimentToolTitle').textContent=kind==='activity'?'분자 구조와 활성값 검토':'같은 조건의 집단 분포 상세 탐색';
    get('experimentToolNote').textContent=kind==='activity'
      ? 'G12D 생화학 예측 모델입니다. 결과를 가져오면 실측값이 아닌 가정 시나리오가 됩니다. Sotorasib G12C에는 사용할 수 없습니다.'
      : '본 실험의 활성값·농도·MEK 범위를 공유합니다. 이 상세 탐색은 ODE만 사용하며 반응의 우연성은 본 실험에서 비교합니다.';
    frame.src=kind==='activity'?'/?embed=1':'/simulation?embed=1';dialog.showModal();
  }
  frame.addEventListener('load', () => {
    if (kind!=='population' || !dialog.open || !frame.src.includes('/simulation')) return;
    frame.contentWindow.postMessage({type:'mapk:context',inputs:Object.fromEntries(new FormData(form))},window.location.origin);
  });
  window.addEventListener('message', event => {
    if (event.origin!==window.location.origin || event.source!==frame.contentWindow || !dialog.open) return;
    const data=event.data;
    if (data?.type==='mapk:activity' && kind==='activity') {
      if (isG12C() || data.variant!=='G12D' || !Number.isFinite(data.ic50_nM) || data.ic50_nM<=0 || data.ic50_nM>1e12) return;
      form.elements.ic50_nM.value=data.ic50_nM;
      form.elements.label.value='G12D 예측값 · 신호 억제 가정';
      form.elements.activity_kind.value='assumed';
      form.elements.source.value='RF G '+String(data.model||'').slice(0,30)+' G12D 생화학 예측 · 실측 아님 · 새 출처 일반화 취약';
      form.dispatchEvent(new Event('input',{bubbles:true}));window.MapkWorkspace.selectScenario();close();
      get('ssaStatus').textContent='예측값을 가정 입력으로 가져왔습니다. 농도와 조건을 확인한 뒤 적용하세요.';
    } else if (data?.type==='mapk:population-inputs' && kind==='population') {
      if (!data.inputs || typeof data.inputs!=='object') return;
      const inputs=data.inputs;
      if (!numeric.every(name=>typeof inputs[name]==='string' && inputs[name].trim()!=='' && Number.isFinite(Number(inputs[name])))) return;
      const n=Object.fromEntries(numeric.map(name=>[name,Number(inputs[name])]));
      if (!(n.ic50_nM>=1e-12 && n.ic50_nM<=1e12 && n.dose_nM>=0 && n.dose_nM<=1e12 &&
        [.5<=n.mek_scale && n.mek_scale<=2,.5<=n.mek_min && n.mek_min<=2,.5<=n.mek_max && n.mek_max<=2].every(Boolean) &&
        n.mek_min<=n.mek_scale && n.mek_scale<=n.mek_max && Number.isInteger(n.seed) && n.seed>=0 && n.seed<=4294967295)) {
        get('experimentToolNote').textContent='본 실험에 맞게 MEK 하한 ≤ 기준 배수 ≤ 상한과 입력 범위를 확인해 주세요.';return;
      }
      numeric.forEach(name=>{form.elements[name].value=n[name];});
      form.elements.activity_kind.value=['assumed','binding','cellular'].includes(inputs.activity_kind)?inputs.activity_kind:'assumed';
      form.elements.source.value=('집단 상세에서 검토한 사용자 입력 · '+String(inputs.source||'출처 미기재')).slice(0,300);
      form.dispatchEvent(new Event('input',{bubbles:true}));close();
      get('ssaStatus').textContent='집단 조건을 가져왔습니다. 본 실험을 다시 적용하면 ODE·Gillespie를 비교합니다.';
    }
  });
  get('openActivityTool').addEventListener('click',event=>open('activity',event.currentTarget));
  get('openPopulationTool').addEventListener('click',event=>open('population',event.currentTarget));
  get('closeExperimentTool').addEventListener('click',close);
  dialog.addEventListener('cancel',event=>{event.preventDefault();close();});
  dialog.addEventListener('close',()=>{frame.src='about:blank';});
  form.addEventListener('input',scope);
  document.querySelectorAll('[data-example-ic50],#chooseSotorasib').forEach(button=>button.addEventListener('click',scope));
  new MutationObserver(scope).observe(get('ssaRun'),{attributes:true,attributeFilter:['disabled']});
  scope();
})();
