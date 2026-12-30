(() => {
  'use strict';
  const get = id => document.getElementById(id);
  let baseline, plan, report, revision = 0, busy = false, showResult;
  const note = text => { get('mekFollowupStatus').textContent = text; };
  const controls = () => {
    get('mekOpenPanel').disabled = busy || !baseline;
    get('mekAsk').disabled = busy || !baseline;
    get('mekApply').disabled = busy || !plan;
    get('mekQuestion').disabled = busy;
  };
  async function post(url, body) {
    const response = await fetch(url, {method:'POST', headers:{'Content-Type':'application/json'}, body:JSON.stringify(body)});
    let data;
    try { data = await response.json(); } catch { throw new Error('서버 응답을 읽지 못했습니다.'); }
    if (!response.ok) throw new Error((data.error || '요청 실패') + (data.code ? ` (${data.code})` : ''));
    return data;
  }
  const checkLabels = {
    preserved_inputs:'농도·시간·시드·반복 수 등 원래 조건 유지', exact_input_echo:'실행 입력과 반환 입력 일치',
    fixed_mek:'모든 ODE 비교 집단의 MEK 배수 동일', same_model:'동일한 모형 버전', finite_metrics:'수치 유한성',
    deterministic_spread_zero:'같은 조건 ODE 집단의 차이 소실', rf_bridge_preserved:'세포 RF 예측·기준 연결 가정 유지', completed_repeats:'요청한 반복 수 완료',
    valid_dispersion:'분포 요약의 일관성', same_fixed_mek_samples:'기존 고정-MEK 확률 반복과 재현 일치'
  };
  function display(data) {
    const before=data.baseline, c=data.result.response_comparison;
    get('mekBeforeSd').textContent=(before.protein_sd*100).toFixed(3);
    get('mekFixedSd').textContent=(c.protein.sd*100).toFixed(3);
    get('mekNoiseSd').textContent=(c.reaction.sd*100).toFixed(3);
    get('mekConclusion').textContent = c.reaction.sd > 1e-10
      ? '이번 모형에서는 MEK 양 차이를 없애면 ODE 집단의 차이는 사라지지만, 동일 조건의 확률 반응 반복에는 차이가 남았습니다.'
      : 'MEK를 고정한 ODE 집단의 차이는 사라졌습니다. 이번 유한 반복에서는 확률 반응의 차이도 관측되지 않았습니다. 우연성이 없다는 증거는 아닙니다.';
    const samples=c.reaction.values, low=Math.min(...samples), high=Math.max(...samples);
    const svg=get('mekSamplePlot'); svg.replaceChildren();
    const add=(tag,attributes,text) => {const el=document.createElementNS('http://www.w3.org/2000/svg',tag);for(const [k,v] of Object.entries(attributes))el.setAttribute(k,String(v));if(text)el.textContent=text;svg.append(el);};
    add('line',{x1:30,x2:570,y1:40,y2:40,stroke:'#ced9ec'});
    samples.forEach((v,i)=>add('circle',{cx:high===low?300:30+540*(v-low)/(high-low),cy:30+(i%3)*10,r:4,fill:'#5579c6'}));
    add('text',{x:30,y:80,fill:'#596883','font-size':12},(low*100).toFixed(2)+'%');
    add('text',{x:570,y:80,fill:'#596883','font-size':12,'text-anchor':'end'},(high*100).toFixed(2)+'%');
    get('mekSampleRange').textContent=`${samples.length}회 반복의 감소율 분포 · 점 위치는 범위에 맞춰 자동 조정 · 평균의 신뢰구간이 아닙니다. 각 점은 같은 구간의 약물 없는 ODE AUC를 기준으로 계산합니다.`;
    const checks=data.evaluation.checks;
    get('mekAudit').textContent=`${Object.values(checks).filter(Boolean).length}/${Object.keys(checks).length} 검사 통과 · 계획 모델 ${data.planner_model} · 보고서 ${data.report_id}. Gemini는 요청 분류에만 사용됐으며 계산과 이 보고서는 코드로 생성했습니다.`;
    get('mekAuditChecks').replaceChildren(...Object.entries(checks).map(([key,ok])=>{const li=document.createElement('li');li.textContent=`${ok?'통과':'실패'} · ${checkLabels[key]||key}`;return li;}));
    get('mekComparison').hidden=false;
  }
  window.MapkFollowup = {
    attachView(fn) {showResult=fn;},
    invalidate() {revision++;baseline=plan=report=undefined;get('mekPlan').hidden=true;get('mekComparison').hidden=true;get('mekFollowupEntry').hidden=true;get('mekFollowupPanel').hidden=true;get('mekOpenPanel').setAttribute('aria-expanded','false');note('입력이 바뀌면 기본 계산부터 다시 적용해 주세요.');controls();},
    setBaseline(data) {baseline=data;get('mekFollowupEntry').hidden=false;get('mekFollowupPanel').hidden=true;get('mekOpenPanel').setAttribute('aria-expanded','false');note('MEK 양을 같게 하는 추가 비교를 요청할 수 있습니다.');controls();}
  };
  get('mekOpenPanel').addEventListener('click',()=>{
    if(busy||!baseline)return;
    const panel=get('mekFollowupPanel');panel.hidden=!panel.hidden;
    get('mekOpenPanel').setAttribute('aria-expanded',String(!panel.hidden));
    if(!panel.hidden)get('mekQuestion').focus();
  });
  get('mekQuestion').addEventListener('input',()=>{revision++;plan=undefined;get('mekPlan').hidden=true;controls();});
  get('mekAsk').addEventListener('click',async()=>{
    if(busy||!baseline||get('mekFollowupPanel').hidden)return;
    const current=revision;plan=undefined;get('mekPlan').hidden=true;busy=true;controls();note('Gemini가 지원하는 실험인지 확인하는 중…');
    try{
      const data=await post('/api/experiments/mek/plan',{baseline_id:baseline.experiment_id,question:get('mekQuestion').value});
      if(current!==revision)return;
      if(data.status!=='proposed'){note(data.message);return;}
      plan=data;const s=data.inputs;
      get('mekPlanChanges').textContent=`MEK 범위 ${data.change.mek_min[0]}~${data.change.mek_max[0]}배 → 모두 ${s.mek_scale}배로 고정`;
      get('mekPlanPreserved').textContent=`유지: 상류 반감농도 ${s.ic50_nM} nM · 농도 ${s.dose_nM} nM · ${s.duration_min}분 · Ω ${s.omega} · ${s.repeats}회 · 시드 ${s.seed}${baseline.activity_bridge?' · 세포 RF·배율1·기울기1 가정 유지':''}`;
      get('mekPlan').hidden=false;note('조건을 확인한 뒤 적용해 주세요. 아직 재계산하지 않았습니다.');
    }catch(error){if(current===revision)note('계획 실패 · '+error.message);}
    finally{busy=false;controls();}
  });
  get('mekApply').addEventListener('click',async()=>{
    if(busy||!plan)return;
    const current=revision;busy=true;controls();get('mekComparison').hidden=true;note('같은 조건으로 재계산하고 하네스로 검증하는 중…');
    try{
      const data=await post('/api/experiments/mek/apply',{plan_id:plan.plan_id});
      if(current!==revision)return;
      if(!data.evaluation?.passed)throw new Error('비교 검증에 실패했습니다.');
      report=data;showResult?.(data.result);display(data);plan=undefined;get('mekPlan').hidden=true;
      note('비교와 검증 완료. 왼쪽 집단은 MEK 고정 조건이며, 아래 점으로 확률 반복의 차이를 볼 수 있습니다.');
      get('mekComparison').scrollIntoView({behavior:'smooth',block:'center'});
    }catch(error){if(current===revision)note('비교 실패 · '+error.message);}
    finally{busy=false;controls();}
  });
  get('mekDownload').addEventListener('click',()=>{
    if(!report)return;
    const url=URL.createObjectURL(new Blob([JSON.stringify(report,null,2)],{type:'application/json'}));
    const link=document.createElement('a');link.href=url;link.download='mapk-mek-comparison.json';link.click();setTimeout(()=>URL.revokeObjectURL(url),1000);
  });
})();
