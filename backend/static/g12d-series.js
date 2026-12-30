(() => {
  'use strict';
  let revision=0;
  const get=id=>document.getElementById(id),form=get('ssaForm');
  get('g12dExample').addEventListener('change',()=>{
    form.elements.smiles.value=get('g12dExample').value;
    form.dispatchEvent(new Event('input',{bubbles:true}));
  });
  window.MapkSeries={
    invalidate(){revision++;get('g12dQuickSummary').hidden=true;window.MapkMoleculeView?.ready('');const old=get('g12dStructure').dataset.url;if(old){URL.revokeObjectURL(old);delete get('g12dStructure').dataset.url;}get('g12dPrediction').hidden=true;get('g12dStructure').removeAttribute('src');get('g12dStructureNote').textContent='입력이 바뀌었습니다. 다시 계산하면 현재 입력 구조를 표시합니다.';},
    async ready(data){
      const p=data.activity_prediction;
      if(!p)return;
      const submitted=++revision;
      window.MapkMoleculeView?.ready(p.canonical_smiles);
      form.elements.ic50_nM.value=data.inputs.ic50_nM;
      form.elements.label.value=data.inputs.label;form.elements.source.value=data.inputs.source;
      get('g12dPredictionValue').textContent=`세포 pERK IC50 ${p.cellular_ic50_nM.toPrecision(4)} nM`;
      get('g12dDriveValue').textContent=`상류 활성화 속도 ${(100*data.drive).toFixed(2)}% 유지`;
      get('g12dPredictionScope').textContent=`AGS · 3시간 pERK 종점 · ${p.prediction_source==='held_out_cross_validation'?'예시 분자를 제외한 교차검증 예측':'전체84개 학습 모델의 새 구조 예측'} · 최대 유사도 ${p.max_tanimoto.toFixed(3)}. 시간별 반응·세포 사멸 예측이 아닙니다.`;
      const bridge=data.activity_bridge;
      get('g12dBridgeSummary').textContent=`기준 연결 가정 · 농도 배율 ${bridge.concentration_multiplier} · 기울기 ${bridge.hill_slope}. 세포 IC50를 상류 반감농도와 같게 둡니다. 실험 보정값이 아닙니다. 상류 자극 ${(100*data.drive).toFixed(2)}% 유지.`;
      const e=data.pipeline_evaluation;
      get('g12dPipelineChecks').textContent=`RF→신호 입력 하네스 ${Object.values(e.checks).filter(Boolean).length}/${Object.keys(e.checks).length} 통과`;
      get('g12dPrediction').hidden=false;
      const change=data.response_comparison.ode_reduction;
      get('g12dQuickSummary').textContent=`세포 pERK RF ${p.cellular_ic50_nM.toPrecision(4)} nM → 기준 연결 가정(배율1·기울기1) → ${data.inputs.duration_min}분 누적 ERK 신호 ${Math.abs(100*change).toFixed(2)}% ${change>=0?'감소':'증가'}`;
      get('g12dQuickSummary').hidden=false;
      const current=p.canonical_smiles;
      try{
        const response=await fetch('/api/g12d/structure',{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify({smiles:current})});
        if(!response.ok)return;
        const blob=await response.blob();const url=URL.createObjectURL(blob);
        if(submitted!==revision || get('g12dPrediction').hidden){URL.revokeObjectURL(url);return;}
        const old=get('g12dStructure').dataset.url;if(old)URL.revokeObjectURL(old);
        get('g12dStructure').src=url;get('g12dStructure').dataset.url=url;
        get('g12dStructureNote').textContent='실제 RF 입력의 2D 구조입니다. 실험에서 관측한 결합 자세는 아닙니다.';
      }catch{if(submitted!==revision)return;get('g12dStructureNote').textContent='구조 표시 실패. 활성 예측·신호 계산 결과는 유지됩니다.';}
    }
  };
})();
