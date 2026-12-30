(() => {
  'use strict';
  if (window.parent === window) return;
  const get=id=>document.getElementById(id);
  const send=payload=>window.parent.postMessage(payload, window.location.origin);
  get('usePredictedActivity')?.addEventListener('click', () => {
    const button=get('usePredictedActivity');
    send({type:'mapk:activity',variant:'G12D',ic50_nM:Number(button.dataset.ic50),model:button.dataset.version,smiles:get('smiles').value});
  });
  const form=get('populationForm');
  window.addEventListener('message', event => {
    if (event.origin !== window.location.origin || event.source !== window.parent || event.data?.type !== 'mapk:context' || !form) return;
    const inputs=event.data.inputs;
    if (!inputs || typeof inputs !== 'object') return;
    for (const name of ['label','activity_kind','source','ic50_nM','dose_nM','mek_scale','mek_min','mek_max','seed']) {
      if (form.elements[name] && ['string','number'].includes(typeof inputs[name])) form.elements[name].value=String(inputs[name]);
    }
    form.dispatchEvent(new Event('input',{bubbles:true}));
    get('runStatus').textContent='본 실험의 입력을 가져왔습니다. 집단 수를 확인하고 적용하세요.';
  });
  get('usePopulationInputs')?.addEventListener('click', () => {
    const inputs=Object.fromEntries(new FormData(form));
    send({type:'mapk:population-inputs',inputs});
  });
})();
