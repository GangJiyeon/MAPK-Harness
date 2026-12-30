// Controller regression tests in a minimal DOM, not real-browser rendering tests.
// Run: node --test tests/frontend_stochastic.test.cjs
const {test} = require('node:test');
const assert = require('node:assert/strict');
const fs = require('node:fs');
const vm = require('node:vm');
const path = require('node:path');

function fixture() {
  return {
    inputs: {label:'A', dose_nM:10, ic50_nM:10, activity_kind:'assumed', source:'',
      duration_min:5, repeats:2, mek_scale:1, omega:1, seed:42},
    drive:.5, equivalent_volume_fL:1.66,
    response_comparison: {mek_min:.8, mek_max:1.2, ode_reduction:.1,
      protein:{sd:.001}, reaction:{sd:.02, mean:.1}, limitations:[]},
    trajectories: [{values:[10,20],sampled_auc:100,
      active_states:{mos_p:[10],mek_pp:[10],erk_pp:[10]}}],
    species:['Mos'], initial_counts:[90], requested_initial_nM:[90], effective_initial_nM:[90,10,280,10,10,280,10,10],
    visual_time_s:[0], time_s:[0,5], ode:{values:[10,20],auc:100},
    ssa:{mean:[10,20],p10:[10,20],p90:[10,20]},
    sampled_auc:{mean:100,mcse:2}, assumptions:[],numerical_checks:'ok',
    computation:{completed_repeats:2,events:10,elapsed_s:.1}
  };
}

function harness(fetchImpl) {
  const elements = new Map();
  class Element {
    constructor() {this.listeners={};this.value='';this.hidden=false;this.disabled=false;
      this.style={};this.attrs={};this.dataset={};this.clientWidth=0;this.children=[];}
    addEventListener(type, fn) {(this.listeners[type] ??= []).push(fn);}
    async emit(type, event={}) {for (const fn of this.listeners[type] || []) await fn({target:this,currentTarget:this,preventDefault(){},...event});}
    replaceChildren(...children) {this.children=children;if(children.length)this.value=children[0].value;}
    append(...children) {this.children.push(...children);}
    setAttribute(k,v) {this.attrs[k]=v;}
    scrollIntoView() {}
    focus() {this.focused=true;}
    closest() {return advanced;}
  }
  const get = id => {if(!elements.has(id))elements.set(id,new Element());return elements.get(id);};
  const advanced = new Element();
  const fields = {label:'A',source:'',activity_kind:'assumed',ic50_nM:'10',dose_nM:'10',
    mek_scale:'1',mek_min:'.8',mek_max:'1.2',omega:'1',repeats:'2',duration_min:'5',seed:'42'};
  const form=get('ssaForm');
  form.elements=Object.fromEntries(Object.entries(fields).map(([k,value]) => {const e=new Element();e.value=value;return[k,e];}));
  form.querySelector=()=>advanced;
  const presets=[new Element(),new Element()];
  let cleared=0, installed=0;
  const context=vm.createContext({
    document:{getElementById:get,querySelectorAll:()=>presets,createElement:()=>new Element()},
    window:{DrugJourney:class {clear(){cleared++;}setResult(){installed++;}},
      matchMedia:()=>({matches:true}),devicePixelRatio:1},
    ResizeObserver:class {observe(){}},
    FormData:class {constructor(f){return Object.entries(f.elements).map(([k,e])=>[k,e.value]);}},
    fetch:fetchImpl, Blob, URL, setTimeout, TypeError
  });
  vm.runInContext(fs.readFileSync(path.resolve(__dirname,'../backend/static/stochastic.js'),'utf8'),context);
  return {get,form,presets,advanced,context,installed:()=>installed,cleared:()=>cleared};
}
const ok = () => Promise.resolve({ok:true,json:async()=>fixture()});

test('success -> input change hides previous result and stops animation', async()=>{
  const h=harness(ok);
  await h.form.emit('submit');
  assert.equal(h.get('ssaResults').hidden,false,h.get('ssaStatus').textContent);
  assert.equal(h.installed(),1);
  await h.form.emit('input');
  assert.equal(h.get('ssaResults').hidden,true);
  assert.match(h.get('ssaStatus').textContent,/입력 조건이 변경/);
  assert.ok(h.cleared()>=2);
});

test('input changed during pending calculation cannot reveal stale success',async()=>{
  let resolve;
  const h=harness(()=>new Promise(r=>resolve=r));
  const pending=h.form.emit('submit');
  assert.equal(h.get('ssaRun').disabled,true);
  assert.ok(h.presets.every(x=>x.disabled));
  await h.form.emit('input');
  resolve({ok:true,json:async()=>fixture()});
  await pending;
  assert.equal(h.get('ssaResults').hidden,true);
  assert.equal(h.installed(),0);
  assert.match(h.get('ssaStatus').textContent,/계산 중 입력이 바뀌/);
  assert.ok(h.presets.every(x=>!x.disabled));
});

test('realistic 422 error clears results, restores all buttons, and can recover',async()=>{
  let fail=true;
  const h=harness(()=>fail ? Promise.resolve({ok:false,json:async()=>({error:'계산량 한도 초과'})}) : ok());
  await h.form.emit('submit');
  assert.match(h.get('ssaStatus').textContent,/계산 실패.*계산량 한도 초과/);
  assert.equal(h.get('ssaResults').hidden,true);
  assert.equal(h.get('ssaRun').disabled,false);
  assert.ok(h.presets.every(x=>!x.disabled));
  fail=false;await h.form.emit('submit');
  assert.equal(h.get('ssaResults').hidden,false,h.get('ssaStatus').textContent);
  assert.equal(h.installed(),1);
});

test('hidden invalid controls and invalid MEK ordering reveal settings',async()=>{
  let requests=0;
  const h=harness(()=>{requests++;return ok();});
  await h.form.emit('invalid',{target:h.form.elements.repeats});
  assert.equal(h.advanced.open,true);
  assert.equal(h.get('ssaResults').hidden,true);
  h.advanced.open=false;h.form.elements.mek_min.value='1.1';
  await h.form.emit('submit');
  assert.equal(h.advanced.open,true);
  assert.equal(h.form.elements.mek_scale.focused,true);
  assert.equal(requests,0);
});

test('network and non-JSON errors have readable messages and allow retry',async()=>{
  for(const fetchImpl of [
    ()=>Promise.reject(new TypeError('Failed to fetch')),
    ()=>Promise.resolve({ok:false,json:async()=>{throw new SyntaxError('Unexpected token <');}})
  ]){
    const h=harness(fetchImpl);await h.form.emit('submit');
    assert.match(h.get('ssaStatus').textContent,/계산 실패.*서버/);
    assert.doesNotMatch(h.get('ssaStatus').textContent,/Unexpected token|Failed to fetch/);
    assert.equal(h.get('ssaResults').hidden,true);
    assert.equal(h.get('ssaRun').disabled,false);
  }
});

test('late failed response does not overwrite changed-input guidance',async()=>{
  let reject;
  const h=harness(()=>new Promise((_,r)=>reject=r));
  const pending=h.form.emit('submit');await h.form.emit('input');
  reject(new TypeError('Failed to fetch'));await pending;
  assert.match(h.get('ssaStatus').textContent,/계산 중 입력이 바뀌/);
  assert.equal(h.get('ssaRun').disabled,false);
});

test('journey replay resets visible time immediately and pause stops advancement',()=>{
  const h=harness(ok),callbacks=[];
  h.context.document.addEventListener=()=>{};
  h.context.requestAnimationFrame=fn=>callbacks.push(fn);
  h.context.cancelAnimationFrame=()=>{};
  h.context.window.MapkCellRenderer=class {setCells(){}draw(){}};
  vm.runInContext(fs.readFileSync(path.resolve(__dirname,'../backend/static/drug-journey.js'),'utf8'),h.context);
  const journey=new h.context.window.DrugJourney();
  const active={mos_p:[10,15,20],mek_pp:[10,15,20],erk_pp:[10,15,20]};
  const data={inputs:{label:'A',dose_nM:10,seed:42,duration_min:1},visual_time_s:[0,30,60],
    response_comparison:{protein:{groups:[{mek_total_nM:300,mos_total_nM:100,erk_total_nM:300,
      control:active,treated:active,reduction:0}]}}};
  journey.setResult(data);journey.frame=2;journey.draw();
  assert.equal(h.get('journeyTimeLabel').textContent,'1.0분');
  journey.play();
  assert.equal(h.get('journeyTimeLabel').textContent,'0.0분');
  assert.equal(h.get('journeyPlay').attrs['aria-pressed'],'true');
  callbacks.shift()(1000);callbacks.shift()(1081);
  assert.equal(h.get('journeyTimeLabel').textContent,'0.5분');
  journey.stop();callbacks.shift()(1200);
  assert.equal(h.get('journeyTimeLabel').textContent,'0.5분');
  assert.equal(h.get('journeyPlay').attrs['aria-pressed'],'false');
});

test('cell picking pauses at the selected time and exposes that cell actual ODE values',()=>{
  const h=harness(ok), callbacks=[];
  h.context.document.addEventListener=()=>{};
  h.context.requestAnimationFrame=fn=>callbacks.push(fn);h.context.cancelAnimationFrame=()=>{};
  h.context.window.MapkCellRenderer=class {setCells(){}draw(){}setSelection(i){this.selected=i;}};
  vm.runInContext(fs.readFileSync(path.resolve(__dirname,'../backend/static/drug-journey.js'),'utf8'),h.context);
  installWorkspace(h);
  const journey=new h.context.window.DrugJourney();h.context.window.MapkWorkspace.attachJourney(journey);
  const active=(mos,mek,erk)=>({mos_p:[mos,mos],mek_pp:[mek,mek],erk_pp:[erk,erk]});
  const data={...fixture(),inputs:{...fixture().inputs,duration_min:1},visual_time_s:[0,30],
    response_comparison:{...fixture().response_comparison,protein:{sd:.01,groups:[
      {mek_total_nM:240,mos_total_nM:100,erk_total_nM:300,control:active(10,20,90),treated:active(5,10,30),reduction:.2},
      {mek_total_nM:360,mos_total_nM:100,erk_total_nM:300,control:active(12,80,150),treated:active(4,40,60),reduction:.3}]}}};
  h.context.window.MapkWorkspace.ready(data);journey.setResult(data);journey.frame=1;journey.playing=true;
  journey.after.onSelect(1);
  assert.equal(journey.playing,false);assert.equal(journey.frame,1);
  assert.equal(Number(h.get('journeyCell').value),1);
  assert.equal(h.get('workspaceInside').hidden,false);
  assert.equal(h.get('workspaceBackToPopulation').hidden,false);
  assert.equal(h.get('selectedCellTitle').textContent,'가상 세포 2 내부 신호');
  assert.match(h.get('selectedCellContext').textContent,/0.5분.*360.0 nM/);
  assert.equal(h.get('selectedControlErk').textContent,'50.0%');
  assert.equal(h.get('selectedTreatedErk').textContent,'20.0%');
  assert.equal(h.get('selectedTreatedBar').style.width,'20%');
  assert.match(h.get('selectedCellDelta').textContent,/-30.0%p/);
  assert.equal(journey.before.selected,1);assert.equal(journey.after.selected,1);
  return h.get('workspaceBackToPopulation').emit('click').then(()=>{
    assert.equal(h.get('workspacePopulation').hidden,false);assert.equal(journey.frame,1);
    assert.equal(Number(h.get('journeyCell').value),1);assert.equal(h.get('ssaReport').hidden,false);
  });
});

test('no invalid cell selection changes the current inspection',()=>{
  const h=harness(ok);h.context.document.addEventListener=()=>{};
  h.context.cancelAnimationFrame=()=>{};h.context.window.MapkCellRenderer=class {setCells(){}draw(){}};
  vm.runInContext(fs.readFileSync(path.resolve(__dirname,'../backend/static/drug-journey.js'),'utf8'),h.context);
  const journey=new h.context.window.DrugJourney();
  journey.inspectCell(3);assert.equal(journey.selectedIndex,undefined);
  const active={mos_p:[1],mek_pp:[1],erk_pp:[1]};
  journey.setResult({inputs:{seed:42,duration_min:1},visual_time_s:[0],response_comparison:{protein:{groups:[
    {mos_total_nM:100,mek_total_nM:300,erk_total_nM:300,control:active,treated:active,reduction:0}]}}});
  for(const index of [-1,1,NaN,.5])journey.inspectCell(index);
  assert.equal(journey.selectedIndex,undefined);
});

function installMolecular(h) {
  h.get('molecularData').textContent = fs.readFileSync(path.resolve(__dirname, '../backend/data/sotorasib.json'), 'utf8');
  h.get('bindingCanvas').getContext = () => null;
  h.context.Event = class {constructor(type){this.type=type;}};
  h.form.dispatchEvent = event => {void h.form.emit(event.type);};
  vm.runInContext(fs.readFileSync(path.resolve(__dirname, '../backend/static/molecular-case.js'), 'utf8'), h.context);
}

test('molecular selection preserves inhibition numbers and invalidates previous signaling results', async()=>{
  const h=harness(ok);installMolecular(h);
  await h.form.emit('submit');
  assert.equal(h.get('ssaResults').hidden,false);
  const ic50=h.form.elements.ic50_nM.value,dose=h.form.elements.dose_nM.value;
  await h.get('chooseSotorasib').emit('click');
  assert.equal(h.form.elements.ic50_nM.value,ic50);
  assert.equal(h.form.elements.dose_nM.value,dose);
  assert.equal(h.form.elements.activity_kind.value,'assumed');
  assert.match(h.form.elements.source.value,/환산하지 않음/);
  assert.equal(h.get('ssaResults').hidden,true);
  assert.equal(h.get('molecularCase').hidden,false);
  assert.match(h.get('bindingViewStatus').textContent,/구조 표시를 사용할 수 없습니다/);
  h.form.elements.label.value='Another drug';await h.form.emit('input');
  assert.equal(h.get('molecularCase').hidden,true);
});

test('molecular selection is locked during a pending calculation', async()=>{
  let resolve;const h=harness(()=>new Promise(r=>resolve=r));installMolecular(h);
  const pending=h.form.emit('submit');
  assert.equal(h.get('chooseSotorasib').disabled,true);
  await h.get('chooseSotorasib').emit('click');
  assert.equal(h.form.elements.label.value,'A');
  resolve({ok:true,json:async()=>fixture()});await pending;
  assert.equal(h.get('chooseSotorasib').disabled,false);
});


function installWorkspace(h) {
  const tabs=['binding','population','inside'].map(view=>{
    const el=h.get('tab-'+view);el.dataset.workspaceView=view;return el;
  });
  h.context.document.querySelectorAll=selector=>selector==='[data-workspace-view]'?tabs:h.presets;
  vm.runInContext(fs.readFileSync(path.resolve(__dirname,'../backend/static/workspace.js'),'utf8'),h.context);
  return tabs;
}

test('workspace switches molecular and response views without discarding the computed report',async()=>{
  const h=harness(ok);const tabs=installWorkspace(h);installMolecular(h);
  await h.get('chooseSotorasib').emit('click');
  assert.equal(h.get('molecularCase').hidden,false);
  await h.form.emit('submit');
  assert.equal(h.get('workspacePopulation').hidden,false);
  assert.equal(h.get('workspaceMetrics').hidden,false);
  await tabs[0].emit('click');
  assert.equal(h.get('molecularCase').hidden,false);
  assert.equal(h.get('ssaResults').hidden,true);
  assert.equal(h.get('ssaReport').hidden,false);
  await tabs[2].emit('click');
  assert.equal(h.get('workspaceInside').hidden,false);
  assert.equal(h.get('ssaResults').hidden,false);
  await h.form.emit('input');
  assert.equal(h.get('ssaResults').hidden,true);
  assert.equal(h.get('workspaceMetrics').hidden,true);
  assert.equal(h.get('ssaReport').hidden,true);
  assert.equal(h.get('workspaceInspectCell').disabled,true);
});

test('late calculation cannot repopulate workspace metrics after an input edit',async()=>{
  let resolve;const h=harness(()=>new Promise(r=>resolve=r));installWorkspace(h);
  const pending=h.form.emit('submit');
  await h.form.emit('input');
  resolve({ok:true,json:async()=>fixture()});await pending;
  assert.equal(h.get('ssaReport').hidden,true);
  assert.equal(h.get('workspaceMetrics').hidden,true);
  assert.equal(h.get('ssaResults').hidden,true);
  assert.equal(h.get('workspaceState').textContent,'계산 대기');
});

test('scenario selection changes inputs without submitting a calculation',async()=>{
  let requests=0;const h=harness(()=>{requests++;return ok();});installMolecular(h);
  h.presets[0].dataset={exampleLabel:'예시 약물 A',exampleIc50:'10'};
  await h.presets[0].emit('click');
  assert.equal(h.form.elements.label.value,'예시 약물 A');
  assert.equal(h.form.elements.ic50_nM.value,'10');
  assert.equal(h.form.elements.activity_kind.value,'assumed');
  assert.equal(requests,0);
});

test('switching from an imported G12D estimate to Sotorasib does not retain that estimate',async()=>{
  const h=harness(ok);installMolecular(h);
  h.form.elements.label.value='G12D 예측값 · 신호 억제 가정';
  h.form.elements.source.value='RF G v3 G12D 생화학 예측';
  h.form.elements.ic50_nM.value='15749';
  await h.get('chooseSotorasib').emit('click');
  assert.equal(Number(h.form.elements.ic50_nM.value),10);
  assert.match(h.form.elements.source.value,/G12D 예측값 미사용/);
  assert.equal(h.form.elements.activity_kind.value,'assumed');
});

test('G12D main sends SMILES and dose without allowing client IC50 override',async()=>{
  let captured;
  const h=harness(async(url,options)=>{captured={url,body:JSON.parse(options.body)};return ok();});
  h.form.dataset.mode='g12d';h.form.elements.smiles={value:'supported-smiles'};
  h.form.elements.ic50_nM.value='0.0001';
  await h.form.emit('submit');
  assert.equal(captured.url,'/api/g12d/experiment');
  assert.equal(captured.body.smiles,'supported-smiles');
  assert.equal(captured.body.dose_nM,10);
  assert.equal('ic50_nM' in captured.body,false);
  assert.equal('source' in captured.body,false);
});

test('new numerical inputs invalidate the RF card as well as old simulation results',async()=>{
  const h=harness(ok);let invalidated=0;
  h.context.window.MapkSeries={invalidate(){invalidated++;}};
  await h.form.emit('input');
  assert.equal(invalidated,1);
  assert.equal(h.get('ssaResults').hidden,true);
});

test('population, intracellular color and mean labels use instantaneous fractions with each group total',()=>{
  const h=harness(ok);
  h.context.document.addEventListener=()=>{};
  h.context.cancelAnimationFrame=()=>{};
  // Load the real shared color scale; replace only the graphics backend.
  vm.runInContext(fs.readFileSync(path.resolve(__dirname,'../backend/static/population-scene.js'),'utf8'),h.context);
  const color=h.context.window.MapkSignalColor;
  assert.deepEqual(Array.from(color(-1)),[49/255,117/255,201/255]);
  assert.deepEqual(Array.from(color(2)),[233/255,169/255,74/255]);
  h.context.window.MapkCellRenderer=class {setCells(n){this.count=n;}draw(fractions){this.fractions=fractions;}};
  vm.runInContext(fs.readFileSync(path.resolve(__dirname,'../backend/static/drug-journey.js'),'utf8'),h.context);
  const journey=new h.context.window.DrugJourney();
  const states=erk=>({mos_p:[10],mek_pp:[20],erk_pp:[erk]});
  const data={inputs:{seed:42,duration_min:1},visual_time_s:[0],response_comparison:{protein:{groups:[
    {mos_total_nM:100,mek_total_nM:240,erk_total_nM:100,control:states(20),treated:states(40),reduction:.9},
    {mos_total_nM:100,mek_total_nM:360,erk_total_nM:200,control:states(160),treated:states(20),reduction:.9}
  ]}}};
  journey.setResult(data);
  assert.deepEqual(Array.from(journey.before.fractions),[.2,.8]);
  assert.deepEqual(Array.from(journey.after.fractions),[.4,.1]);
  assert.equal(journey.before.count,2);assert.equal(journey.after.count,2);
  assert.match(h.get('journeyActivity').textContent,/대조 50.0% \/ 처리 가정 25.0%/);
  assert.equal(h.get('afterErk').style.fill,`rgb(${Array.from(color(.4)).map(v=>Math.round(v*255)).join(',')})`);
  assert.equal(h.get('afterErkValue').textContent,'40.0%');
  assert.match(h.get('journeySceneScope').textContent,/2개.*ODE/);
  data.response_comparison.protein.groups[1].mek_total_nM=240;
  journey.draw();
  assert.match(h.get('journeySceneScope').textContent,/MEK 양을 고정한 ODE/);
});
