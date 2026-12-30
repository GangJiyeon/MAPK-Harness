// Population controller state regression checks; rendering covered separately in Chrome.
const {test}=require('node:test');
const assert=require('node:assert/strict');
const fs=require('node:fs');
const vm=require('node:vm');
const path=require('node:path');
const result=()=>({inputs:{label:'A',activity_kind:'assumed',ic50_nM:10,dose_nM:10,seed:42,source:'',mek_scale:1,cells:1},drive:.5,
 single:{treated:{peak:20},auc_reduction:.15},auc_reduction:{median:.15,p10:.15,p90:.15},numerical_checks:'ok',assumptions:[],
 cells:[{cell:1,mek_total_nM:300,peak_nM:20,auc_reduction:.15}]});
function harness(fetchImpl){
 const items=new Map();
 class Element{
  constructor(){this.listeners={};this.value='';this.hidden=false;this.disabled=false;this.dataset={};this.style={};this.clientWidth=0;this.children=[];}
  addEventListener(type,fn){(this.listeners[type]??=[]).push(fn);}
  async emit(type,event={}){for(const fn of this.listeners[type]||[])await fn({target:this,preventDefault(){},...event});}
  replaceChildren(...nodes){this.children=nodes;}
  append(...nodes){this.children.push(...nodes);}
  setAttribute(key,value){this[key]=value;}
  scrollIntoView(){}
  closest(){return null;}
 }
 const get=id=>{if(!items.has(id))items.set(id,new Element());return items.get(id);};
 const form=get('populationForm');const fields={label:'A',source:'',activity_kind:'assumed',ic50_nM:'10',dose_nM:'10',mek_scale:'1',mek_min:'.8',mek_max:'1.2',cells:'1',seed:'42'};
 form.elements=Object.fromEntries(Object.entries(fields).map(([k,v])=>{const e=new Element();e.value=v;return[k,e];}));
 const tabs=['population','inside'].map(view=>{const e=new Element();e.dataset.popView=view;return e;});
 let installed=0;
 const context=vm.createContext({document:{getElementById:get,querySelectorAll:()=>tabs,createElement:()=>new Element()},
  window:{PopulationScene:class {constructor(){this.renderer={};}clear(){}draw(){}setResult(){installed++;}},matchMedia:()=>({matches:true})},
  FormData:class {constructor(){return Object.entries(form.elements).map(([k,v])=>[k,v.value]);}},ResizeObserver:class {observe(){}},fetch:fetchImpl,TypeError,Blob,URL,setTimeout});
 vm.runInContext(fs.readFileSync(path.resolve(__dirname,'../backend/static/population.js'),'utf8'),context);
 return{get,form,tabs,installed:()=>installed};
}
const ok=()=>Promise.resolve({ok:true,json:async()=>result()});
test('population result and report are invalidated after input changes',async()=>{
 const h=harness(ok);await h.form.emit('submit');assert.equal(h.get('results').hidden,false);assert.equal(h.get('populationReport').hidden,false);
 await h.tabs[1].emit('click');assert.equal(h.get('populationInsideView').hidden,false);
 await h.form.emit('input');assert.equal(h.get('results').hidden,true);assert.equal(h.get('populationReport').hidden,true);assert.equal(h.get('populationOpenReport').disabled,true);
});
test('late response after edit cannot reinstall an old population',async()=>{
 let resolve;const h=harness(()=>new Promise(r=>resolve=r));const pending=h.form.emit('submit');await h.form.emit('input');
 resolve({ok:true,json:async()=>result()});await pending;assert.equal(h.installed(),0);assert.equal(h.get('results').hidden,true);assert.match(h.get('runStatus').textContent,/입력이 바뀌/);assert.equal(h.get('runButton').disabled,false);
});
test('invalid MEK ordering clears an old result without a new request',async()=>{
 let count=0;const h=harness(()=>{count++;return ok();});await h.form.emit('submit');h.form.elements.mek_min.value='1.2';h.form.elements.mek_max.value='.8';await h.form.emit('submit');
 assert.equal(count,1);assert.equal(h.get('results').hidden,true);assert.match(h.get('runStatus').textContent,/하한/);
});
test('network failure has readable state and permits a successful retry',async()=>{
 let fail=true;const h=harness(()=>fail?Promise.reject(new TypeError('Failed to fetch')):ok());await h.form.emit('submit');assert.match(h.get('runStatus').textContent,/서버에 연결/);assert.equal(h.get('populationState').textContent,'계산 실패');
 fail=false;await h.form.emit('submit');assert.equal(h.get('results').hidden,false);assert.equal(h.get('populationState').textContent,'계산 완료');
});
