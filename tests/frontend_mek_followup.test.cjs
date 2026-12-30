const {test}=require('node:test');const assert=require('node:assert/strict');const vm=require('node:vm');const fs=require('node:fs');
function harness(fetch){
 const nodes=new Map();class Element{constructor(){this.listeners={};this.attrs={};this.children=[];this.hidden=false;this.disabled=false;this.value='MEK 양 차이를 없애도 반응이 달라지는가?';}addEventListener(t,fn){this.listeners[t]=fn;}async emit(t){return this.listeners[t]?.();}replaceChildren(...c){this.children=c;}append(c){this.children.push(c);}setAttribute(k,v){this.attrs[k]=v;}focus(){this.focused=true;}scrollIntoView(){}}
 const get=id=>{if(!nodes.has(id))nodes.set(id,new Element());return nodes.get(id);};let rendered=0;
 const context={document:{getElementById:get,createElement:()=>new Element(),createElementNS:()=>new Element()},window:{},fetch,Blob,URL,setTimeout};vm.createContext(context);vm.runInContext(fs.readFileSync('backend/static/mek-followup.js','utf8'),context);context.window.MapkFollowup.attachView(()=>rendered++);context.window.MapkFollowup.invalidate();return{get,api:context.window.MapkFollowup,rendered:()=>rendered};
}
const baseline={experiment_id:'baseline-token'};
const proposal={status:'proposed',plan_id:'plan-token',inputs:{ic50_nM:10,dose_nM:10,duration_min:5,omega:1,repeats:2,seed:42,mek_scale:1},change:{mek_min:[.8,1],mek_max:[1.2,1]}};
const completed={baseline:{protein_sd:.01},result:{response_comparison:{protein:{sd:0},reaction:{sd:.1,values:[.1,.3]}}},evaluation:{passed:true,checks:{fixed_mek:true}},report_id:'report-token',planner_model:'test-model'};
const response=data=>({ok:true,json:async()=>data});
test('plan is previewed before apply; validated result updates the shared view',async()=>{let calls=0;const h=harness(async()=>response(++calls===1?proposal:completed));h.api.setBaseline(baseline);await h.get('mekOpenPanel').emit('click');await h.get('mekAsk').emit('click');assert.equal(h.rendered(),0);assert.equal(h.get('mekPlan').hidden,false);await h.get('mekApply').emit('click');assert.equal(calls,2);assert.equal(h.rendered(),1);assert.equal(h.get('mekComparison').hidden,false);assert.match(h.get('mekConclusion').textContent,/차이가 남았습니다/);});
test('changed numerical input invalidates an in-flight plan and prevents apply',async()=>{let resolve;const h=harness(()=>new Promise(r=>resolve=r));h.api.setBaseline(baseline);await h.get('mekOpenPanel').emit('click');const pending=h.get('mekAsk').emit('click');h.api.invalidate();resolve(response(proposal));await pending;assert.equal(h.get('mekPlan').hidden,true);assert.equal(h.get('mekApply').disabled,true);assert.equal(h.get('mekAsk').disabled,true);});
test('provider error is readable and does not trigger automatic retries',async()=>{let calls=0;const h=harness(async()=>{calls++;return{ok:false,json:async()=>({error:'실험 도우미 호출 실패',code:'provider_http_503'})};});h.api.setBaseline(baseline);await h.get('mekOpenPanel').emit('click');await h.get('mekAsk').emit('click');assert.equal(calls,1);assert.match(h.get('mekFollowupStatus').textContent,/503/);assert.equal(h.get('mekPlan').hidden,true);assert.equal(h.get('mekAsk').disabled,false);});
test('unsupported request offers no executable plan',async()=>{const h=harness(async()=>response({status:'unsupported',message:'지원하지 않는 비교'}));h.api.setBaseline(baseline);await h.get('mekOpenPanel').emit('click');await h.get('mekAsk').emit('click');assert.equal(h.get('mekPlan').hidden,true);assert.equal(h.get('mekApply').disabled,true);});
test('failed outcome checks never reach the shared visualization',async()=>{let calls=0;const h=harness(async()=>response(++calls===1?proposal:{...completed,evaluation:{passed:false}}));h.api.setBaseline(baseline);await h.get('mekOpenPanel').emit('click');await h.get('mekAsk').emit('click');await h.get('mekApply').emit('click');assert.equal(h.rendered(),0);assert.equal(h.get('mekComparison').hidden,true);assert.match(h.get('mekFollowupStatus').textContent,/검증에 실패/);});
test('rapid repeated requests produce only one API request',async()=>{let resolve,calls=0;const h=harness(()=>{calls++;return new Promise(r=>resolve=r);});h.api.setBaseline(baseline);await h.get('mekOpenPanel').emit('click');const pending=h.get('mekAsk').emit('click');await h.get('mekAsk').emit('click');assert.equal(calls,1);resolve(response(proposal));await pending;});

test('follow-up stays hidden until a result; opening or closing makes no API call',async()=>{
 let calls=0;const h=harness(async()=>{calls++;return response(proposal);});
 assert.equal(h.get('mekFollowupEntry').hidden,true);
 assert.equal(h.get('mekFollowupPanel').hidden,true);
 h.api.setBaseline(baseline);
 assert.equal(h.get('mekFollowupEntry').hidden,false);
 assert.equal(h.get('mekFollowupPanel').hidden,true);
 await h.get('mekAsk').emit('click');assert.equal(calls,0);
 await h.get('mekOpenPanel').emit('click');
 assert.equal(h.get('mekFollowupPanel').hidden,false);
 assert.equal(h.get('mekOpenPanel').attrs['aria-expanded'],'true');
 assert.equal(h.get('mekQuestion').focused,true);assert.equal(calls,0);
 await h.get('mekOpenPanel').emit('click');
 assert.equal(h.get('mekFollowupPanel').hidden,true);assert.equal(calls,0);
});
test('input change closes follow-up and hides its entry until a fresh result',async()=>{
 const h=harness(async()=>response(proposal));h.api.setBaseline(baseline);
 await h.get('mekOpenPanel').emit('click');await h.get('mekAsk').emit('click');
 assert.equal(h.get('mekPlan').hidden,false);
 h.api.invalidate();
 for(const id of ['mekFollowupEntry','mekFollowupPanel','mekPlan'])assert.equal(h.get(id).hidden,true);
 assert.equal(h.get('mekOpenPanel').disabled,true);
 h.api.setBaseline(baseline);
 assert.equal(h.get('mekFollowupEntry').hidden,false);
 assert.equal(h.get('mekFollowupPanel').hidden,true);
});
