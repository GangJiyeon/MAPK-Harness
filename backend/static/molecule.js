(() => {
  const bounded = document.getElementById('ssaForm')?.dataset.mode === 'g12d';
  const el = id => document.getElementById(bounded && id === 'drawing' ? 'g12dStructure' : id);
  const canvas = document.querySelector('#scene canvas'), ctx = canvas.getContext('2d');
  const colors = {C:'#44536b', N:'#3265ed', O:'#ec4551', S:'#eeb627', F:'#4cbb93',
    Cl:'#2da151', Br:'#a33c2b', I:'#884ec1', H:'#d2dae7', P:'#eb892d'};
  let modelRevision=0;
  let mol, points, scale, zoom = 1, hydrogens = false, rotating = false, drag, frame;
  const pressed = (id, state) => el(id).setAttribute('aria-pressed', String(state));
  function rotate(yaw, pitch) {
    const c = Math.cos(yaw), s = Math.sin(yaw), u = Math.cos(pitch), v = Math.sin(pitch);
    points = points.map(([x,y,z]) => {
      const depth = c*z - s*x;
      return [c*x+s*z, u*y-v*depth, v*y+u*depth];
    });
  }
  function draw() {
    if (!mol || el('scene').hidden) return;
    const w=canvas.clientWidth, h=canvas.clientHeight, dpr=window.devicePixelRatio || 1;
    if (!w || !h) return;
    if (canvas.width!==Math.round(w*dpr) || canvas.height!==Math.round(h*dpr)) {
      canvas.width=Math.round(w*dpr); canvas.height=Math.round(h*dpr);
    }
    ctx.setTransform(dpr,0,0,dpr,0,0);
    ctx.clearRect(0,0,w,h);
    ctx.translate(w/2,h/2);
    const k=scale*zoom;
    const objects=[];
    const visible=i=>hydrogens || mol.elements[i]!=='H';
    points.forEach(([x,y,z],i)=>{
      if (visible(i)) objects.push({x:x*k,y:y*k,z,i});
    });
    // Subdivide bonds to preserve approximate depth ordering across crossings.
    for (const [a,b,order] of mol.bonds) {
      if (!visible(a)||!visible(b)) continue;
      const [x,y,z]=points[a], [xx,yy,zz]=points[b];
      const dx=(xx-x)*k,dy=(yy-y)*k,len=Math.hypot(dx,dy)||1;
      const n=order===2||order===3?order:1;
      for(let j=0;j<n;j++){
        const offset=(j-(n-1)/2)*k*.18;
        for(let t=0;t<8;t++){
          objects.push({z:z+(zz-z)*(t+.5)/8-.06,x:x*k+dx*t/8-dy*offset/len,
            y:y*k+dy*t/8+dx*offset/len,dx:dx/8,dy:dy/8,width:k*(n===1?.19:.105)});
        }
      }
    }
    ctx.lineCap='round';
    for (const o of objects.sort((a,b)=>a.z-b.z)) {
      const {x,y,i}=o;
      if(i===undefined){
        ctx.lineWidth=o.width;ctx.strokeStyle='#91a1bd';
        ctx.beginPath();ctx.moveTo(x,y);ctx.lineTo(x+o.dx,y+o.dy);ctx.stroke();
        continue;
      }
      const symbol=mol.elements[i], r=k*(symbol==='H'?.235:.39);
      const fill=ctx.createRadialGradient(x-r*.36,y-r*.43,0,x,y,r);
      fill.addColorStop(0,'#ffffff');fill.addColorStop(.36,colors[symbol]||'#9362cc');
      fill.addColorStop(.77,colors[symbol]||'#9362cc');fill.addColorStop(1,'#344668');
      ctx.fillStyle=fill;ctx.beginPath();ctx.arc(x,y,r,0,Math.PI*2);ctx.fill();
      if(symbol!=='C' && symbol!=='H'){
        ctx.fillStyle='white';ctx.textAlign='center';ctx.textBaseline='middle';
        ctx.font='bold '+Math.max(7,r*.99)+'px sans-serif';ctx.fillText(symbol,x,y+.4);
      }
    }
  }
  function stop(){
    rotating=false; cancelAnimationFrame(frame);pressed('spin',false);
  }
  function reset(){
    stop(); zoom=1; points=mol.xyz; rotate(.16,-.29);
    const extent=i=>Math.max(...points.map(p=>Math.abs(p[i])))+.6;
    scale=Math.min(canvas.clientWidth/(2*extent(0)),canvas.clientHeight/(2*extent(1)),42);
    draw();
  }
  function resizeZoom(by){zoom=Math.min(3,Math.max(.35,zoom*by));draw();}
  el('flat').onclick=()=>{
    stop();el('drawing').hidden=false;el('scene').hidden=true;
    pressed('flat',true);pressed('space',false);el('status').textContent='';
  };
  el('space').onclick=async()=>{
    pressed('flat',false);pressed('space',true);
    if(!mol){
      const submittedRevision=modelRevision;
      el('status').textContent='3D 좌표 계산 중…';
      el('space').disabled=true;
      try{
        const response=await fetch('/api/conformer',{method:'POST',headers:{'Content-Type':'application/json'},
          body:JSON.stringify({smiles:document.querySelector('.structure').dataset.smiles})});
        const data=await response.json();
        if(!response.ok) throw new Error(data.error);
        if(submittedRevision!==modelRevision)return;
        mol=data;
        hydrogens=mol.elements.filter(s=>s!=='H').length<6;
        pressed('hydrogen',hydrogens);
      } catch(error){
        el('flat').click();el('status').textContent=error.message || '3D 생성 실패';return;
      } finally {if(submittedRevision===modelRevision)el('space').disabled=false;}
    }
    if(el('space').getAttribute('aria-pressed')!=='true')return;
    el('scene').hidden=false;el('drawing').hidden=true;
    el('status').textContent=mol.method+' · 드래그로 회전 · 예시 입체 배치 1개';
    reset();
  };
  el('hydrogen').onclick=()=>{hydrogens=!hydrogens;pressed('hydrogen',hydrogens);draw();};
  el('reset').onclick=reset;
  el('larger').onclick=()=>resizeZoom(1.18);
  el('smaller').onclick=()=>resizeZoom(1/1.18);
  el('spin').onclick=()=>{
    if(rotating){stop();return;}
    rotating=true;pressed('spin',true);
    let last=performance.now();
    function tick(now){
      rotate(Math.min(50,now-last)*.00065,0);last=now;draw();
      frame=requestAnimationFrame(tick);
    }
    frame=requestAnimationFrame(tick);
  };
  canvas.onpointerdown=e=>{stop();drag=e;canvas.setPointerCapture(e.pointerId);};
  canvas.onlostpointercapture=()=>{drag=null;};
  canvas.onpointermove=e=>{
    if(!drag || drag.pointerId!==e.pointerId)return;
    rotate((e.clientX-drag.clientX)*.012,(drag.clientY-e.clientY)*.012);drag=e;draw();
  };
  canvas.onwheel=e=>{e.preventDefault();resizeZoom(Math.exp(-e.deltaY*.002));};
  canvas.onkeydown=e=>{
    const arrows={ArrowLeft:[-.15,0],ArrowRight:[.15,0],ArrowUp:[0,.15],ArrowDown:[0,-.15]};
    if(arrows[e.key])rotate(...arrows[e.key]);
    else if(['+','=','-'].includes(e.key))resizeZoom(e.key==='-'? .86:1.16);
    else return;
    e.preventDefault();draw();
  };
  new ResizeObserver(()=>{if(mol && !el('scene').hidden)draw();}).observe(canvas);
  if (bounded) {
    window.MapkMoleculeView = {ready(smiles) {modelRevision++;stop();mol=undefined;points=undefined;el('space').disabled=!smiles;document.querySelector('.structure').dataset.smiles=smiles;el('flat').click();}, draw};
    window.MapkMolecular = {draw};
  } else el('space').click();
})();
