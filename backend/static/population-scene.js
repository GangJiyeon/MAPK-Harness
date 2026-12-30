(() => {
  const get = id => document.getElementById(id);
  const color = fraction => {
    const t = Math.max(0, Math.min(1, fraction));
    return [49 + 184 * t, 117 + 52 * t, 201 - 127 * t].map(v => v / 255);
  };
  // One absolute activity scale for population, intracellular map and legend.
  window.MapkSignalColor = color;

  class CellRenderer {
    constructor(canvas) {
      this.canvas = canvas;
      this.overlay = canvas.parentElement?.querySelector('.cell-selection-overlay');
      this.selectedIndex = -1;
      this.yaw = -.4;
      this.pitch = -.25;
      this.zoom = 1;
      this.gl = canvas.getContext('webgl', {alpha: true, antialias: true});
      if (!this.gl) {
        this.fallback = canvas.getContext('2d');
        get('webglStatus').textContent = this.fallback
          ? 'Canvas 대체 표시 · 같은 좌표·ERK 계산값 사용 · 드래그로 회전 · 세포 선택으로 내부 보기'
          : '그래픽 표시를 사용할 수 없습니다. 신호맵과 수치 결과를 확인하세요.';
        this.bindControls();
        return;
      }
      const gl = this.gl;
      const compile = (kind, source) => {
        const shader = gl.createShader(kind);
        gl.shaderSource(shader, source);
        gl.compileShader(shader);
        if (!gl.getShaderParameter(shader, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(shader));
        return shader;
      };
      const vertex = compile(gl.VERTEX_SHADER, `
        attribute vec3 position;
        uniform mat3 rotation;
        uniform vec3 center;
        uniform float radius, distance, aspect;
        varying vec3 normal, point;
        void main() {
          normal = rotation * position;
          point = rotation * (center + radius * position);
          float z = point.z - distance;
          gl_Position = vec4(point.x * 2.3 / aspect, point.y * 2.3,
                             -1.002002 * z - 0.2002002, -z);
        }`);
      const fragment = compile(gl.FRAGMENT_SHADER, `
        precision mediump float;
        uniform vec3 tint;
        uniform float opacity;
        varying vec3 normal, point;
        void main() {
          vec3 n = normalize(normal);
          vec3 light = normalize(vec3(-0.6,0.8,1.0));
          float diffuse = max(0.0,dot(n,light));
          float specular = pow(max(0.0,dot(n,normalize(light+vec3(0.,0.,1.)))),28.);
          float rim = pow(1.0-abs(n.z),2.);
          vec3 rgb = tint*(0.4+0.55*diffuse)+vec3(specular*0.6+rim*0.18);
          gl_FragColor = vec4(rgb, opacity);
        }`);
      this.program = gl.createProgram();
      gl.attachShader(this.program, vertex);
      gl.attachShader(this.program, fragment);
      gl.linkProgram(this.program);
      if (!gl.getProgramParameter(this.program, gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(this.program));
      gl.useProgram(this.program);
      this.uniforms = Object.fromEntries(['rotation','center','radius','distance','aspect','tint','opacity']
        .map(name => [name, gl.getUniformLocation(this.program, name)]));
      const vertices = [], indices = [], latitudes = 16, longitudes = 24;
      for (let i = 0; i <= latitudes; i++) {
        const theta = Math.PI * i / latitudes;
        for (let j = 0; j <= longitudes; j++) {
          const phi = 2 * Math.PI * j / longitudes;
          vertices.push(Math.sin(theta)*Math.cos(phi), Math.cos(theta), Math.sin(theta)*Math.sin(phi));
        }
      }
      for (let i = 0; i < latitudes; i++) for (let j = 0; j < longitudes; j++) {
        const first = i*(longitudes+1)+j, second = first+longitudes+1;
        indices.push(first, first+1, second, second, first+1, second+1);
      }
      const buffer = gl.createBuffer();
      gl.bindBuffer(gl.ARRAY_BUFFER, buffer);
      gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(vertices), gl.STATIC_DRAW);
      const attribute = gl.getAttribLocation(this.program, 'position');
      gl.enableVertexAttribArray(attribute);
      gl.vertexAttribPointer(attribute, 3, gl.FLOAT, false, 0, 0);
      const indexBuffer = gl.createBuffer();
      gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER, indexBuffer);
      gl.bufferData(gl.ELEMENT_ARRAY_BUFFER, new Uint16Array(indices), gl.STATIC_DRAW);
      this.indexCount = indices.length;
      gl.enable(gl.DEPTH_TEST);
      gl.enable(gl.CULL_FACE);
      gl.enable(gl.BLEND);
      gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA);
      this.bindControls();
    }

    bindControls() {
      const canvas = this.canvas;
      let drag, start;
      canvas.addEventListener('pointerdown', event => {
        drag = [event.clientX, event.clientY];
        start = drag;
        canvas.setPointerCapture(event.pointerId);
      });
      canvas.addEventListener('pointermove', event => {
        if (!drag) {
          if (this.onSelect) {
            this.hoverIndex = this.hitCell(event.clientX,event.clientY)?.i ?? -1;
            canvas.style.cursor = this.hoverIndex >= 0 ? 'pointer' : 'grab';
            this.drawMarkers();
          }
          return;
        }
        this.yaw += (event.clientX-drag[0])*.01;
        this.pitch = Math.max(-1.4, Math.min(1.4, this.pitch+(event.clientY-drag[1])*.01));
        drag = [event.clientX,event.clientY];
        this.onChange?.();
      });
      const release = () => {drag = undefined;};
      canvas.addEventListener('pointerup', event => {
        if (start && Math.hypot(event.clientX-start[0], event.clientY-start[1]) < 5) {
          const hit = this.hitCell(event.clientX,event.clientY);
          if (hit) this.onSelect?.(hit.i);
        }
        start = undefined; release();
      });
      canvas.addEventListener('lostpointercapture', () => {start=undefined;release();});
      canvas.addEventListener('pointercancel', release);
      canvas.addEventListener('pointerleave',()=>{this.hoverIndex=-1;this.drawMarkers();});
      canvas.addEventListener('wheel', event => {
        event.preventDefault();
        this.zoom = Math.max(.65, Math.min(1.8, this.zoom*Math.exp(-event.deltaY*.001)));
        this.onChange?.();
      }, {passive: false});
      canvas.addEventListener('keydown', event => {
        if (!['ArrowLeft','ArrowRight','ArrowUp','ArrowDown','+','-','='].includes(event.key)) return;
        event.preventDefault();
        if (event.key==='ArrowLeft') this.yaw -= .12;
        if (event.key==='ArrowRight') this.yaw += .12;
        if (event.key==='ArrowUp') this.pitch -= .12;
        if (event.key==='ArrowDown') this.pitch += .12;
        if (event.key==='+' || event.key==='=') this.zoom = Math.min(1.8,this.zoom*1.1);
        if (event.key==='-') this.zoom = Math.max(.65,this.zoom/1.1);
        this.onChange?.();
      });
      canvas.addEventListener('webglcontextlost', event => {
        event.preventDefault();
        get('webglStatus').textContent = '3D 그래픽 연결이 중단되었습니다. 페이지를 새로고침해 복구할 수 있습니다.';
      });
    }

    setCells(count, seed) {
      this.selectedIndex=-1;this.hoverIndex=-1;
      let state = (seed ^ 0x9e3779b9) >>> 0;
      const random = () => {
        state = (Math.imul(state,1664525)+1013904223) >>> 0;
        return state/4294967296;
      };
      const extent = Math.cbrt(count)*.9;
      this.positions = [];
      for (let attempts = 0; this.positions.length < count && attempts < 100000; attempts++) {
        const point = [0,0,0].map(() => (2*random()-1)*extent);
        if (Math.hypot(...point)>extent) continue;
        if (this.positions.some(p => Math.hypot(...p.map((v,i) => v-point[i]))<1)) continue;
        this.positions.push(point);
      }
      // Sparse packing gives a bounded deterministic fallback for any seed.
      if (this.positions.length!==count) {
        const side = Math.ceil(Math.cbrt(count));
        this.positions = Array.from({length:count}, (_,i) =>
          [i%side, Math.floor(i/side)%side, Math.floor(i/(side*side))].map(v => (v-(side-1)/2)*1.2));
      }
      if (count===1) this.positions = [[0,0,0]];
      this.extent = Math.max(1.3,extent);
    }

    projectCells() {
      if (!this.positions) return [];
      const c=Math.cos(this.yaw), s=Math.sin(this.yaw), u=Math.cos(this.pitch), v=Math.sin(this.pitch);
      const width=this.canvas.clientWidth, height=this.canvas.clientHeight;
      const distance=this.extent*3.2/this.zoom;
      return this.positions.map(([x,y,z],i) => {
        const xx=c*x+s*z, yy=v*s*x+u*y-v*c*z, zz=-u*s*x+v*y+u*c*z;
        const k=height*1.15/(distance-zz);
        return {i,x:width/2+xx*k,y:height/2-yy*k,z:zz,r:.46*k};
      });
    }

    hitCell(clientX,clientY) {
      const rect=this.canvas.getBoundingClientRect();
      const x=clientX-rect.left,y=clientY-rect.top;
      return this.projectCells().sort((a,b)=>b.z-a.z).find(p=>Math.hypot(x-p.x,y-p.y)<=p.r+4);
    }

    setSelection(index) {this.selectedIndex=index;}

    drawMarkers() {
      if (!this.overlay || !this.canvas.clientWidth || !this.canvas.clientHeight) return;
      this.overlay.setAttribute('viewBox',`0 0 ${this.canvas.clientWidth} ${this.canvas.clientHeight}`);
      const nodes=[];
      const add=(tag,attrs,text)=>{const el=document.createElementNS('http://www.w3.org/2000/svg',tag);for(const [k,v] of Object.entries(attrs))el.setAttribute(k,String(v));if(text)el.textContent=text;nodes.push(el);};
      for (const p of this.projectCells().sort((a,b)=>a.z-b.z)) {
        const selected=p.i===this.selectedIndex,hover=p.i===this.hoverIndex;
        if(selected||hover)add('circle',{cx:p.x,cy:p.y,r:p.r+5,fill:'none',stroke:selected?'#4e76ca':'#9cb5e4','stroke-width':selected?2.5:1.5});
        const y=Math.min(this.canvas.clientHeight-12,p.y+p.r+13);
        add('rect',{x:p.x-10,y:y-9,width:20,height:17,rx:7,fill:selected?'#5277c5':'#ffffffdd'});
        add('text',{x:p.x,y:y+3,'text-anchor':'middle',fill:selected?'white':'#6981aa','font-size':10},String(p.i+1));
      }
      this.overlay.replaceChildren(...nodes);
    }

    drawFallback(fractions) {
      const ctx=this.fallback, canvas=this.canvas;
      if (!ctx || !canvas.clientWidth || !canvas.clientHeight) return;
      const width=canvas.clientWidth, height=canvas.clientHeight, ratio=window.devicePixelRatio || 1;
      canvas.width=Math.round(width*ratio);canvas.height=Math.round(height*ratio);
      ctx.setTransform(ratio,0,0,ratio,0,0);ctx.clearRect(0,0,width,height);
      for (const {i,x,y,r} of this.projectCells().sort((a,b) => a.z-b.z)) {
        const rgb=color(fractions[i]).map(v => Math.round(v*255));
        const fill=ctx.createRadialGradient(x-r*.32,y-r*.38,0,x,y,r);
        fill.addColorStop(0,'rgba(255,255,255,.96)');
        fill.addColorStop(.5,`rgba(${rgb},.12)`);fill.addColorStop(1,`rgba(${rgb},.35)`);
        ctx.fillStyle=fill;ctx.beginPath();ctx.arc(x,y,r,0,Math.PI*2);ctx.fill();
        ctx.lineWidth=1.2;ctx.strokeStyle=`rgba(${rgb},.55)`;ctx.stroke();
        const nucleus=ctx.createRadialGradient(x-r*.13,y-r*.13,0,x,y,r*.31);
        nucleus.addColorStop(0,'#ffffff');nucleus.addColorStop(1,`rgb(${rgb})`);
        ctx.fillStyle=nucleus;ctx.beginPath();ctx.arc(x,y,r*.31,0,Math.PI*2);ctx.fill();
        if(!this.overlay){ctx.fillStyle='#7085a8';ctx.font='9px system-ui';ctx.textAlign='center';ctx.fillText(String(i+1),x,y+r+12);}
      }
    }

    draw(fractions) {
      if (!this.positions) return;
      if (!this.gl) {this.drawFallback(fractions);this.drawMarkers();return;}
      const gl = this.gl, canvas = this.canvas;
      const width = canvas.clientWidth, height = canvas.clientHeight, ratio = window.devicePixelRatio || 1;
      if (!width || !height) return;
      const w = Math.round(width*ratio), h = Math.round(height*ratio);
      if (canvas.width!==w || canvas.height!==h) {canvas.width=w; canvas.height=h;}
      gl.viewport(0,0,w,h);
      gl.clearColor(0,0,0,0);
      gl.depthMask(true);
      this.drawMarkers();
      gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);
      gl.useProgram(this.program);
      const c=Math.cos(this.yaw), s=Math.sin(this.yaw), u=Math.cos(this.pitch), v=Math.sin(this.pitch);
      const rotation = [c,v*s,-u*s, 0,u,v, s,-v*c,u*c];
      gl.uniformMatrix3fv(this.uniforms.rotation,false,new Float32Array(rotation));
      gl.uniform1f(this.uniforms.distance,this.extent*3.2/this.zoom);
      gl.uniform1f(this.uniforms.aspect,width/height);
      const sphere = (index, radius, opacity) => {
        gl.uniform3fv(this.uniforms.center,new Float32Array(this.positions[index]));
        gl.uniform3fv(this.uniforms.tint,new Float32Array(color(fractions[index])));
        gl.uniform1f(this.uniforms.radius,radius);
        gl.uniform1f(this.uniforms.opacity,opacity);
        gl.drawElements(gl.TRIANGLES,this.indexCount,gl.UNSIGNED_SHORT,0);
      };
      // Solid illustrative nuclei, then transparent outer spheres in depth order.
      this.positions.forEach((_,i) => sphere(i,.23,1));
      gl.depthMask(false);
      const order = this.positions.map((point,i) => ({i,z:-u*s*point[0]+v*point[1]+u*c*point[2]}))
        .sort((a,b) => a.z-b.z);
      order.forEach(({i}) => sphere(i,.46,.27));
      gl.depthMask(true);
    }
  }

  // Shared renderer for the drug journey; existing population controller unchanged.
  window.MapkCellRenderer = CellRenderer;
  window.PopulationScene = class {
    constructor() {
      this.canvas = get('cellScene');
      try {
        this.renderer = new CellRenderer(this.canvas);
        this.renderer.onChange = () => this.draw();
      } catch (error) {
        get('webglStatus').textContent = '3D 표시 초기화 실패 · 신호맵과 수치 결과를 확인하세요.';
      }
      this.frame = 0;
      get('playScene').onclick = () => this.playing ? this.stop() : this.play();
      get('sceneTime').oninput = () => {this.stop(); this.frame=Number(get('sceneTime').value); this.draw();};
      get('sceneCondition').onchange = get('sceneCell').onchange = () => this.draw();
      get('resetScene').onclick = () => {
        this.stop(); this.frame=0;
        if (this.renderer) {this.renderer.yaw=-.4; this.renderer.pitch=-.25; this.renderer.zoom=1;}
        this.draw();
      };
      document.addEventListener('visibilitychange', () => {if (document.hidden) this.stop();});
      new ResizeObserver(() => this.draw()).observe(this.canvas);
    }

    clear() {
      this.stop();
      this.data = undefined;
    }

    setResult(result) {
      this.clear();
      this.data = result;
      this.frame = 0;
      this.renderer?.setCells(result.cells.length,result.inputs.seed);
      get('sceneTime').max = result.visualization.time_s.length-1;
      get('sceneCondition').value = 'treated';
      get('sceneCell').replaceChildren(...result.cells.map((cell,i) => {
        const option = document.createElement('option');
        option.value=i;
        option.textContent='세포 '+cell.cell;
        return option;
      }));
      this.draw();
    }

    stop() {
      this.playing=false;
      cancelAnimationFrame(this.animation);
      get('playScene').textContent='재생';
      get('playScene').setAttribute('aria-pressed','false');
    }

    play() {
      if (!this.data) return;
      if (this.frame>=this.data.visualization.time_s.length-1) this.frame=0;
      this.draw();
      this.playing=true;
      get('playScene').textContent='일시정지';
      get('playScene').setAttribute('aria-pressed','true');
      let last=0;
      const tick = now => {
        if (!this.playing) return;
        if (now-last>=80) {
          this.frame=Math.min(this.frame+1,this.data.visualization.time_s.length-1);
          this.draw();
          if (this.frame>=this.data.visualization.time_s.length-1) {this.stop();return;}
          last=now;
        }
        this.animation=requestAnimationFrame(tick);
      };
      this.animation=requestAnimationFrame(tick);
    }

    draw() {
      if (!this.data || get('results').hidden) return;
      const condition=get('sceneCondition').value, index=Number(get('sceneCell').value);
      const result=this.data, visuals=result.visualization;
      this.frame=Math.min(this.frame,visuals.time_s.length-1);
      get('sceneTime').value=this.frame;
      get('visualTime').textContent=(visuals.time_s[this.frame]/60).toFixed(1)+'분';
      const fractions=visuals.cells.map(cell => cell[condition].erk_pp[this.frame]/300);
      this.renderer?.draw(fractions);
      const cell=result.cells[index], active=visuals.cells[index][condition];
      get('selectedCellSummary').textContent='세포 '+cell.cell+' · MEK 총량 '+cell.mek_total_nM.toFixed(1)+
        ' nM · ERK-PP '+active.erk_pp[this.frame].toFixed(2)+' nM ('+(100*fractions[index]).toFixed(1)+'%)';
      this.map(active,cell,condition);
    }

    map(active,cell,condition) {
      const canvas=get('signalMap'), width=canvas.clientWidth, height=canvas.clientHeight;
      if (!width || !height) return;
      const ratio=window.devicePixelRatio || 1;
      canvas.width=Math.round(width*ratio);canvas.height=Math.round(height*ratio);
      const ctx=canvas.getContext('2d');
      ctx.setTransform(ratio,0,0,ratio,0,0);
      ctx.clearRect(0,0,width,height);
      const scale=Math.min(width/400,height/390);
      ctx.translate((width-400*scale)/2,(height-390*scale)/2);
      ctx.scale(scale,scale);
      ctx.font='13px system-ui';ctx.textAlign='center';
      ctx.fillStyle='#ecf1ff';ctx.fillRect(38,12,224,35);
      ctx.fillStyle='#355bd9';
      ctx.fillText('상류 연결 가정 ×'+(condition==='control'?1:this.data.drive).toPrecision(3),150,35);
      ctx.strokeStyle='#7794c5';ctx.lineWidth=2;ctx.setLineDash([5,4]);
      ctx.beginPath();ctx.moveTo(150,47);ctx.lineTo(150,69);ctx.stroke();ctx.setLineDash([]);
      const names=['Mos-P','MEK-PP','ERK-PP'],values=[active.mos_p[this.frame],active.mek_pp[this.frame],active.erk_pp[this.frame]];
      const totals=[100,cell.mek_total_nM,300];
      for (let i=0;i<3;i++) {
        const y=100+i*105;
        if (i<2) {
          ctx.strokeStyle='#96a8c3';ctx.lineWidth=2;
          ctx.beginPath();ctx.moveTo(150,y+30);ctx.lineTo(150,y+74);ctx.stroke();
          ctx.beginPath();ctx.moveTo(144,y+68);ctx.lineTo(150,y+76);ctx.lineTo(156,y+68);ctx.stroke();
        }
        const rgb=color(values[i]/totals[i]).map(v => Math.round(v*255));
        ctx.fillStyle='rgb('+rgb.join(',')+')';
        ctx.beginPath();ctx.arc(150,y,29,0,Math.PI*2);ctx.fill();
        ctx.fillStyle='#20304c';ctx.textAlign='right';ctx.fillText(names[i],104,y+4);
        ctx.textAlign='left';ctx.fillText(values[i].toFixed(2)+' nM',190,y+4);
      }
      ctx.strokeStyle='#94a1b7';ctx.lineWidth=1.5;
      ctx.beginPath();ctx.moveTo(150,340);ctx.bezierCurveTo(380,390,385,40,176,87);ctx.stroke();
      ctx.beginPath();ctx.moveTo(173,80);ctx.lineTo(179,94);ctx.stroke();
      ctx.textAlign='right';ctx.fillStyle='#596883';ctx.font='11px system-ui';
      ctx.fillText('ERK 음성 피드백',389,210);
      ctx.textAlign='center';ctx.fillText('실선은 기준 모형 · 점선은 약물 연결 가정',200,370);
    }
  };
})();
