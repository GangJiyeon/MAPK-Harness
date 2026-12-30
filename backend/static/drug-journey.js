(() => {
  'use strict';
  const get = id => document.getElementById(id);
  window.DrugJourney = class {
    constructor() {
      this.frame = 0;
      try {
        this.before = new window.MapkCellRenderer(get('journeyBefore'));
        this.after = new window.MapkCellRenderer(get('journeyAfter'));
        const sync = (from, to) => {
          to.yaw = from.yaw; to.pitch = from.pitch; to.zoom = from.zoom;
          this.draw();
        };
        const selectCell = index => this.inspectCell(index);
        this.before.onSelect = this.after.onSelect = selectCell;
        this.before.onChange = () => sync(this.before, this.after);
        this.after.onChange = () => sync(this.after, this.before);
      } catch (error) {
        get('webglStatus').textContent = '3D 표시를 사용할 수 없습니다. 아래 내부 신호와 수치 설명은 계속 볼 수 있습니다.';
      }
      get('journeyPlay').addEventListener('click', () => this.playing ? this.stop() : this.play());
      get('journeyTime').addEventListener('input', () => {
        this.stop(); this.frame = Number(get('journeyTime').value); this.draw();
      });
      get('journeyCell').addEventListener('change', () => this.inspectCell(Number(get('journeyCell').value)));
      get('journeyReset').addEventListener('click', () => {this.stop(); this.frame = 0; this.draw();});
      document.addEventListener('visibilitychange', () => {if (document.hidden) this.stop();});
      new ResizeObserver(() => this.draw()).observe(get('journeyBefore'));
    }
    clear() { this.stop(); this.data = undefined; this.selectedIndex = undefined; }
    inspectCell(index) {
      if (!this.data || !Number.isInteger(index) || index < 0 || index >= this.data.response_comparison.protein.groups.length) return;
      this.stop();
      this.selectedIndex = index;
      get('journeyCell').value = index;
      window.MapkWorkspace?.setView('inside');
      this.draw();
      get('selectedCellTitle').focus({preventScroll:true});
      if (window.matchMedia('(max-width: 900px)').matches) get('observation').scrollIntoView({behavior:window.matchMedia('(prefers-reduced-motion: reduce)').matches?'auto':'smooth',block:'start'});
    }
    stop() {
      this.playing = false;
      cancelAnimationFrame(this.animation);
      get('journeyPlay').textContent = '변화 재생';
      get('journeyPlay').setAttribute('aria-pressed', 'false');
    }
    setResult(data) {
      this.clear(); this.data = data; this.frame = 0;
      const groups = data.response_comparison.protein.groups;
      this.before?.setCells(groups.length, data.inputs.seed);
      this.after?.setCells(groups.length, data.inputs.seed);
      get('journeyDrug').textContent = `${data.inputs.label || '입력 약물'} · ${data.inputs.dose_nM} nM`;
      get('journeyTime').max = data.visual_time_s.length - 1;
      get('journeyCell').replaceChildren(...groups.map((g, i) => {
        const option = document.createElement('option'); option.value = i;
        option.textContent = `가상 세포 ${i + 1} · MEK ${g.mek_total_nM.toFixed(1)} nM`;
        return option;
      }));
      this.draw();
      if (!window.matchMedia('(prefers-reduced-motion: reduce)').matches) this.play();
    }
    play() {
      if (!this.data) return;
      if (this.playing) this.stop();
      if (this.frame >= this.data.visual_time_s.length - 1) this.frame = 0;
      this.draw();
      this.playing = true;
      get('journeyPlay').textContent = '일시정지';
      get('journeyPlay').setAttribute('aria-pressed', 'true');
      let last;
      const tick = now => {
        if (!this.playing) return;
        if (last === undefined) last = now;
        if (now - last >= 80) {
          this.frame++;
          this.draw(); last = now;
          if (this.frame >= this.data.visual_time_s.length - 1) {this.stop(); return;}
        }
        this.animation = requestAnimationFrame(tick);
      };
      this.animation = requestAnimationFrame(tick);
    }
    draw() {
      if (!this.data || get('ssaResults').hidden) return;
      const data = this.data, groups = data.response_comparison.protein.groups;
      this.frame = Math.min(this.frame, data.visual_time_s.length - 1);
      const index = Number(get('journeyCell').value), group = groups[index];
      if (!group) return;
      get('journeyTime').value = this.frame;
      const time = (data.visual_time_s[this.frame] / 60).toFixed(1);
      get('journeyTimeLabel').textContent = time + '분';
      this.before?.setSelection?.(this.selectedIndex ?? -1);
      this.after?.setSelection?.(this.selectedIndex ?? -1);
      this.before?.draw(groups.map(g => g.control.erk_pp[this.frame] / g.erk_total_nM));
      this.after?.draw(groups.map(g => g.treated.erk_pp[this.frame] / g.erk_total_nM));
      const meanActivity = condition => 100 * groups.reduce((sum,g) => sum + g[condition].erk_pp[this.frame] / g.erk_total_nM, 0) / groups.length;
      get('journeyActivity').textContent = `${time}분 · ${groups.length}개 ODE 표시의 평균 순간 ERK 활성: 대조 ${meanActivity('control').toFixed(1)}% / 처리 가정 ${meanActivity('treated').toFixed(1)}%`;
      const fixedMek = groups.every(g => g.mek_total_nM === groups[0].mek_total_nM);
      get('journeySceneScope').textContent = `${groups.length}개 표시는 MEK 양을 ${fixedMek?'고정한':'달리한'} ODE 계산입니다. Gillespie 반복은 상세 보고서에서 확인합니다.`;
      const totals = [group.mos_total_nM, group.mek_total_nM, group.erk_total_nM];
      for (const [prefix, condition] of [['before', 'control'], ['after', 'treated']]) {
        ['Mos', 'Mek', 'Erk'].forEach((name, j) => {
          const key = ['mos_p', 'mek_pp', 'erk_pp'][j];
          const f = group[condition][key][this.frame] / totals[j];
          const rgb = window.MapkSignalColor?.(f);
          get(prefix + name).style.fill = rgb ? `rgb(${rgb.map(v => Math.round(v*255)).join(',')})` : `hsl(${215 - 175*f} 75% ${93 - 24*f}%)`;
          get(prefix + name + 'Value').textContent = (100*f).toFixed(1) + '%';
        });
      }
      get('selectedCellTitle').textContent = `가상 세포 ${index + 1} 내부 신호`;
      get('selectedCellContext').textContent = `${time}분 관찰 · MEK 총량 ${group.mek_total_nM.toFixed(1)} nM · 집단과 같은 계산값`;
      const control = group.control.erk_pp[this.frame] / group.erk_total_nM;
      const treated = group.treated.erk_pp[this.frame] / group.erk_total_nM;
      for (const [prefix, value, amount] of [['Control',control,group.control.erk_pp[this.frame]],['Treated',treated,group.treated.erk_pp[this.frame]]]) {
        get('selected'+prefix+'Erk').textContent = (100*value).toFixed(1)+'%';
        get('selected'+prefix+'Amount').textContent = amount.toFixed(2)+' nM / '+group.erk_total_nM.toFixed(1)+' nM';
        get('selected'+prefix+'Bar').style.width = (100*Math.max(0,Math.min(1,value)))+'%';
      }
      const delta = 100*(treated-control);
      get('selectedCellDelta').textContent = `이 시각의 ERK 활성 차이(처리−대조) ${delta>0?'+':''}${delta.toFixed(1)}%p`;
      get('journeyCellNote').textContent = '같은 단백질 양 · 같은 시각 · 투여 조건만 비교';
      const reduction = 100 * group.reduction;
      get('journeyExplanation').textContent = `선택한 가상 세포의 ${data.inputs.duration_min}분 누적 ERK 활성은 약물 없는 자극 유지 조건보다 ${Math.abs(reduction).toFixed(1)}% ${reduction >= 0 ? '낮게' : '높게'} 계산됐습니다. 현재 색은 선택 시점의 순간 활성입니다. 대조군도 진동하므로 색의 높낮이와 구간 누적 결과가 다를 수 있습니다.`;
    }
  };
})();
