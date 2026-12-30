"""Exploratory paired virtual populations with uniform MEK total variation."""
import math

import numpy as np

from backend.bridge import upstream_drive
from backend.ode_model import TIME, curve, simulate

ASSUMPTIONS = [
    "Mos–MEK–ERK 기준 모형. KRAS·RAF의 직접 반응식은 포함하지 않음.",
    "입력 IC50과 유효 억제 농도의 동일성 가정. 상류 계수 = IC50 / (IC50 + 약물 농도).",
    "Hill 계수 1, 최대 억제 100%, 농도 일정, 시간 지연 없음 가정.",
    "가상 세포의 MEK 총량만 균등분포로 변경. 실제 세포 분포에 맞춘 추정값 아님.",
    "같은 가상 세포의 무처리·처리 조건에 동일한 MEK 총량 및 초기 분율 적용.",
    "외부 환경·세포 생존·증식·약물 내성은 현재 모형의 출력 범위 밖.",
]


def number(payload, name, low, high):
    value = payload.get(name)
    if type(value) not in (int, float) or not low <= value <= high or not math.isfinite(value):
        raise ValueError(f"{name}은 {low}~{high} 범위의 유한한 숫자여야 합니다.")
    return float(value)


def run_population(payload):
    if not isinstance(payload, dict):
        raise ValueError("JSON 객체를 입력해 주세요.")
    dose = number(payload, 'dose_nM', 0, 1e12)
    ic50 = number(payload, 'ic50_nM', 1e-12, 1e12)
    single_scale = number(payload, 'mek_scale', .5, 2)
    low = number(payload, 'mek_min', .5, 2)
    high = number(payload, 'mek_max', .5, 2)
    if low > high:
        raise ValueError("MEK 하한은 상한 이하여야 합니다.")
    count, seed = payload.get('cells'), payload.get('seed')
    if type(count) is not int or not 1 <= count <= 100:
        raise ValueError("가상 세포 수는 1~100의 정수여야 합니다.")
    if type(seed) is not int or not 0 <= seed <= 2**32-1:
        raise ValueError("시드는 0~4294967295의 정수여야 합니다.")
    label, source = payload.get('label', ''), payload.get('source', '')
    kind = payload.get('activity_kind', 'assumed')
    if kind not in ('assumed', 'binding', 'cellular'):
        raise ValueError("활성값 종류를 확인해 주세요.")
    if any(not isinstance(value, str) or len(value) > 300 for value in (label, source)):
        raise ValueError("약물명과 출처는 각각 300자 이내여야 합니다.")

    drive = upstream_drive(dose, ic50)
    scales = np.random.default_rng(seed).uniform(low, high, count)
    controls, treated, cells, visual_cells = [], [], [], []
    visual_indices = np.arange(0, len(TIME), 6)
    for i, scale in enumerate(scales, 1):
        control_states = simulate(1., float(scale))
        treatment_states = control_states if dose == 0 else simulate(drive, float(scale))
        control = control_states[-1]
        treatment = treatment_states[-1]
        def visual_states(states):
            return {name: states[index, visual_indices].round(5).tolist()
                    for name, index in [('mos_p', 1), ('mek_pp', 4), ('erk_pp', 7)]}
        visual_cells.append(dict(cell=i, control=visual_states(control_states),
                                 treated=visual_states(treatment_states)))
        control_auc = float(np.trapezoid(control, TIME))
        treated_auc = float(np.trapezoid(treatment, TIME))
        reduction = 1-treated_auc/control_auc
        controls.append(control)
        treated.append(treatment)
        cells.append(dict(cell=i, mek_scale=float(scale), mek_total_nM=float(300*scale),
            control_auc=control_auc, treated_auc=treated_auc, auc_reduction=reduction,
            peak_nM=float(treatment.max()), peak_s=int(TIME[treatment.argmax()])))

    def band(values):
        quantiles = np.quantile(values, [.1, .5, .9], axis=0)
        return dict(zip(('p10', 'median', 'p90'), quantiles.round(5).tolist()))

    reduction_quantiles = np.quantile([cell['auc_reduction'] for cell in cells], [.1,.5,.9])
    single_control = curve(1., single_scale)
    single_treated = single_control if dose == 0 else curve(drive, single_scale)
    return dict(
        inputs=dict(dose_nM=dose,ic50_nM=ic50,mek_scale=single_scale,mek_min=low,
                    mek_max=high,cells=count,seed=seed,label=label,source=source,activity_kind=kind),
        model='Kholodenko 2000 · BIOMD0000000010', model_version='manual-population-2',
        activity_verification='사용자 입력 · 출처 진위 미검증',
        assumptions=ASSUMPTIONS, biological_validation='KRAS 약물·췌장암 반응에 대한 보정 및 검증 전',
        numerical_checks='각 적분의 성공·유한값·비음수 허용오차·Mos/MEK/ERK 총량 보존 검사 통과',
        visualization=dict(time_s=TIME[visual_indices].tolist(),cells=visual_cells,
            layout='설명용 3D 배치 · 실제 세포 형태·공간·생존 예측 아님',
            color='ERK-PP / 모형 ERK 총량 300 nM',sample_step_s=30),
        drive=drive,time_s=TIME.tolist(),control=band(controls),treated=band(treated),cells=cells,
        single=dict(control=single_control,treated=single_treated,
                    auc_reduction=1-single_treated['auc']/single_control['auc']),
        auc_reduction=dict(zip(('p10','median','p90'),reduction_quantiles.tolist())))
