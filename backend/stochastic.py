"""Direct SSA for an explicitly assumed reduced MAPK jump model.

Saturation propensities define this jump model; their microscopic accuracy is
not implied. Omega is molecules per nM, not a measured cellular volume.
"""
import math
import random
import time

import numpy as np
from scipy.integrate import solve_ivp

from backend.bridge import upstream_drive
from backend.ode_model import INITIAL, NAMES, rates
from backend.population import number

VERSION = 'reduced-mapk-ssa-1'
AVOGADRO = 6.02214076e23
MAX_EVENTS = 2_000_000
# Original SBML order J0 ... J9. Catalysts are not consumed.
PAIRS = ((0, 1), (1, 0), (2, 3), (3, 4), (4, 3),
         (3, 2), (5, 6), (6, 7), (7, 6), (6, 5))
ASSUMPTIONS = [
    '축약 Mos–MEK–ERK 반응계. 명시적 KRAS·RAF·약물 결합 없음.',
    '미카엘리스–멘텐 및 피드백 식을 유효 발생률로 사용하는 가정. 미시 반응 잡음 검증 전.',
    '시스템 크기 Ω는 nM당 분자 수. 선택값은 계산 실험용이며 실제 세포 부피의 측정값이 아님.',
    'SSA는 동일 총량·초기 분자 수에서 독립 반복. 별도 ODE에서 MEK 총량 차이만 비교.',
    '상류 배율 IC50/(IC50+농도), 일정 노출·Hill 계수 1·최대 억제 100% 가정.',
    '같은 초기 농도의 ODE와 비교. 비선형 반응에서 SSA 평균과 ODE의 일치는 보장되지 않음.',
    '분포는 가정한 모형 내 반복 변동. 실제 환자·암세포 반응 또는 예측 신뢰구간이 아님.',
]


def propensities(n, omega, drive):
    """Omega * v(n/Omega), nonnegative reduced event rates in 1/s."""
    mos, mp, mek, m1, m2, erk, e1, e2 = n
    k = 15 * omega
    return [
        omega * drive * 2.5 * mos / ((1 + e2 / (9 * omega)) * (10 * omega + mos)),
        omega * .25 * mp / (8 * omega + mp),
        .025 * mp * mek / (k + mek),
        .025 * mp * m1 / (k + m1),
        omega * .75 * m2 / (k + m2),
        omega * .75 * m1 / (k + m1),
        .025 * m2 * erk / (k + erk),
        .025 * m2 * e1 / (k + e1),
        omega * .5 * e2 / (k + e2),
        omega * .5 * e1 / (k + e1),
    ]


def integer_initial(omega, mek_scale):
    """Largest-remainder allocation, preserving each rounded group total."""
    target = INITIAL.copy() * omega
    target[2:5] *= mek_scale
    counts = np.zeros(8, dtype=np.int64)
    for start, stop in ((0, 2), (2, 5), (5, 8)):
        desired = target[start:stop]
        group = np.floor(desired).astype(np.int64)
        remainder = int(math.floor(float(desired.sum()) + .5)) - int(group.sum())
        order = np.argsort(-(desired - group), kind='stable')
        group[order[:remainder]] += 1
        counts[start:stop] = group
    return counts


def direct_ssa(initial, propensity, pairs, times, rng, max_events):
    """Exact direct SSA for the specified jump process, right-continuous output.

    Integrates ERK-PP count-time exactly between events. No tau-leaping,
    interpolation of jumps, truncation of successful runs, or wall-time cutoff.
    """
    n = list(map(int, initial))
    output = np.empty((len(n), len(times)), dtype=np.int64)
    t, index, events, area = 0., 0, 0, 0.
    end = float(times[-1])
    while index < len(times):
        a = propensity(n)
        if any(not math.isfinite(v) or v < 0 for v in a):
            raise RuntimeError('Invalid propensity')
        total = sum(a)
        next_t = t + rng.expovariate(total) if total > 0 else math.inf
        area += n[-1] * (min(next_t, end) - t)
        while index < len(times) and times[index] < next_t:
            output[:, index] = n
            index += 1
        if next_t > end:
            break
        if events >= max_events:
            raise RuntimeError('event_budget')
        threshold = rng.random() * total
        cumulative = 0.
        selected = None
        for j, value in enumerate(a):
            cumulative += value
            if threshold < cumulative:
                selected = j
                break
        if selected is None:
            raise RuntimeError('Reaction selection failed')
        source, destination = pairs[selected]
        if n[source] <= 0:
            raise RuntimeError('Impossible reaction')
        n[source] -= 1
        n[destination] += 1
        t = next_t
        events += 1
    return output, events, area


def _summary(values):
    values = np.asarray(values, dtype=float)
    sd = float(values.std(ddof=1))
    return dict(mean=float(values.mean()), sd=sd, mcse=sd / math.sqrt(len(values)),
                p10=float(np.quantile(values, .1)), p90=float(np.quantile(values, .9)))


def ode_states(initial, drive, times):
    """Matched deterministic reference on the same observation grid."""
    sol = solve_ivp(rates, (0, times[-1]), initial, args=(drive, 1.),
                    method='DOP853', t_eval=times, rtol=1e-9, atol=1e-11)
    if not sol.success or not np.isfinite(sol.y).all() or sol.y.min() < -1e-6:
        raise RuntimeError('ODE reference failed')
    for a, b in ((0, 2), (2, 5), (5, 8)):
        if not np.allclose(sol.y[a:b].sum(axis=0), initial[a:b].sum(), rtol=0, atol=1e-6):
            raise RuntimeError('ODE reference conservation failed')
    return sol.y


def ode_auc(initial, drive, times):
    return float(np.trapezoid(ode_states(initial, drive, times)[-1], times))


def response_comparison(payload, omega, scale, drive, times, initial, ode_treated_auc, records):
    """Two isolated experiments, not a causal variance decomposition."""
    low = number(dict(mek_min=payload.get('mek_min', max(.5, .8 * scale))), 'mek_min', .5, 2)
    high = number(dict(mek_max=payload.get('mek_max', min(2., 1.2 * scale))), 'mek_max', .5, 2)
    if not low <= scale <= high:
        raise ValueError('MEK 하한 ≤ 기준 MEK 배수 ≤ 상한이 되도록 입력해 주세요.')
    control_auc = ode_auc(initial, 1., times)
    if control_auc <= 0:
        raise RuntimeError('Nonpositive control reference')
    reductions = [1 - r['sampled_auc'] / control_auc for r in records]
    groups = []
    cache = {}
    for value in low + (np.arange(8) + .5) / 8 * (high - low):
        counts = integer_initial(omega, float(value))
        key = tuple(counts)
        if key not in cache:
            effective = counts / omega
            untreated_states = ode_states(effective, 1., times)
            treated_states = untreated_states if drive == 1 else ode_states(effective, drive, times)
            untreated = float(np.trapezoid(untreated_states[-1], times))
            treated = float(np.trapezoid(treated_states[-1], times))
            if untreated <= 0:
                raise RuntimeError('Nonpositive group reference')
            def active(states):
                return {name: states[j, ::6].round(5).tolist()
                        for name, j in [('mos_p', 1), ('mek_pp', 4), ('erk_pp', 7)]}
            cache[key] = (untreated, treated, active(untreated_states), active(treated_states))
        untreated, treated, control_visual, treated_visual = cache[key]
        groups.append(dict(mek_scale=float(value), mek_total_nM=float(counts[2:5].sum() / omega),
                           mos_total_nM=float(counts[:2].sum() / omega),
                           erk_total_nM=float(counts[5:].sum() / omega),
                           reduction=1 - treated / untreated, control=control_visual, treated=treated_visual))
    return dict(endpoint='1 - treated AUC / matched untreated ODE AUC',
        integration='5-second observation grid, trapezoidal AUC',
        mek_min=low, mek_max=high, reference_mek_scale=scale,
        control_ode_auc=control_auc, ode_reduction=1 - ode_treated_auc / control_auc,
        reaction=dict(**_summary(reductions), values=reductions),
        protein=dict(sd=float(np.std([g['reduction'] for g in groups], ddof=0)), groups=groups),
        scope='MEK-only ODE variation versus fixed-MEK SSA variation. Not additive variance shares.',
        limitations=['무처리 기준은 각 MEK의 고정 ODE. 처리군 반응 잡음만 비교.',
            '약물 농도 0에서도 확률 궤적과 ODE 기준의 차이로 감소율이 0이 아닐 수 있음. 약효의 증거가 아님.',
            '단백질 양 비교는 MEK만 변경한 8개 균등 중간 분위점. 실제 세포 분포 아님.',
            '현재 입력으로 계산한 분리 실험. 앞선 864회 혼합 실험의 재실행이나 기여율 분해가 아님.',
            '반응 변동과 단백질 양 차이를 함께 넣은 인과 기여율 또는 실험 검증 결과가 아님.'])


def run_stochastic(payload):
    if not isinstance(payload, dict):
        raise ValueError('JSON 객체를 입력해 주세요.')
    dose = number(payload, 'dose_nM', 0, 1e12)
    ic50 = number(payload, 'ic50_nM', 1e-12, 1e12)
    scale = number(payload, 'mek_scale', .5, 2)
    omega = number(payload, 'omega', .1, 10)
    duration = number(payload, 'duration_min', 5, 120)
    repeats, seed = payload.get('repeats'), payload.get('seed')
    if type(repeats) is not int or not 2 <= repeats <= 50:
        raise ValueError('반복 수는 2~50의 정수여야 합니다.')
    if type(seed) is not int or not 0 <= seed <= 2**32 - 1:
        raise ValueError('시드는 0~4294967295의 정수여야 합니다.')
    label = payload.get('label', '')
    source = payload.get('source', '')
    kind = payload.get('activity_kind', 'assumed')
    if any(not isinstance(v, str) or len(v) > 300 for v in (label, source)):
        raise ValueError('약물명·출처는 300자 이내의 문자열이어야 합니다.')
    if kind not in ('assumed', 'binding', 'cellular'):
        raise ValueError('활성값 종류를 확인해 주세요.')
    low = number(dict(mek_min=payload.get('mek_min', max(.5, .8 * scale))), 'mek_min', .5, 2)
    high = number(dict(mek_max=payload.get('mek_max', min(2., 1.2 * scale))), 'mek_max', .5, 2)
    if not low <= scale <= high:
        raise ValueError('MEK 하한 ≤ 기준 MEK 배수 ≤ 상한이 되도록 입력해 주세요.')
    start = time.perf_counter()
    drive = upstream_drive(dose, ic50)
    end = duration * 60
    times = np.unique(np.append(np.arange(0, end, 5.), end))
    initial = integer_initial(omega, scale)
    effective = initial.astype(float) / omega
    ode = solve_ivp(rates, (0, end), effective, args=(drive, 1.),
                    method='DOP853', t_eval=times, rtol=1e-9, atol=1e-11)
    if not ode.success or not np.isfinite(ode.y).all() or ode.y.min() < -1e-6:
        raise RuntimeError('ODE failed')
    for a, b in ((0, 2), (2, 5), (5, 8)):
        if not np.allclose(ode.y[a:b].sum(axis=0), effective[a:b].sum(), rtol=0, atol=1e-6):
            raise RuntimeError('ODE conservation failed')
    streams = np.random.SeedSequence(seed).spawn(repeats)
    trajectories, records, events = [], [], 0
    def propensity(n):
        return propensities(n, omega, drive)
    for i, stream in enumerate(streams):
        child_seed = int(stream.generate_state(1, dtype=np.uint64)[0])
        counts, used, area = direct_ssa(initial, propensity, PAIRS, times,
                                        random.Random(child_seed), MAX_EVENTS - events)
        events += used
        for a, b in ((0, 2), (2, 5), (5, 8)):
            if not np.all(counts[a:b].sum(axis=0) == initial[a:b].sum()):
                raise RuntimeError('SSA conservation failed')
        if counts.min() < 0:
            raise RuntimeError('Negative counts')
        values = counts[-1].astype(float) / omega
        trajectories.append(values)
        # Strings preserve uint64 seeds through browser JSON parse/export.
        records.append(dict(repeat=i + 1, seed=str(child_seed), events=used,
            values=values.round(5).tolist(), auc=area / omega,
            sampled_auc=float(np.trapezoid(values, times)),
            active_states={name: (counts[j, ::6] / omega).round(5).tolist()
                           for name, j in [('mos_p', 1), ('mek_pp', 4), ('erk_pp', 7)]}))
    matrix = np.array(trajectories)
    quantiles = np.quantile(matrix, [.1, .5, .9], axis=0)
    mean = matrix.mean(axis=0)
    ode_auc = float(np.trapezoid(ode.y[-1], times))
    comparison = response_comparison(payload, omega, scale, drive, times, effective, ode_auc, records)
    return dict(model_version=VERSION, algorithm='Gillespie direct SSA · reduced propensities',
        inputs=dict(dose_nM=dose, ic50_nM=ic50, mek_scale=scale, omega=omega,
                    duration_min=duration, repeats=repeats, seed=seed,
                    mek_min=low, mek_max=high, label=label, source=source, activity_kind=kind),
        drive=drive, species=list(NAMES), initial_counts=initial.tolist(),
        requested_initial_nM=(INITIAL * np.array([1, 1, scale, scale, scale, 1, 1, 1])).tolist(),
        effective_initial_nM=effective.tolist(),
        equivalent_volume_fL=omega / (1e-9 * AVOGADRO) * 1e15,
        time_s=times.tolist(), visual_time_s=times[::6].tolist(),
        ode=dict(values=ode.y[-1].round(5).tolist(), auc=ode_auc),
        ssa=dict(mean=mean.round(5).tolist(), p10=quantiles[0].round(5).tolist(),
                 median=quantiles[1].round(5).tolist(), p90=quantiles[2].round(5).tolist(),
                 mean_mcse=(matrix.std(axis=0, ddof=1) / math.sqrt(repeats)).round(5).tolist()),
        trajectories=records, auc=_summary([r['auc'] for r in records]),
        sampled_auc=_summary([r['sampled_auc'] for r in records]),
        response_comparison=comparison,
        comparison=dict(mean_curve_rmse_nM=float(np.sqrt(np.mean((mean - ode.y[-1])**2))),
                        note='곡선 차이는 일치 여부의 진단값이며 생물학적 정확도 점수가 아님.'),
        computation=dict(events=events, event_limit=MAX_EVENTS, completed_repeats=repeats,
                         elapsed_s=round(time.perf_counter() - start, 3)),
        numerical_checks='정수·비음수 상태, 반응별 기질 검사, Mos/MEK/ERK 총량 보존, ODE 적분 검사 통과',
        assumptions=ASSUMPTIONS)
