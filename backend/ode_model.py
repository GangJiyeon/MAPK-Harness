"""Kholodenko 2000, BIOMD0000000010. Concentrations in nM, time in s."""
from functools import lru_cache

import numpy as np
from scipy.integrate import solve_ivp

NAMES = ('Mos', 'Mos-P', 'Mek1', 'Mek1-P', 'Mek1-PP', 'Erk2', 'Erk2-P', 'Erk2-PP')
INITIAL = np.array([90., 10., 280., 10., 10., 280., 10., 10.])
TIME = np.arange(0, 7201, 5)
# Groups whose totals are conserved, and the scale argument that sets each total.
GROUPS = (('mos_scale', slice(0, 2)), ('mek_scale', slice(2, 5)), ('erk_scale', slice(5, 8)))
SCALES = ('mek_scale', 'mos_scale', 'erk_scale', 'phos_scale')


def rates(t, y, drive, phos):
    mos, mp, mek, m1, m2, erk, e1, e2 = y
    # Each flux combines opposing reactions on one phosphorylation step.
    a = drive * 2.5 * mos / ((1 + e2 / 9) * (10 + mos)) - phos * .25 * mp / (8 + mp)
    b = .025 * mp * mek / (15 + mek) - phos * .75 * m1 / (15 + m1)
    c = .025 * mp * m1 / (15 + m1) - phos * .75 * m2 / (15 + m2)
    d = .025 * m2 * erk / (15 + erk) - phos * .5 * e1 / (15 + e1)
    e = .025 * m2 * e1 / (15 + e1) - phos * .5 * e2 / (15 + e2)
    return [-a, a, -b, b-c, c, -d, d-e, e]


def simulate(drive=1., mek_scale=1., *, mos_scale=1., erk_scale=1., phos_scale=1., rtol=1e-9):
    scales = dict(mek_scale=mek_scale, mos_scale=mos_scale,
                  erk_scale=erk_scale, phos_scale=phos_scale)
    if not 0 <= drive <= 1 or any(not .5 <= v <= 2 for v in scales.values()):
        raise ValueError('Invalid input or scale')
    initial = INITIAL.copy()
    for name, group in GROUPS:
        initial[group] *= scales[name]
    sol = solve_ivp(rates, (0, TIME[-1]), initial, args=(drive, phos_scale), method='DOP853',
                    t_eval=TIME, rtol=rtol, atol=rtol * .01)
    y = sol.y
    if not sol.success or not np.isfinite(y).all() or y.min() < -1e-6:
        raise RuntimeError('Integration failed')
    for _, group in GROUPS:
        if np.max(abs(y[group].sum(axis=0) - initial[group].sum())) > 1e-6:
            raise RuntimeError('Mass balance failed')
    return y


@lru_cache(maxsize=256)
def curve(drive, mek_scale, mos_scale=1., erk_scale=1., phos_scale=1.):
    pp = simulate(drive, mek_scale, mos_scale=mos_scale, erk_scale=erk_scale,
                  phos_scale=phos_scale)[-1]
    return dict(values=pp.round(5).tolist(), peak=float(pp.max()),
                peak_s=int(TIME[pp.argmax()]), auc=float(np.trapezoid(pp, TIME)))
