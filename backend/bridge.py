"""The one assumed drug-to-signal mapping, in a single place.

Every route that turns a concentration and a potency into an upstream
activity multiplier calls `upstream_drive`. The mapping equates a measured
IC50 with the model's upstream half-inhibition concentration.

That equality is an assumption, not a calibration. The cellular RF endpoint
is a reported 3 h AGS pERK IC50 from a four-parameter fit, while the default
simulation summarises a 120-minute ERK AUC, so the two are not the same
quantity and a 50% change in upstream input does not imply a 50% drop in ERK
output. Solving for a multiplier that makes them agree was investigated and
rejected: the 3 h endpoint crossed the half-response level fifteen times in
the oscillatory ODE.

See study/41-g12d-bridge.md, study/44-bridge-sensitivity.md and
docs/adr/ADR-014-current-scope-closure.md.
"""

VERSION = 'cellular-reference-bridge-1'
STATUS = 'assumed_not_calibrated'
CONCENTRATION_MULTIPLIER = 1.
HILL_SLOPE = 1.
FORMULA = ('drive = 1 / (1 + (dose_nM / (concentration_multiplier * cellular_ic50_nM))'
           ' ** hill_slope)')


def upstream_drive(dose_nM, ic50_nM):
    """Upstream activity multiplier in [0, 1] at the reference multiplier and slope.

    Evaluated as ic50 / (ic50 + dose): at multiplier 1 and slope 1 this is the
    same mapping as FORMULA, and it is the exact expression the stored reports
    and the harness drive check were recorded against. The exploratory
    multiplier and slope grid lives in notebooks/58_bridge_sensitivity.py and
    is not part of the served path.
    """
    return ic50_nM / (ic50_nM + dose_nM)
