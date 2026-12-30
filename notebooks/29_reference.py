"""Run from the repository root with python -m notebooks.29_reference."""
from pathlib import Path

import COPASI
import numpy as np
from scipy.signal import find_peaks

from backend.ode_model import TIME, NAMES, simulate


def reference():
    model = COPASI.CRootContainer.addDatamodel()
    if not model.importSBML('data/models/BIOMD0000000010.xml'):
        raise RuntimeError('SBML import failed')
    task = model.getTask('Time-Course')
    problem = task.getProblem()
    problem.setDuration(float(TIME[-1]))
    problem.setStepNumber(len(TIME) - 1)
    problem.setTimeSeriesRequested(True)
    task.getMethod().getParameter("Relative Tolerance").setDblValue(1e-10)
    if not task.process(True):
        raise RuntimeError('COPASI time course failed')
    series = task.getTimeSeries()
    cols = {series.getTitle(i): i for i in range(series.getNumVariables())}
    return np.array([[series.getConcentrationData(j, cols[name]) for name in ('Time', *NAMES)]
                     for j in range(series.getRecordedSteps())])


def main():
    ref = reference()
    np.testing.assert_allclose(ref[:, 0], TIME)
    out = Path('data/processed/kholodenko_reference.csv')
    out.parent.mkdir(exist_ok=True, parents=True)
    np.savetxt(out, ref, delimiter=',', header=','.join(('time_s', *NAMES)), comments='')
    y = simulate()
    error = abs(y - ref[:, 1:].T)
    pp = ref[:, -1]
    peaks = find_peaks(pp, prominence=1)[0]
    print('peak times (s)', TIME[peaks], 'peak values (nM)', pp[peaks])
    print('end (nM)', pp[-1], 'last 1800s range', np.ptp(pp[-361:]))
    print('max error per species (nM)', error.max(axis=1))
    delta = np.max(abs(y - simulate(rtol=1e-10)))
    print('tolerance check (nM)', delta)
    if not (error.max() < 0.001 and delta < 0.001):
        raise RuntimeError('Numerical validation failed')


if __name__ == '__main__':
    main()
