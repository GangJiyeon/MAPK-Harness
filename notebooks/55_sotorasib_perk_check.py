"""Fixed-parameter diagnostic against published 2h blot conditions, not a fit."""
import csv
import json
from pathlib import Path
from hashlib import sha256
from backend.ode_model import curve

ROOT = Path(__file__).resolve().parents[1]
SOURCE = 'https://pmc.ncbi.nlm.nih.gov/articles/PMC10104814/'
DOSES = [0, 1, 10, 100, 1000, 10000]


def main():
    control = curve(1., 1.)
    rows = []
    for dose in DOSES:
        drive = 10 / (10 + dose)
        treated = curve(drive, 1.)
        rows.append(dict(dose_nM=dose, time_h=2, assumed_ic50_nM=10,
                         control_erk_pp_nM=control['values'][-1],
                         treated_erk_pp_nM=treated['values'][-1],
                         model_percent_control=100 * treated['values'][-1] / control['values'][-1],
                         model_auc_reduction=1-treated['auc']/control['auc'],
                         observed_percent_control='', observation_format='Western blot only; no densitometry extracted'))
    with (ROOT/'study/37-sotorasib-model-comparison.csv').open('w') as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0]); writer.writeheader();writer.writerows(rows)
    snapshot = dict(source=SOURCE, doi='10.1038/s41401-022-01015-0', figure='1b',
                    time_h=2, concentration_unit_in_figure='micromolar',
                    cell_lines=['H358','Calu-1','HCC44','H2122'], doses_nM=DOSES,
                    comparison_type='Qualitative blot comparison; same exposure concentration/time but no calibrated cellular model',
                    assumed_ic50_nM=10, fitted_parameters=False, mae=None, r2=None,
                    missing='No replicate-level numeric normalized pERK table acquired.',
                    findings=['Suppression is reported in H358/Calu-1/HCC44 but not H2122 at 2h.',
                              'Current model returns the same output for all cell-line names at equal numeric inputs.',
                              'Model point pERK ratio and 120min AUC are distinct endpoints.',
                              'No dose-specific observed numeric percentage inferred from bands.'])
    image = ROOT/'data/raw/sotorasib_public/Qi-Fig1.jpg'
    if image.exists():snapshot['figure_sha256']=sha256(image.read_bytes()).hexdigest()
    (ROOT/'study/37-sotorasib-comparison.json').write_text(json.dumps(snapshot,ensure_ascii=False,indent=2)+'\n')
    print(json.dumps(rows,ensure_ascii=False,indent=2))


if __name__ == '__main__':main()
