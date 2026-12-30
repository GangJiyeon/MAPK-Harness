"""Single G12D RF -> assumed inhibition -> MAPK experiment."""
import json
import secrets

from molbind import ROOT
from molbind.cellular import predict_cellular
from backend import bridge as bridge_model
from backend.stochastic import run_stochastic
from harness.g12d_pipeline import evaluate_pipeline

# Accepted request fields. ic50_nM is deliberately absent: the server's RF owns
# the activity value, so a client cannot supply or override it.
FIELDS = {'smiles', 'dose_nM', 'mek_scale', 'mek_min', 'mek_max', 'omega',
          'repeats', 'duration_min', 'seed'}
DEFAULTS = dict(mek_scale=1, mek_min=.8, mek_max=1.2, omega=1,
                repeats=20, duration_min=120, seed=42)


class OutsideSeries(ValueError):
    def __init__(self, prediction):
        self.prediction = prediction
        super().__init__('지원하는 G12D 실험·골격·분자 특성 범위를 벗어나 예측과 계산을 중단했습니다.')


def run_g12d(body):
    if (not isinstance(body, dict) or not {'smiles', 'dose_nM'} <= set(body)
            or not set(body) <= FIELDS):
        raise ValueError('분자 구조와 농도를 입력해 주세요. 활성값은 서버의 RF가 계산합니다.')

    pred = predict_cellular(body['smiles'])
    if not pred['in_domain']:
        raise OutsideSeries(pred)

    # Cellular endpoint potency is not a measured upstream parameter. Keep the
    # adapter explicit, fixed and server-owned; do not rename the RF endpoint.
    bridge = dict(
        version=bridge_model.VERSION, status=bridge_model.STATUS,
        concentration_multiplier=bridge_model.CONCENTRATION_MULTIPLIER,
        hill_slope=bridge_model.HILL_SLOPE,
        cellular_ic50_nM=pred['cellular_ic50_nM'],
        upstream_half_inhibition_nM=pred['cellular_ic50_nM'],
        prediction_exposure_time_min=180,
        formula=bridge_model.FORMULA,
        interpretation='AGS3시간 세포 pERK IC50를 상류 반감농도와 같게 두는 기준 가정. 실험 보정값이 아님.')

    settings = dict(DEFAULTS)
    settings.update({k: v for k, v in body.items() if k not in ('smiles', 'dose_nM')})
    settings.update(
        dose_nM=body['dose_nM'], ic50_nM=bridge['upstream_half_inhibition_nM'],
        label='G12D · AGS3시간 세포 pERK RF', activity_kind='assumed',
        source=f"RF {pred['model']} · {pred['prediction_source']} · AGS 3h pERK · 세포 종점→상류 연결 배율1·기울기1 가정")

    result = run_stochastic(settings)
    result['activity_bridge'] = bridge
    evaluation = evaluate_pipeline(pred, body['dose_nM'], result)
    if not evaluation['passed']:
        raise RuntimeError('pipeline_validation_failed')
    result['activity_prediction'] = pred
    result['pipeline_evaluation'] = evaluation

    folder = ROOT / 'data/harness/g12d-pipeline'
    folder.mkdir(parents=True, exist_ok=True)
    report = secrets.token_hex(12)
    artifact = dict(smiles=body['smiles'], prediction=pred, bridge=bridge,
                    simulation_inputs=result['inputs'], evaluation=evaluation)
    (folder / (report + '.json')).write_text(
        json.dumps(artifact, ensure_ascii=False, allow_nan=False, indent=2) + '\n')
    result['pipeline_report_id'] = report
    return result
