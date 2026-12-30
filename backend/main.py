"""Start locally with python -m backend.main."""
import base64
from backend.ode_model import TIME, curve

from flask import Flask, jsonify, render_template, request, redirect, Response
from rdkit.Chem import Draw

from molbind import load, parse, predict
from backend.metrics import comparison
from backend.conformer import conformer

from backend.population import run_population
from backend.stochastic import run_stochastic
from backend.molecular import sotorasib_case, g12d_contact_case
from backend import mek_experiment
from backend.g12d import run_g12d, OutsideSeries
from molbind.series import predict_series, series_info
from molbind.cellular import predict_cellular, cellular_info
from harness.agent import ProviderError

app = Flask(__name__)
app.config["MAX_CONTENT_LENGTH"] = 32768


@app.get("/")
def entry():
    return redirect("/stochastic")


@app.route("/archive/predict", methods=["GET","POST"])
def home():
    examples = load()['examples']
    smiles = request.form.get("smiles", examples[0])
    try:
        result = predict(smiles)
        canvas = Draw.rdMolDraw2D.MolDraw2DCairo(900, 540)
        Draw.rdMolDraw2D.PrepareAndDrawMolecule(canvas, parse(smiles))
        canvas.FinishDrawing()
        image = base64.b64encode(canvas.GetDrawingText()).decode()
    except ValueError as exc:
        return render_template('index.html', metrics=comparison(), examples=examples, smiles=smiles, error=str(exc)), 400
    return render_template('index.html', metrics=comparison(), examples=examples, smiles=smiles, r=result, image=image)


@app.get("/simulation")
def manual_simulation():
    return render_template('population.html')


@app.post("/api/population")
def population():
    try:
        return jsonify(run_population(request.get_json(silent=True)))
    except ValueError as exc:
        return jsonify(error=str(exc)), 400
    except RuntimeError:
        return jsonify(error="수치 검증 실패. 입력 조건을 확인해 주세요."), 422


@app.get('/stochastic')
def stochastic_page():
    return render_template('stochastic.html', series=cellular_info(), quantum=g12d_contact_case())


@app.get('/api/archive/molecular/sotorasib')
def molecular_snapshot():
    return jsonify(sotorasib_case())


@app.post('/api/stochastic')
def stochastic_api():
    try:
        result = run_stochastic(request.get_json(silent=True))
        result['experiment_id'] = mek_experiment.register_baseline(result)
        return jsonify(result)
    except ValueError as exc:
        return jsonify(error=str(exc)), 400
    except RuntimeError as exc:
        message = ('계산량 한도 초과. 시스템 크기·반복 수·시간을 줄여 주세요. 부분 결과는 제공하지 않습니다.'
                   if str(exc) == 'event_budget' else '수치 검증 실패. 입력 조건을 확인해 주세요.')
        return jsonify(error=message), 422


@app.post('/api/experiments/mek/plan')
def mek_plan():
    try:
        return jsonify(mek_experiment.request_plan(request.get_json(silent=True)))
    except ValueError:
        return jsonify(error='기본 실험·질문·서버의 Gemini 키 설정을 확인해 주세요.'), 400
    except ProviderError as exc:
        return jsonify(error='실험 도우미 호출 실패. 자동 재시도하지 않습니다.', code=exc.public_code), 503


@app.post('/api/experiments/mek/apply')
def mek_apply():
    try:
        return jsonify(mek_experiment.apply_plan(request.get_json(silent=True)))
    except ValueError as exc:
        return jsonify(error=str(exc)), 400
    except RuntimeError:
        return jsonify(error='계산 한도 또는 비교 검증 실패. 완료 결과로 사용하지 않습니다.'), 422


@app.post("/api/simulate")
def simulate_mapk():
    body = request.get_json(silent=True)
    keys = ('dose_nM', 'ic50_nM', 'mek_scale')
    if not isinstance(body, dict) or any(type(body.get(k)) not in (float, int)
                                        or not 0 <= body[k] <= 1e12 for k in keys):
        return jsonify(error="농도와 MEK 배수를 숫자로 입력해 주세요."), 400
    dose, ic50, scale = (body[k] for k in keys)
    if not (0 < ic50 and .5 <= scale <= 2):
        return jsonify(error="IC50은 양수, MEK는 0.5~2배 범위여야 합니다."), 400
    # Hypothetical upstream scaling, not a calibrated KRAS response.
    drive = ic50 / (ic50 + dose)
    try:
        control = curve(1., scale)
        treated = curve(drive, scale)
    except RuntimeError:
        return jsonify(error="수치 검증 실패. 조건을 변경해 주세요."), 422
    return jsonify(control=control, treated=treated, drive=drive,
                   step_s=int(TIME[1]), auc_reduction=1-treated['auc']/control['auc'])


@app.post("/api/conformer")
def structure():
    payload = request.get_json(silent=True)
    smiles = payload.get("smiles") if isinstance(payload, dict) else None
    if not isinstance(smiles, str):
        return jsonify(error="SMILES 입력이 필요합니다."), 400
    try:
        return jsonify(conformer(smiles.strip()))
    except ValueError as exc:
        return jsonify(error=str(exc)), 400
    except RuntimeError:
        return jsonify(error="3D 구조 계산에 실패했습니다. 2D 구조를 확인해 주세요."), 422


@app.post("/api/archive/predict")
def api():
    payload = request.get_json(silent=True)
    try:
        return jsonify(predict(payload.get("smiles") if isinstance(payload,dict) else None))
    except ValueError as exc:
        return jsonify(error=str(exc)), 400


@app.post('/api/predict')
def series_prediction():
    body=request.get_json(silent=True)
    try:
        prediction=predict_cellular(body.get('smiles') if isinstance(body,dict) else None)
        return jsonify(prediction), 200 if prediction['in_domain'] else 422
    except ValueError as exc:
        return jsonify(error=str(exc)),400


@app.post('/api/archive/series/predict')
def archived_binding_series_prediction():
    body=request.get_json(silent=True)
    try:
        prediction=predict_series(body.get('smiles') if isinstance(body,dict) else None)
        return jsonify(prediction), 200 if prediction['in_domain'] else 422
    except ValueError as exc:
        return jsonify(error=str(exc)),400


@app.post('/api/g12d/structure')
def g12d_structure():
    body=request.get_json(silent=True)
    try:
        mol=parse(body.get('smiles') if isinstance(body,dict) else None)
        svg=Draw.rdMolDraw2D.MolDraw2DSVG(900,480)
        Draw.rdMolDraw2D.PrepareAndDrawMolecule(svg,mol);svg.FinishDrawing()
        return Response(svg.GetDrawingText(),mimetype='image/svg+xml')
    except ValueError as exc:
        return jsonify(error=str(exc)),400


@app.post('/api/g12d/experiment')
def g12d_experiment():
    try:
        result=run_g12d(request.get_json(silent=True))
        result['experiment_id']=mek_experiment.register_baseline(result)
        return jsonify(result)
    except OutsideSeries as exc:
        return jsonify(error=str(exc),prediction=exc.prediction),422
    except ValueError as exc:
        return jsonify(error=str(exc)),400
    except RuntimeError:
        return jsonify(error='계산량 한도 또는 수치·연결 검증 실패. 결과를 사용하지 않습니다.'),422


if __name__ == '__main__':
    app.run(host="127.0.0.1",port=5050,debug=False)
