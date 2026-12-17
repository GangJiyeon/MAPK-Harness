"""Start locally with python -m backend.main."""
import base64

from flask import Flask, jsonify, render_template, request
from rdkit.Chem import Draw

from molbind import load, parse, predict
from backend.metrics import comparison
from backend.conformer import conformer

app = Flask(__name__)
app.config["MAX_CONTENT_LENGTH"] = 32768


@app.route("/", methods=["GET","POST"])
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


@app.post("/api/predict")
def api():
    payload = request.get_json(silent=True)
    try:
        return jsonify(predict(payload.get("smiles") if isinstance(payload,dict) else None))
    except ValueError as exc:
        return jsonify(error=str(exc)), 400


if __name__ == '__main__':
    app.run(host="127.0.0.1",port=5050,debug=False)
