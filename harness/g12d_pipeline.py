"""Checks the RF-to-simulation hand-off; does not validate cellular pharmacology.

The bridge version, status, multiplier and slope are written out as literals
rather than imported from backend.bridge on purpose. This check exists to
assert that the served adapter is still the documented, uncalibrated reference
one, so it has to fail when those values change. Importing them would make it
agree with any change by construction.
"""
import math

HELD_OUT = ('held_out_cross_validation', 'full_cellular_series_model')


def evaluate_pipeline(prediction, dose, result):
    try:
        value = prediction['cellular_ic50_nM']
        inputs = result['inputs']
        bridge = result['activity_bridge']

        checks = dict(
            g12d_target=prediction['target'] == 'KRAS G12D',

            accepted_domain=prediction['in_domain'] is True
                and not prediction['domain_reasons'],

            cellular_endpoint=prediction['endpoint'] == 'cellular_pERK_IC50',

            assay_context=prediction['cell_line'] == 'AGS'
                and prediction['exposure_time_min'] == 180,

            finite_positive_prediction=type(value) in (int, float)
                and math.isfinite(value) and value > 0,

            # The simulator must have run on the RF value itself, not a rounded
            # or client-supplied stand-in.
            rf_value_used=math.isclose(value, inputs['ic50_nM'], rel_tol=1e-12),

            requested_dose_used=inputs['dose_nM'] == dose,

            declared_prediction_source=prediction['prediction_source'] in HELD_OUT,

            assumed_link=inputs['activity_kind'] == 'assumed'
                and 'RF' in inputs['source'],

            explicit_reference_bridge=bridge['version'] == 'cellular-reference-bridge-1'
                and bridge['status'] == 'assumed_not_calibrated'
                and bridge['concentration_multiplier'] == 1.
                and bridge['hill_slope'] == 1.,

            bridge_value_preserved=bridge['cellular_ic50_nM'] == value
                and bridge['upstream_half_inhibition_nM'] == inputs['ic50_nM']
                and bridge['prediction_exposure_time_min'] == 180,

            expected_drive=math.isclose(result['drive'], value / (value + dose),
                                        rel_tol=1e-12, abs_tol=1e-15),
        )
    except (KeyError, TypeError, ValueError):
        checks = dict(valid_contract=False)
    return dict(passed=all(checks.values()), checks=checks,
                scope='AGS3h pERK RF provenance and explicit reference bridge only; upstream mapping and time dynamics remain uncalibrated.')
