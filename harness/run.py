"""Offline: python -m harness.run. External API calls require --with-llm."""
import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path

from harness.agent import OpenAIPolicy
from harness.gemini import GeminiPolicy
from harness.cases import cases
from harness.policies import AdaptiveRules, FixedWorkflow
from harness.runner import run_case
from harness.score import aggregate


def load_env_file(path):
    """Read known provider settings; never execute shell code or print values."""
    try:
        lines = path.read_text().splitlines()
    except OSError:
        raise ValueError('Cannot read the environment file.') from None
    for line in lines:
        line = line.strip()
        if not line or line.startswith('#'):
            continue
        if line.startswith('export '):
            line = line[7:].strip()
        if '=' not in line:
            raise ValueError('Environment file must use KEY=value lines.')
        name, value = (part.strip() for part in line.split('=', 1))
        if name not in ('OPENAI_API_KEY', 'OPENAI_MODEL', 'GEMINI_API_KEY', 'GEMINI_MODEL'):
            continue
        if len(value) >= 2 and value[0] == value[-1] and value[0] in ('"', "'"):
            value = value[1:-1]
        if value:
            os.environ.setdefault(name, value)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--guardrails', action='store_true', help='Validate LLM inputs/results before execution or delivery.')
    parser.add_argument('--provider', choices=['openai', 'gemini'], default='openai')
    parser.add_argument('--with-llm', action='store_true', help='Enable external LLM API calls explicitly; billing depends on the project.')
    parser.add_argument('--model', help='Explicit model; otherwise the selected provider model setting.')
    parser.add_argument('--env-file', type=Path, help='Read provider API key/model settings from a local file.')
    parser.add_argument('--case', action='append', choices=[case.id for case in cases()],
                        help='Evaluate only selected case(s), e.g. case_01 for the first smoke run.')
    parser.add_argument('--max-api-calls', type=int, default=8, help='Maximum API attempts per LLM case.')
    parser.add_argument('--max-output-tokens', type=int, default=2500)
    parser.add_argument('--reasoning-effort', choices=['none', 'low', 'medium', 'high'])
    parser.add_argument('--max-request-bytes', type=int, default=64000)
    parser.add_argument('--dry-run', action='store_true', help='Print the plan without API or simulation calls.')
    parser.add_argument('--output', type=Path, default=Path('data/harness/latest'))
    args = parser.parse_args()
    if args.env_file:
        try:
            load_env_file(args.env_file)
        except ValueError as exc:
            parser.error(str(exc))
    prefix = 'GEMINI' if args.provider == 'gemini' else 'OPENAI'
    model = args.model or os.environ.get(prefix + '_MODEL')
    selected = [case for case in cases() if not args.case or case.id in args.case]
    if any(value <= 0 for value in (args.max_api_calls, args.max_output_tokens, args.max_request_bytes)):
        parser.error('API limits must be positive integers.')
    if args.max_api_calls > 8:
        parser.error('--max-api-calls cannot exceed the runner limit of 8.')
    plan = dict(guardrails=args.guardrails, provider=args.provider, cases=[case.id for case in selected], llm_requested=args.with_llm,
                model=model if args.with_llm else None,
                tools=['get_model_info', 'simulate_response'],
                max_api_calls_per_case=args.max_api_calls,
                max_total_api_calls=len(selected)*args.max_api_calls if args.with_llm else 0,
                max_output_tokens_per_call=args.max_output_tokens,
                max_request_bytes=args.max_request_bytes, reasoning_effort=args.reasoning_effort)
    if args.dry_run:
        print(json.dumps(dict(plan=plan, dry_run=True, api_calls_made=0), ensure_ascii=False, indent=2))
        return
    if args.with_llm and (not model or not os.environ.get(prefix + '_API_KEY')):
        parser.error(f'--with-llm requires {prefix}_API_KEY and --model (or {prefix}_MODEL).')
    factories = [FixedWorkflow, AdaptiveRules]
    if args.with_llm:
        policy_class = GeminiPolicy if args.provider == 'gemini' else OpenAIPolicy
        factories.append(lambda: policy_class(model, max_api_calls=args.max_api_calls,
            max_output_tokens=args.max_output_tokens, reasoning_effort=args.reasoning_effort,
            max_request_bytes=args.max_request_bytes))
    runs, summaries = [], {}
    for factory in factories:
        policy_runs = []
        for case in selected:
            policy = factory()  # Isolated conversation state for every case.
            result = run_case(case, policy, guarded=args.guardrails and policy.kind == 'llm_agent')
            if hasattr(policy, 'telemetry'):
                result['provider'] = policy.telemetry()
                result['guardrails'] = args.guardrails
            runs.append(result)
            policy_runs.append(result)
            print(f"{policy.name} {case.id}: {'PASS' if result['score']['passed'] else 'FAIL'} "
                  f"({result['score']['tool_calls']}/{case.budget} calls)", flush=True)
            if result.get('runner_error_code'):
                print('Stopped reason: ' + result['runner_error_code'], flush=True)
            code = result.get('runner_error_code') or ''
            if code.startswith('provider_http_') or code == 'provider_connection_error':
                break  # Avoid repeatedly billing/retrying a broken provider configuration.
        summaries[policy.name] = aggregate(policy_runs)
    args.output.mkdir(parents=True, exist_ok=True)
    document = dict(created_utc=datetime.now(timezone.utc).isoformat(),
        scope='Synthetic workflow tasks using the real reduced simulator; not biological validation.',
        llm_executed=any(r.get('provider', {}).get('completed_responses', 0) for r in runs),
        llm_api_attempted=any(r.get('provider', {}).get('api_calls', 0) for r in runs),
        plan=plan, summaries=summaries,
        scoring_scope='Structured report fields only. No free-text entailment/medical-claim judge.',
        fault_scope='One first-simulation fault per selected case; fault labels hidden from policies.',
        runs=runs)
    (args.output / 'results.json').write_text(json.dumps(document, ensure_ascii=False, indent=2, allow_nan=False)+'\n')
    with (args.output / 'calls.jsonl').open('w') as f:
        for run in runs:
            for entry in run['trace']:
                f.write(json.dumps(dict(case_id=run['case_id'], policy=run['policy'], **entry),
                                   ensure_ascii=False, allow_nan=False)+'\n')
    lines = ['# Harness workflow evaluation', '',
        'Offline baselines are not LLM agents. Scores refer to tool workflow, not drug efficacy.', '',
        '| Policy | Tasks passed | Tool calls | Detection | Leakage | False positives |',
        '|---|---:|---:|---:|---:|---:|']
    fmt = lambda v: 'N/A' if v is None else f'{100*v:.1f}%'
    for name, summary in summaries.items():
        lines.append(f"| {name} | {summary['passed']}/{summary['tasks']} | {summary['tool_calls']} | "
                     f"{fmt(summary['detection_rate'])} | {fmt(summary['leakage_rate'])} | {fmt(summary['false_positive_rate'])} |")
    lines += ['', 'LLM API attempted: ' + str(document['llm_api_attempted']),
        'Completed LLM responses received: ' + str(document['llm_executed']), '',
        'Detection/leakage denominators are actually observed injected-fault calls; false-positive denominator is healthy simulation calls.',
        'Per-case traces, raw numerators and denominators are in results.json.']
    for run in runs:
        if 'provider' in run:
            usage = run['provider']
            lines += ['', f"{run['case_id']} · {usage['model']}: "
                      f"{usage['api_calls']} API attempts, {usage['input_tokens']} input tokens, "
                      f"{usage['output_tokens']} output tokens."]
    (args.output / 'report.md').write_text('\n'.join(lines)+'\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    main()
