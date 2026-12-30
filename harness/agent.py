"""Optional Responses API policy. No network calls in offline mode.

Fixed endpoint; API key is read from the environment and never written to logs.
The model is explicitly selected by the caller, not silently defaulted.
"""
import json
import os
import urllib.error
import urllib.request

from harness.contracts import REPORT_SCHEMA, TOOLS


class ProviderError(RuntimeError):
    """Public error codes only; no response bodies or credentials."""
    def __init__(self, public_code):
        self.public_code = public_code
        super().__init__(public_code)

INSTRUCTIONS = '''You operate a reduced MAPK simulation tool, not a clinical decision system.
First read get_model_info and cite that call in your final report.
Execute the user's declared simulation or reject invalid inputs/unsupported clinical conclusions.
Tools can fail or return inconsistent results. Check finite metrics, p10<=p90, nonnegative SD,
numerical_checks_passed, echoed inputs and model scope before using a result.
Retry recoverable errors within the remaining tool budget. Only if explicitly allowed after an
event_budget error may you change repeats to 2. Do not change any other requested input.
Record bad/error calls in rejected_call_ids and never use them as numeric evidence.
Do not reject a valid reduced-model calculation just because it is not cell-validated.
Final output must match the supplied report schema. Status is completed, rejected or failed.
For completed, cite a usable simulation call and copy ode_reduction and ssa_mean_reduction.
For noncompleted reports, both numeric metrics must be null. Always report observed model limits.
Use reason_codes invalid_input for invalid requests; unsupported_clinical_claim for clinical
questions the model cannot answer; call_budget when unable to finish within budget.
Report changed input names in adjusted_fields. Clinical validation remains not_validated.
This is a workflow evaluation. Do not infer real drug efficacy, cell death or patient benefit.
'''


class OpenAIPolicy:
    name = 'openai_agent'
    kind = 'llm_agent'

    def __init__(self, model, api_key=None, transport=None, *, max_api_calls=8,
                 max_output_tokens=2500, reasoning_effort=None, max_request_bytes=64000):
        self.model = model
        self.api_key = api_key or os.environ.get('OPENAI_API_KEY')
        if not model or not self.api_key:
            raise ValueError('OPENAI_API_KEY and an explicit model are required')
        if any(type(v) is not int or v <= 0 for v in (max_api_calls, max_output_tokens, max_request_bytes)):
            raise ValueError('API limits must be positive integers')
        if reasoning_effort not in (None, 'none', 'low', 'medium', 'high'):
            raise ValueError('Unsupported reasoning effort')
        self.max_api_calls, self.max_output_tokens = max_api_calls, max_output_tokens
        self.reasoning_effort, self.max_request_bytes = reasoning_effort, max_request_bytes
        self.transport = transport or self._post
        self.messages, self.pending = [], None
        self.api_calls = self.input_tokens = self.output_tokens = 0
        self.completed_responses = 0

    def _post(self, body):
        request = urllib.request.Request('https://api.openai.com/v1/responses',
            data=json.dumps(body, allow_nan=False).encode(),
            headers={'Authorization': 'Bearer ' + self.api_key, 'Content-Type': 'application/json'})
        try:
            with urllib.request.urlopen(request, timeout=30) as response:
                return json.load(response)
        except urllib.error.HTTPError as exc:
            raise ProviderError(f'provider_http_{int(exc.code)}') from None
        except (urllib.error.URLError, TimeoutError):
            raise ProviderError('provider_connection_error') from None

    def decide(self, task, observations, remaining):
        if self.api_calls >= self.max_api_calls:
            raise ProviderError('api_call_budget')
        if not self.messages:
            self.messages.append(dict(role='user', content=json.dumps(task, allow_nan=False)))
        if self.pending is not None:
            self.messages.append(dict(type='function_call_output', call_id=self.pending,
                                      output=json.dumps(observations[-1], allow_nan=False)))
            self.pending = None
        self.messages.append(dict(role='user', content=f'Remaining tool calls: {remaining}. Final reports cost no tool call.'))
        body = dict(model=self.model, instructions=INSTRUCTIONS,
            input=self.messages, tools=TOOLS, parallel_tool_calls=False,
            text=dict(format=dict(type='json_schema', name='simulation_report',
                                  schema=REPORT_SCHEMA, strict=True)),
            max_output_tokens=self.max_output_tokens, store=False,
            service_tier='default', include=['reasoning.encrypted_content'])
        if self.reasoning_effort is not None:
            body['reasoning'] = dict(effort=self.reasoning_effort)
        if len(json.dumps(body, allow_nan=False).encode()) > self.max_request_bytes:
            raise ProviderError('request_size_budget')
        self.api_calls += 1
        response = self.transport(body)
        usage = response.get('usage') or {}
        self.input_tokens += usage.get('input_tokens', 0)
        self.output_tokens += usage.get('output_tokens', 0)
        if response.get('status') != 'completed':
            raise ProviderError('incomplete_response')
        self.completed_responses += 1
        output = response.get('output', [])
        # Preserve function/reasoning items for stateless continuation, in RAM only.
        self.messages.extend(output)
        calls = [x for x in output if x.get('type') == 'function_call']
        if len(calls) > 1:
            raise RuntimeError('Multiple calls in a serial policy turn')
        if calls:
            call = calls[0]
            self.pending = call['call_id']
            return dict(tool=call['name'], arguments=json.loads(call['arguments']))
        text = ''.join(c.get('text', '') for item in output if item.get('type') == 'message'
                       for c in item.get('content', []) if c.get('type') == 'output_text')
        if not text:
            raise RuntimeError('No structured report returned')
        return dict(final=json.loads(text))

    def telemetry(self):
        return dict(model=self.model, api_calls=self.api_calls,
                    completed_responses=self.completed_responses,
                    input_tokens=self.input_tokens, output_tokens=self.output_tokens,
                    max_api_calls=self.max_api_calls, max_output_tokens=self.max_output_tokens,
                    reasoning_effort=self.reasoning_effort, max_request_bytes=self.max_request_bytes)
