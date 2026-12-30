"""Native Gemini adapter; credentials and conversation stay out of evaluation logs."""
import json
import os
import re
import urllib.error
import urllib.request

from harness.agent import INSTRUCTIONS, OpenAIPolicy, ProviderError
from harness.contracts import REPORT_SCHEMA, TOOLS


class GeminiPolicy(OpenAIPolicy):
    name = 'gemini_agent'

    def __init__(self, model, api_key=None, transport=None, **limits):
        key = api_key or os.environ.get('GEMINI_API_KEY')
        if not key:
            raise ValueError('GEMINI_API_KEY is required')
        if not isinstance(model, str) or not re.fullmatch(r'[a-zA-Z0-9._-]+', model):
            raise ValueError('Invalid Gemini model identifier')
        super().__init__(model, api_key=key, transport=transport, **limits)
        self.queue, self.responses = [], []

    def _post(self, body):
        request = urllib.request.Request(
            'https://generativelanguage.googleapis.com/v1beta/models/' + self.model + ':generateContent',
            data=json.dumps(body, allow_nan=False).encode(),
            headers={'x-goog-api-key': self.api_key, 'Content-Type': 'application/json'})
        try:
            with urllib.request.urlopen(request, timeout=30) as response:
                return json.load(response)
        except urllib.error.HTTPError as exc:
            raise ProviderError(f'provider_http_{int(exc.code)}') from None
        except (urllib.error.URLError, TimeoutError):
            raise ProviderError('provider_connection_error') from None

    def decide(self, task, observations, remaining):
        if self.pending is not None:
            result = dict(name=self.pending['name'], response=observations[-1])
            if 'id' in self.pending:
                result['id'] = self.pending['id']
            self.responses.append(dict(functionResponse=result))
            self.pending = None
        if self.queue:
            return self._next_call()
        if self.api_calls >= self.max_api_calls:
            raise ProviderError('api_call_budget')
        if not self.messages:
            self.messages.append(dict(role='user', parts=[dict(text=json.dumps(task, allow_nan=False))]))
        if self.responses:
            self.messages.append(dict(role='user', parts=self.responses))
            self.responses = []
        # Budget information is appended to the current user turn, including tool results.
        self.messages[-1]['parts'].append(dict(text=f'Remaining tool calls: {remaining}. Final reports cost no tool call.'))
        config = dict(maxOutputTokens=self.max_output_tokens)
        if self.reasoning_effort is not None:
            config['thinkingConfig'] = dict(thinkingLevel='minimal' if self.reasoning_effort == 'none' else self.reasoning_effort)
        declarations = [dict(name=t['name'], description=t['description'],
                             parametersJsonSchema=t['parameters']) for t in TOOLS]
        body = dict(contents=self.messages,
                    systemInstruction=dict(parts=[dict(text=INSTRUCTIONS +
                        '\nReturn the final report as plain JSON only, without Markdown. Schema: ' + json.dumps(REPORT_SCHEMA))]),
                    tools=[dict(functionDeclarations=declarations)],
                    toolConfig=dict(functionCallingConfig=dict(mode='AUTO')),
                    generationConfig=config)
        if len(json.dumps(body, allow_nan=False).encode()) > self.max_request_bytes:
            raise ProviderError('request_size_budget')
        self.api_calls += 1
        response = self.transport(body)
        usage = response.get('usageMetadata') or {}
        self.input_tokens += usage.get('promptTokenCount', 0)
        self.output_tokens += usage.get('candidatesTokenCount', 0) + usage.get('thoughtsTokenCount', 0)
        candidates = response.get('candidates') or []
        if not candidates or candidates[0].get('finishReason') != 'STOP':
            raise ProviderError('incomplete_response')
        self.completed_responses += 1
        content = candidates[0].get('content') or {}
        # Preserve signatures/continuation in RAM; never persist model response parts.
        self.messages.append(content)
        parts = content.get('parts', [])
        self.queue = [p['functionCall'] for p in parts if 'functionCall' in p]
        if self.queue:
            return self._next_call()
        text = ''.join(p.get('text', '') for p in parts if not p.get('thought'))
        try:
            return dict(final=json.loads(text))
        except (ValueError, TypeError):
            raise ProviderError('invalid_final_json') from None

    def _next_call(self):
        self.pending = self.queue.pop(0)
        return dict(tool=self.pending['name'], arguments=self.pending.get('args', {}))
