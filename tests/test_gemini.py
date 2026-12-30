import json
import unittest
from unittest.mock import Mock

from harness.gemini import GeminiPolicy
from harness.agent import ProviderError


def reply(parts, finish='STOP'):
    return dict(candidates=[dict(finishReason=finish, content=dict(role='model', parts=parts))],
                usageMetadata=dict(promptTokenCount=10, candidatesTokenCount=3, thoughtsTokenCount=2))


class GeminiTests(unittest.TestCase):
    def test_native_tool_roundtrip_preserves_ids_and_signature(self):
        bodies = []
        def transport(body):
            bodies.append(json.loads(json.dumps(body)))
            if len(bodies) == 1:
                return reply([dict(functionCall=dict(name='get_model_info', args={}, id='g1'),
                                   thoughtSignature='opaque-signature')])
            return reply([dict(text='hidden', thought=True), dict(text='{"status":"failed"}')])
        agent = GeminiPolicy('test-model', api_key='private-test-key', transport=transport)
        self.assertEqual(agent.decide({'task':'test'}, [], 3)['tool'], 'get_model_info')
        result = agent.decide({}, [{'call_id':'call_1', 'result':{'ok':True}}], 2)
        self.assertEqual(result['final']['status'], 'failed')
        parts = bodies[1]['contents']
        self.assertEqual(parts[1]['parts'][0]['thoughtSignature'], 'opaque-signature')
        self.assertEqual(parts[2]['parts'][0]['functionResponse']['id'], 'g1')
        self.assertEqual(parts[2]['parts'][0]['functionResponse']['response']['call_id'], 'call_1')
        self.assertEqual(len(bodies[0]['tools'][0]['functionDeclarations']), 2)
        self.assertEqual(agent.telemetry()['output_tokens'], 10)
        self.assertNotIn('private-test-key', json.dumps(agent.telemetry()))

    def test_parallel_calls_are_returned_serially_before_next_api(self):
        transport = Mock(return_value=reply([
            dict(functionCall=dict(name='get_model_info', args={}, id='a')),
            dict(functionCall=dict(name='get_model_info', args={}, id='b'))]))
        agent = GeminiPolicy('test-model', api_key='test-key', transport=transport, max_api_calls=1)
        agent.decide({}, [], 3)
        agent.decide({}, [{'call_id':'call_1'}], 2)
        self.assertEqual(transport.call_count, 1)
        with self.assertRaises(ProviderError) as error:
            agent.decide({}, [{'call_id':'call_1'}, {'call_id':'call_2'}], 1)
        self.assertEqual(error.exception.public_code, 'api_call_budget')

    def test_incomplete_output_is_not_a_completed_response(self):
        agent = GeminiPolicy('test-model', api_key='test-key',
            transport=lambda body: reply([], 'MAX_TOKENS'))
        with self.assertRaises(ProviderError):
            agent.decide({}, [], 2)
        self.assertEqual(agent.completed_responses, 0)
        self.assertEqual(agent.api_calls, 1)

    def test_byte_guard_prevents_network(self):
        transport = Mock()
        agent = GeminiPolicy('test-model', api_key='test-key', transport=transport, max_request_bytes=10)
        with self.assertRaises(ProviderError):
            agent.decide({}, [], 2)
        transport.assert_not_called()
