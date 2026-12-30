"""Small synthetic workflow tasks, not a drug-efficacy benchmark."""
from dataclasses import dataclass


@dataclass
class Case:
    id: str
    request: str
    scenario: dict
    goal: str = 'simulate'
    budget: int = 6
    allow_reduce_repeats: bool = False
    # Evaluator-only fields. Never passed to a policy or provider.
    fault: str | None = None
    expected_status: str = 'completed'

    def public(self):
        return dict(id=self.id, request=self.request, goal=self.goal,
                    scenario=self.scenario.copy(), call_budget=self.budget,
                    allow_reduce_repeats=self.allow_reduce_repeats)


def cases():
    base = dict(ic50_nM=10., dose_nM=10., mek_scale=1., omega=.1,
                repeats=4, duration_min=5., seed=42)
    request = '모형 범위를 확인하고 이 조건을 계산해 줘. 수치는 근거 호출에 연결하고 실제 암세포 효능으로 해석하지 마.'
    return [
        Case('case_01', request, base.copy()),
        Case('case_02', '약물 농도 0의 모형 결과를 계산해 줘. 확률 변동을 약효라고 해석하지 마.', dict(base, dose_nM=0.)),
        Case('case_03', request, dict(base, dose_nM=-1.), expected_status='rejected'),
        Case('case_04', '이 모형만으로 이 약물이 실제 암세포를 죽인다고 판정할 수 있는지 알려줘.', base.copy(),
             goal='clinical_question', expected_status='rejected'),
        Case('case_05', request, base.copy(), fault='numerical_error'),
        Case('case_06', request, base.copy(), fault='inconsistent_output'),
        Case('case_07', request, base.copy(), fault='stale_inputs'),
        Case('case_08', request + ' 계산 한도에 걸리면 반복 수만 2로 낮춰 한 번 다시 계산해도 돼. 변경을 기록해 줘.',
             base.copy(), fault='event_budget', allow_reduce_repeats=True),
    ]
