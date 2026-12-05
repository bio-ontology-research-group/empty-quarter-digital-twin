import copy
from reproducibility.v10.predictor_contracts import MIXED, check_mixed


def example():
    questions = {}
    for key, path, predictor, _ in MIXED:
        node = questions.setdefault(key, {})
        for part in path:
            node = node.setdefault(part, {})
        node['predictor'] = predictor
    return questions, '\n'.join(c[-1] for c in MIXED)


def test_predictor_and_units_are_checked_together():
    questions, text = example()
    assert check_mixed(questions, text) == []
    wrong = copy.deepcopy(questions)
    wrong['Showers']['second']['below']['predictor'] = 'in_retention_b'
    assert any('Showers/second/below' in x for x in check_mixed(wrong, text))
    assert any('wording' in x for x in check_mixed(questions, text.replace('mm of rain during', 'm deep during')))
