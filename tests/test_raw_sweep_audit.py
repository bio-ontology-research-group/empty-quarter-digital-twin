import json
import pytest
from reproducibility.v10.audit_sweeps import audit_one


def test_audit_rejects_truncated_or_mismatched_tasks(tmp_path):
    task = {'key':'a|0', 'rows':[0,2]}
    path = tmp_path / 'a__0.json'
    doc = task | {'input_sha256':'abc', 'outputs':[{},{}]}
    path.write_text(json.dumps(doc))
    assert audit_one((str(tmp_path),task,{'input_sha256':'abc'}))[:2] == ('a__0.json',2)
    with pytest.raises(ValueError,match='input hash mismatch'):
        audit_one((str(tmp_path),task,{'input_sha256':'xyz'}))
    doc['outputs'].pop()
    path.write_text(json.dumps(doc))
    with pytest.raises(ValueError,match='rows, expected'):
        audit_one((str(tmp_path),task,{'input_sha256':'abc'}))
    path.unlink()
    with pytest.raises(FileNotFoundError):
        audit_one((str(tmp_path),task,{'input_sha256':'abc'}))
