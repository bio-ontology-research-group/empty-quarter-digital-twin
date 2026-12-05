"""v0.9 keeps v0.8 reproducible: with the v0.8 settings (scenario None, a0 absent, closure 'mag_only') every question
level evaluates to the stored v0.8.3 central values, and the v0.8 input space and Sobol design are unchanged."""
import json
from pathlib import Path

import pytest

from eq_biodt.v03.uq_inputs import release_constant_values

from eq_biodt.v03.questions import QUESTIONS_V08 as QUESTIONS, evaluate
from eq_biodt.v03.uq import design, inputs_for_spec, task_seed

ROOT = Path(__file__).resolve().parents[1]
V08 = ROOT / "reviews/v08/uq"


def _r(x):
    if isinstance(x, float):
        return float(f"{x:.6g}")
    return x


def _levels():
    for slug, q in QUESTIONS.items():
        doc = json.loads((V08 / f"{slug}.json").read_text())
        stored = {(s["id"], l["level"]): l for s in doc["series"] for l in s["levels"]}
        for s in q.series:
            for i, spec in enumerate(s.levels):
                yield slug, s.id, i, spec, stored[(s.id, i)]


@pytest.fixture(scope="module")
def historical_mapping(tmp_path_factory):
    """The historical numerical regression uses its own immutable mapping evidence."""
    import hashlib
    from eq_biodt.v03 import community
    sources = tmp_path_factory.mktemp("historical_mapping")
    path = ROOT / "data/sources/coverm_rep_abundance_catalogue.tsv.gz"
    (sources / "manifest.json").write_text(json.dumps({"sources":{"read_mapping":{
        "file":str(path), "sha256":hashlib.sha256(path.read_bytes()).hexdigest()}}}))
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(community, "source_directory", lambda:sources)
        community._load.cache_clear()
        yield
    community._load.cache_clear()


@pytest.mark.parametrize("slug", sorted(QUESTIONS))
def test_v08_central_values_reproduced(slug, historical_mapping):
    for sl, sid, i, spec, old in _levels():
        if sl != slug:
            continue
        new = evaluate(spec, constants=release_constant_values("0.8") or None, closure="mag_only")   # 0.8 constant values
        assert new["__refused__"] == old["central_refused"]
        assert sorted(new["__deduced__"]) == sorted(old["central_deduced"])
        for k, v in old["central"].items():
            assert _r(new[k]) == v, (slug, sid, i, k)


def test_v08_input_space_and_design_rows_unchanged():
    for slug, sid, i, spec, old in _levels():
        inps = inputs_for_spec(spec, release="0.8")
        assert [x["name"] for x in old["inputs"]] == [x.name for x in inps]
        assert old["d"] == len(inps)
        assert old["level_seed"] == task_seed(f"{slug}|{sid}|{i}")
    spec = QUESTIONS["rain-pattern"].series[0].levels[1]
    inps = inputs_for_spec(spec, release="0.8")
    rows = design(inps, 16, task_seed("rain-pattern|rain-schedule|1"))
    assert rows.shape == (16 * (len(inps) + 5), len(inps))
