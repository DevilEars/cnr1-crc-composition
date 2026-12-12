import pandas as pd
import pytest

from cnr1crc import manifest, numbers, prepare, scores


def test_mean_and_z_scores():
    expr = pd.DataFrame({"A": [1.0, 3.0], "B": [3.0, 5.0], "C": [0.0, 10.0]})
    m = scores.mean_score(expr, {"ab": ["A", "B"]})
    assert m["ab"].tolist() == [2.0, 4.0]
    z = scores.z_score(expr, {"ab": ["A", "B"]})
    assert z["ab"].round(6).tolist() == pytest.approx([-0.707107, 0.707107])


def test_best_probe_per_gene_picks_highest_mean():
    vals = pd.DataFrame({"p1": [1.0, 1.0], "p2": [5.0, 6.0], "p3": [2.0, 2.0]})
    out = prepare.best_probe_per_gene(vals, {"p1": "G", "p2": "G", "p3": "H"})
    assert out.attrs["probes"] == {"G": "p2", "H": "p3"}
    assert out["G"].tolist() == [5.0, 6.0]


def test_render_formats_and_rejects_unknown_keys():
    assert numbers.render("x = {{a:.2f}}, n = {{b}}", {"a": 0.0412, "b": 98}) == "x = 0.04, n = 98"
    with pytest.raises(KeyError):
        numbers.render("{{missing}}", {})


def test_manifest_records_and_detects_changes(tmp_path):
    mf = tmp_path / "MANIFEST.json"
    f = tmp_path / "a.txt"
    f.write_text("hello")
    entry = manifest.record(f, "https://example.org/a", manifest=mf)
    assert entry["bytes"] == 5 and len(entry["sha256"]) == 64
    assert manifest.is_current(f, manifest=mf)
    f.write_text("changed")
    assert not manifest.is_current(f, manifest=mf)
