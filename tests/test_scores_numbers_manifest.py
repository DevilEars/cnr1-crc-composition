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


def test_mean_score_fails_on_missing_panel_gene():
    expr = pd.DataFrame({"A": [1.0], "B": [2.0]})
    with pytest.raises(ValueError, match="symbol_aliases"):
        scores.mean_score(expr, {"ab": ["A", "MISSING"]})


def _gz(tmp_path, name, text):
    import gzip

    p = tmp_path / name
    with gzip.open(p, "wt") as f:
        f.write(text)
    return p


def test_parse_soft_maps_aliases_and_filters_platform(tmp_path):
    soft = _gz(
        tmp_path,
        "x_family.soft.gz",
        "^PLATFORM = GPL1\n!platform_table_begin\nID\tGene Symbol\n"
        "p1\tTACSTD1\np2\tCDH1\np3\tOTHER\n!platform_table_end\n"
        "^PLATFORM = GPL2\n!platform_table_begin\nID\tGene Symbol\nq1\tCDH1\n"
        "!platform_table_end\n"
        "^SAMPLE = S1\n!Sample_platform_id = GPL1\n!Sample_characteristics_ch1 = tissue: Tumor\n"
        "!sample_table_begin\nID_REF\tVALUE\np1\t7.5\np2\t9.0\np3\t1.0\n!sample_table_end\n"
        "^SAMPLE = S2\n!Sample_platform_id = GPL2\n"
        "!sample_table_begin\nID_REF\tVALUE\nq1\t3.0\n!sample_table_end\n",
    )
    vals, meta = prepare.parse_soft(
        soft, {"EPCAM", "CDH1"}, "Gene Symbol", aliases={"TACSTD1": "EPCAM"}, platform="GPL1"
    )
    assert vals.attrs["probe_gene"] == {"p1": "EPCAM", "p2": "CDH1"}
    assert list(vals.index) == ["S1"] and vals.loc["S1", "p1"] == 7.5
    assert meta.loc["S1", "tissue"] == "Tumor"


def test_prepare_table_cohort_parses_pairs_and_log_transforms(tmp_path):
    table = _gz(
        tmp_path,
        "t.txt.gz",
        "gene\tPos\tX1C_COUNT\tX1C_TPM\tX1N_TPM\tX22C_TPM\tX22N_TPM\n"
        "CNR1\tchr6\t5\t0\t1\t3\t7\n"
        "CNR1\tchr6\t5\t0\t0\t0\t0\n"  # duplicate symbol, lower mean: dropped
        "OTHER\tchr1\t5\t9\t9\t9\t9\n",
    )
    cohort = {
        "id": "T",
        "sample_column_regex": r"^X(?P<pair>.+?)(?P<type>[CN])_TPM$",
        "type_codes": {"tumour": "C", "normal": "N"},
        "transform": "log2_plus_1",
    }
    df = prepare.prepare_table_cohort(cohort, ["CNR1"], table)
    assert sorted(df.index) == ["X1C_TPM", "X1N_TPM", "X22C_TPM", "X22N_TPM"]
    assert df.loc["X22N_TPM", "CNR1"] == pytest.approx(3.0)  # log2(7 + 1)
    assert df.loc["X22C_TPM", "group"] == "tumour" and df.loc["X22C_TPM", "pair_id"] == "22"
    assert df.loc["X1N_TPM", "group"] == "normal"


def test_check_cohort_genes_allows_only_listed_missing_genes():
    df = pd.DataFrame({"CNR1": [1.0], "DES": [1.0]})
    required, panel = ["CNR1", "GPR55", "DES"], {"DES"}
    assert prepare.check_cohort_genes(
        df, {"id": "c", "missing_ok": ["GPR55"]}, required, panel
    ) == ["GPR55"]
    with pytest.raises(ValueError, match="GPR55"):
        prepare.check_cohort_genes(df, {"id": "c"}, required, panel)
    with pytest.raises(ValueError, match="panel genes"):
        prepare.check_cohort_genes(df, {"id": "c", "missing_ok": ["DES"]}, required, panel)
    with pytest.raises(ValueError, match="present"):
        prepare.check_cohort_genes(
            df, {"id": "c", "missing_ok": ["GPR55", "CNR1"]}, required, panel
        )


def test_render_uses_a_true_minus_sign_for_negative_numbers_only():
    out = numbers.render(
        "{{a:.2f}} {{b:.0%}} {{c}} {{d}} {{e:.1g}}",
        {"a": -0.384, "b": -0.45, "c": "-x", "d": 3, "e": 4.5e-08},
    )
    assert out == "\u22120.38 \u221245% -x 3 4e-08"
