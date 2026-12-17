"""Check preservation of reference annotations and case-study mapping."""
from types import SimpleNamespace

import pandas as pd
import pytest

from scripts_python.chebi_annotation import prepare_files_for_case_studies as subject


def reference():
    return pd.DataFrame(
        [["", "CHEBI:35741: glycerolipid", "lipids"],
         ["CHEBI:3: example", "", "other"]],
        columns=["chebi id", "chebi class", subject.CLASS_COLUMN],
        index=pd.Index(["M_ascb__L_e", "M_nac_e"], name="bigg id"),
    )


def test_guillen_preserves_report_and_allows_optional_display_changes(monkeypatch):
    source = reference()
    pd.testing.assert_frame_equal(subject.prepare_guillen_classes(source), source)
    monkeypatch.setattr(subject, "CLASS_LABELS", {"lipids": "Lipid group"})
    assert subject.prepare_guillen_classes(source).iloc[0, 2] == "Lipid group"
    assert source.iloc[0, 2] == "lipids"


def test_agora_mapping_and_annotation_fallback():
    source = reference()
    metabolites = {
        "vitamin": SimpleNamespace(metadata={"bigg.metabolite": ["ascb__L"]}),
        "unmatched": SimpleNamespace(metadata={"bigg.metabolite": ["unknown_bigg"]}),
        "missing": SimpleNamespace(metadata={}),
        "internal": SimpleNamespace(metadata={"bigg.metabolite": ["nac"]}),
    }
    model = SimpleNamespace(metabolites=metabolites, get_external_metabolites=lambda: ["vitamin", "unmatched", "missing"])
    result = subject.prepare_venturelli_classes(source, {"test": model})
    assert set(result.index) == {"vitamin", "unmatched", "missing"}
    assert list(result) == list(source)
    assert result.index.name == "agora_id"
    assert result.loc["vitamin"].tolist() == source.loc["M_ascb__L_e"].tolist()
    assert result.loc["missing", "chebi class"] == ""
    assert (result.loc[["unmatched", "missing"], subject.CLASS_COLUMN] == "other").all()


@pytest.mark.parametrize("with_sources", [False, True])
def test_main_paths_and_repeatable_files(monkeypatch, tmp_path, caplog, with_sources):
    monkeypatch.setattr(subject, "load_venturelli_models", lambda: {
        "test": SimpleNamespace(
            metabolites={"vitamin": SimpleNamespace(metadata={"bigg.metabolite": ["ascb__L"]})},
            get_external_metabolites=lambda: ["vitamin"],
        )
    })
    monkeypatch.chdir(tmp_path)
    path = tmp_path / "report.tsv"
    source = reference()
    if with_sources:
        source.insert(1, "chebi id source", ["", "model"])
        source.insert(3, "chebi class source", ["Codex (verified)", ""])
    source.to_csv(path, sep="\t")
    assert subject.main(reference_path=path, output_dir=tmp_path / "output") is None
    tables = {
        "Venturelli2018": subject.prepare_venturelli_classes(source),
        "Guillen2021": subject.prepare_guillen_classes(source),
    }
    assert "Preparing Venturelli2018 classifications" in caplog.text
    assert "Preparing Guillen2021 classifications" in caplog.text
    assert "Finished preparing both case studies" in caplog.text
    files = {study: tmp_path / "output" / study / "generated/met_chebi_class.tsv" for study in tables}
    if with_sources:
        for table in tables.values():
            assert table.iloc[0]["chebi class source"] == "Codex (verified)"
        missing = subject.prepare_venturelli_classes(source, {
            "test": SimpleNamespace(metabolites={"x": SimpleNamespace(metadata={})},
                                    get_external_metabolites=lambda: ["x"])})
        assert missing.loc["x"].tolist() == ["", "", "", "", "other"]
    original = {study: path.read_bytes() for study, path in files.items()}
    subject.main(reference_path=path, output_dir=tmp_path / "output")
    for study, path in files.items():
        assert path.read_bytes() == original[study]
        pd.testing.assert_frame_equal(pd.read_csv(path, sep="\t", index_col=0, keep_default_na=False), tables[study])
