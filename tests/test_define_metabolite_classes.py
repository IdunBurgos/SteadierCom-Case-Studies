"""Offline contract tests; no remote requests or model downloads."""
from types import SimpleNamespace
import pytest
import requests
from scripts_python.chebi_annotation import define_metabolite_classes as subject


class Graph:
    def __init__(self, graph):
        self.graph = graph

    def parents(self, identifier):
        return identifier, self.graph.get(identifier, [])

    def compound_name(self, identifier):
        return {'CHEBI:17968': 'butyrate', 'CHEBI:17634': 'D-glucose', 'CHEBI:16136': 'hydrogen sulfide',
                'CHEBI:3': 'example compound', 'CHEBI:20': 'matched compound'}[identifier]


def test_api_schema_alias_cache_and_relationship_filter():
    calls = []
    data = {'chebi_accession': 'CHEBI:16977', 'ontology_relations': {
        'outgoing_relations': [
            {'relation_type': 'has role', 'final_id': 999},
            {'relation_type': 'is a', 'final_id': 33709},
            {'relation_type': 'is_a', 'final_id': 16449}]}}
    def get(url, timeout):
        calls.append(url)
        return SimpleNamespace(raise_for_status=lambda: None, json=lambda: data)
    client = subject.ChebiClient(SimpleNamespace(get=get))
    assert client.parents('CHEBI:13069') == ('CHEBI:16977', ['CHEBI:16449', 'CHEBI:33709'])
    assert client.parents('CHEBI:16977') == client.parents('CHEBI:13069')
    assert len(calls) == 1


def test_cycles_and_tier_priority():
    client = Graph({'CHEBI:1': ['CHEBI:2'], 'CHEBI:2': ['CHEBI:1', 'CHEBI:35352'],
                    'CHEBI:3': ['CHEBI:33709']})
    # The higher-priority amino acid tier wins even through a later annotation.
    result = subject.classify_annotations(['CHEBI:1', 'CHEBI:3'], client)
    assert result['chebi_id'] == 'CHEBI:33709'
    assert result['ancestry_path'] == ['CHEBI:3', 'CHEBI:33709']
    assert subject.classify_annotations(['CHEBI:33709', 'CHEBI:36233'], client)['chebi_id'] == 'CHEBI:33709'


def test_missing_unmatched_and_api_failure_are_distinct():
    assert subject.classify_annotations([], Graph({}))['status'] == 'missing_annotation'
    assert subject.classify_annotations(['CHEBI:1'], Graph({}))['status'] == 'no_match'
    def fail(identifier):
        raise requests.HTTPError('503 unavailable')
    result = subject.classify_annotations(['CHEBI:1'], SimpleNamespace(parents=fail))
    assert result['status'] == 'api_error'
    assert result['error'] == '503 unavailable'


def test_manual_changes_keep_automated_result():
    client = Graph({'CHEBI:17968': ['CHEBI:58954']})
    result = subject.classify_metabolite('M_but_e', [], client)
    assert result['automated']['status'] == 'missing_annotation'
    assert result['final']['superclass'] == 'fatty acids'
    assert result['manual_changes'][0]['reason']
    result = subject.classify_metabolite('M_h2s_e', [], client)
    assert result['automated']['status'] == 'missing_annotation'
    assert result['final']['superclass'] == 'gases'
    assert result['final']['status'] == 'manual_override'


def test_extract_only_selected_external_compounds():
    model = SimpleNamespace(metabolites={
        'M_but_e': SimpleNamespace(compartment='C_e', metadata={}),
        'internal': SimpleNamespace(compartment='C_c', metadata={'chebi': ['CHEBI:1']})})
    assert subject.extract_annotations(model) == {'M_but_e': []}
    with pytest.raises(ValueError):
        subject.extract_annotations(model, ['internal'])


def test_export_never_overwrites(tmp_path):
    directory = tmp_path / 'new_report'
    model_path = tmp_path / 'model.xml'
    model_path.write_text('mock model')
    client = SimpleNamespace(cache={}, requests_made=0)
    subject.save_report(model_path, client, [], directory)
    before = (directory / 'classification_report.json').read_bytes()
    with pytest.raises(FileExistsError):
        subject.save_report(model_path, client, [], directory)
    assert (directory / 'classification_report.json').read_bytes() == before


@pytest.fixture
def example_model(monkeypatch):
    import reframed
    model = SimpleNamespace(metabolites={
        'M_glc__D_e': SimpleNamespace(compartment='C_e', metadata={'chebi': ['CHEBI:17634']}),
        'M_but_e': SimpleNamespace(compartment='C_e', metadata={}),
        'M_h2s_e': SimpleNamespace(compartment='C_e', metadata={'chebi': ['CHEBI:16136']}),
        'internal': SimpleNamespace(compartment='C_c', metadata={}),
    })
    monkeypatch.setattr(reframed, 'load_cbmodel', lambda path: model)
    graph = Graph({'CHEBI:17968': ['CHEBI:29067'],
                   'CHEBI:17634': ['CHEBI:35381'], 'CHEBI:16136': ['CHEBI:24835']})
    graph.cache = {}
    graph.requests_made = 0
    monkeypatch.setattr(subject, 'ChebiClient', lambda: graph)
    return model


def test_main_subset_output_and_results_return(example_model, capsys, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    result = subject.main(metabolite_ids=['M_glc__D_e', 'M_but_e', 'M_h2s_e'], verbose=True)
    assert [row['metabolite_id'] for row in result] == ['M_glc__D_e', 'M_but_e', 'M_h2s_e']
    output = capsys.readouterr().out
    assert 'Automatic result: simple sugars (classified)' in output
    assert 'Manual annotation supplied: CHEBI:17968' in output
    assert 'Final class override: gases' in output
    assert 'ChEBI is-a path:' in output
    assert 'No files written.' in output
    assert list(tmp_path.iterdir()) == []


def test_main_default_sample_and_explicit_all(example_model, monkeypatch, capsys):
    monkeypatch.setattr(subject, 'SAMPLE', ['M_but_e'])
    subject.main()
    output = capsys.readouterr().out
    assert 'Classifying 1/1: M_but_e' in output
    assert 'Automatic result:' not in output
    assert 'ChEBI is-a path:' not in output
    subject.main(all_metabolites=True)
    output = capsys.readouterr().out
    assert 'Classifying 3/3: M_h2s_e' in output
    assert 'Model ChEBI annotations:' not in output
    assert 'internal' not in output


def test_main_rejects_conflicting_or_empty_selection():
    with pytest.raises(ValueError):
        subject.main(metabolite_ids=['M_but_e'], all_metabolites=True)
    with pytest.raises(ValueError):
        subject.main(metabolite_ids=[])


def test_main_optional_report(example_model, tmp_path):
    import json
    model_path = tmp_path / 'model.xml'
    model_path.write_text('mock model')
    directory = tmp_path / 'report'
    assert subject.main(model_path=model_path, metabolite_ids=['M_but_e'], report_dir=directory) is None
    report = json.loads((directory / 'classification_report.json').read_text())
    assert report['results'][0]['automated']['status'] == 'missing_annotation'
    assert report['results'][0]['final']['superclass'] == 'carboxylic acids'
    assert report['model_sha256']


def test_higher_priority_beats_nearer_lower_priority(monkeypatch):
    monkeypatch.setattr(subject, 'CLASS_RULES', {
        'specific': {'priority': 10, 'chebi_classes': {'CHEBI:100': 'specific'}},
        'broad': {'priority': 20, 'chebi_classes': {'CHEBI:200': 'broad'}}})
    graph = Graph({'CHEBI:1': ['CHEBI:200', 'CHEBI:2'], 'CHEBI:2': ['CHEBI:100']})
    result = subject.classify_annotations(['CHEBI:1'], graph)
    assert result['chebi_id'] == 'CHEBI:100'
    assert result['ancestry_path'] == ['CHEBI:1', 'CHEBI:2', 'CHEBI:100']


def test_shortest_match_beats_class_order(monkeypatch):
    monkeypatch.setattr(subject, 'CLASS_RULES', {
        'earlier': {'priority': 10, 'chebi_classes': {'CHEBI:100': 'earlier'}},
        'nearer': {'priority': 10, 'chebi_classes': {'CHEBI:200': 'nearer'}}})
    graph = Graph({'CHEBI:1': ['CHEBI:2', 'CHEBI:200'], 'CHEBI:2': ['CHEBI:100']})
    assert subject.classify_annotations(['CHEBI:1'], graph)['chebi_id'] == 'CHEBI:200'


def test_ties_use_rule_order_and_annotations_are_order_independent(monkeypatch):
    monkeypatch.setattr(subject, 'CLASS_RULES', {
        'first': {'priority': 10, 'chebi_classes': {'CHEBI:200': 'first'}},
        'second': {'priority': 10, 'chebi_classes': {'CHEBI:100': 'second'}}})
    graph = Graph({'CHEBI:1': ['CHEBI:100'], 'CHEBI:2': ['CHEBI:200'],
                   'CHEBI:3': ['CHEBI:200']})
    forward = subject.classify_annotations(['CHEBI:1', 'CHEBI:3', 'CHEBI:2'], graph)
    reverse = subject.classify_annotations(['CHEBI:2', 'CHEBI:3', 'CHEBI:1'], graph)
    assert forward == reverse
    assert forward['chebi_id'] == 'CHEBI:200'
    assert forward['source_annotation'] == 'CHEBI:2'


def test_aliases_are_deduplicated_before_search(monkeypatch):
    monkeypatch.setattr(subject, 'CLASS_RULES', {
        'group': {'priority': 10, 'chebi_classes': {'CHEBI:100': 'class'}}})
    visits = []
    def parents(identifier):
        visits.append(identifier)
        if identifier in ['CHEBI:1', 'CHEBI:2', 'CHEBI:3']:
            return 'CHEBI:3', ['CHEBI:100']
        return identifier, []
    client = SimpleNamespace(parents=parents)
    result = subject.classify_annotations(['CHEBI:2', 'CHEBI:1', 'CHEBI:1'], client)
    assert result['source_annotation'] == 'CHEBI:1'
    assert visits.count('CHEBI:3') == 1
    assert result['ancestry_path'] == ['CHEBI:3', 'CHEBI:100']


def test_bfs_does_not_visit_deeper_nodes_after_best_tier_match(monkeypatch):
    monkeypatch.setattr(subject, 'CLASS_RULES', {
        'group': {'priority': 10, 'chebi_classes': {'CHEBI:100': 'class'}}})
    def parents(identifier):
        if identifier == 'CHEBI:1':
            return identifier, ['CHEBI:100']
        if identifier == 'CHEBI:100':
            return identifier, ['CHEBI:999']
        raise AssertionError('Unnecessary deeper request')
    result = subject.classify_annotations(['CHEBI:1'], SimpleNamespace(parents=parents))
    assert result['chebi_id'] == 'CHEBI:100'


def test_flat_rules_have_unique_targets_and_true_other_fallback():
    seen = set()
    assert 'other' not in subject.CLASS_RULES
    for group, rule in subject.CLASS_RULES.items():
        assert rule['reason']
        assert isinstance(rule['priority'], int)
        for identifier in rule['chebi_classes']:
            assert identifier not in seen
            seen.add(identifier)
    assert {'CHEBI:33853', 'CHEBI:26195', 'CHEBI:24828'} <= set(
        subject.CLASS_RULES['aromatic compounds']['chebi_classes'])
    assert {'CHEBI:33575', 'CHEBI:29067', 'CHEBI:33576'} <= set(
        subject.CLASS_RULES['carboxylic acids']['chebi_classes'])
    assert not {'CHEBI:23217', 'CHEBI:26188'} & seen


@pytest.mark.parametrize("roots, graph, expected", [
    (["CHEBI:15346", "CHEBI:57287"], {"CHEBI:15346": ["CHEBI:25608"]}, "CHEBI:57287"),
    (["CHEBI:16494", "CHEBI:30313"], {"CHEBI:16494": ["CHEBI:35366"]}, "CHEBI:30313"),
    (["CHEBI:26355"], {"CHEBI:26355": ["CHEBI:30413"]}, "CHEBI:30413"),
    (["CHEBI:28599"], {"CHEBI:28599": ["CHEBI:30413"]}, "CHEBI:30413"),
])
def test_specific_cofactors(roots, graph, expected):
    result = subject.classify_annotations(roots, Graph(graph))
    assert result["superclass"] == "cofactors"
    assert result["chebi_id"] == expected


def test_generic_iron_and_role_do_not_force_cofactor_class():
    for identifier in ("CHEBI:33892", "CHEBI:23357"):
        assert subject.classify_annotations([identifier], Graph({}))["status"] == "no_match"


@pytest.mark.parametrize("root, parent", [
    ("CHEBI:28855", "CHEBI:26195"),  # enterobactin
    ("CHEBI:83125", "CHEBI:25676"),  # desferricoprogen
    ("CHEBI:28199", "CHEBI:84734"),  # ferrienterobactin
    ("CHEBI:28163", "CHEBI:5975"),   # iron(III) hydroxamate
    ("CHEBI:83101", "CHEBI:84688"),  # coprogen
    ("CHEBI:5044", "CHEBI:84688"),   # ferrioxamine B
])
def test_siderophore_targets(root, parent):
    graph = Graph({root: [parent], "CHEBI:84688": ["CHEBI:28163", "CHEBI:84734"]})
    assert subject.classify_annotations([root], graph)["superclass"] == "siderophores"


def test_iron_complex_overrides_and_free_ligands():
    pairs = [
        ("cmcbtt", "fcmcbtt"), ("23dhbzs3", "fe3dhbzs3"), ("mcbtt", "fe3mcbtt"),
        ("pyovd_kt", "fe3pyovd_kt"), ("stfrnA", "istfrnA"), ("stfrnB", "istfrnB"),
        ("salchs2", "salchs2fe"), ("salchs4", "salchs4fe"),
    ]
    for free, bound in pairs:
        for key in (free, bound):
            row = subject.classify_metabolite(f"M_{key}_e", [], Graph({}))
            assert row["effective_annotations"] == []
            assert row["final"]["superclass"] == "siderophores"
        assert row["final"]["chebi_id"] == "CHEBI:33892"
    for key in ("fe3dhbzs", "fe3hox_un", "feoxam_un"):
        assert subject.CLASS_OVERRIDES[f"M_{key}_e"]["superclass"] == "siderophores"
    citrate = subject.CLASS_OVERRIDES["M_fe3dcit_e"]
    assert citrate["chebi_id"] == "CHEBI:33892"
    assert citrate["superclass"] == "other"


@pytest.mark.parametrize("root", ["CHEBI:16238", "CHEBI:17621"])
def test_fad_and_fmn_remain_vitamins(root):
    graph = Graph({root: ["CHEBI:176838"], "CHEBI:176838": ["CHEBI:75769"]})
    assert subject.classify_annotations([root], graph)["superclass"] == "vitamins"


def test_named_families_then_aromatics_then_general_acids():
    # A nearer acid match does not hide a more specific plotting family.
    graph = Graph({'CHEBI:1': ['CHEBI:33575', 'CHEBI:2'],
                   'CHEBI:2': ['CHEBI:33853', 'CHEBI:33709']})
    result = subject.classify_annotations(['CHEBI:1'], graph)
    assert result['superclass'] == 'amino acids & deriv.'
    graph = Graph({'CHEBI:1': ['CHEBI:33575', 'CHEBI:2'],
                   'CHEBI:2': ['CHEBI:33853']})
    assert subject.classify_annotations(['CHEBI:1'], graph)['superclass'] == 'aromatic compounds'
    assert subject.classify_annotations(['CHEBI:33575'], Graph({}))['superclass'] == 'carboxylic acids'


def test_polyols_no_longer_force_other_and_indoles_are_aromatic():
    graph = Graph({'CHEBI:1': ['CHEBI:26191', 'CHEBI:2'],
                   'CHEBI:2': ['CHEBI:15734']})
    assert subject.classify_annotations(['CHEBI:1'], graph)['superclass'] == 'alcohols & aldehydes'
    assert subject.classify_annotations(['CHEBI:24828'], Graph({}))['superclass'] == 'aromatic compounds'
    assert subject.classify_annotations(['CHEBI:26191'], Graph({}))['superclass'] == 'alcohols & aldehydes'


@pytest.mark.parametrize('target,group', [
    ('CHEBI:26191', 'alcohols & aldehydes'),
    ('CHEBI:17087', 'ketones'),
    ('CHEBI:35741', 'lipids'),
    ('CHEBI:35366', 'fatty acids'),
    ('CHEBI:28868', 'fatty acids'),
])
def test_new_targets_classify_through_is_a_paths(target, group):
    result = subject.classify_annotations(['CHEBI:1'], Graph({'CHEBI:1': [target]}))
    assert result['status'] == 'classified'
    assert result['superclass'] == group
    assert result['ancestry_path'] == ['CHEBI:1', target]


@pytest.mark.parametrize('broad', ['CHEBI:26191', 'CHEBI:17087'])
@pytest.mark.parametrize('specific,group', [
    ('CHEBI:35381', 'simple sugars'),
    ('CHEBI:75769', 'vitamins'),
    ('CHEBI:33709', 'amino acids & deriv.'),
])
def test_broad_functional_groups_do_not_displace_specific_families(broad, specific, group):
    # Even a closer functional-group match must not hide the preferred family.
    graph = Graph({'CHEBI:1': [broad, 'CHEBI:2'], 'CHEBI:2': [specific]})
    assert subject.classify_annotations(['CHEBI:1'], graph)['superclass'] == group


def test_specific_fatty_acid_target_wins_equal_distance_tie():
    graph = Graph({'CHEBI:1': ['CHEBI:28868', 'CHEBI:58954']})
    assert subject.classify_annotations(['CHEBI:1'], graph)['chebi_id'] == 'CHEBI:58954'


def test_inorganic_target_uses_current_chebi_name():
    result = subject.classify_annotations(['CHEBI:24835'], Graph({}))
    assert result['chebi_class'] == 'inorganic molecular entity'
    assert result['superclass'] == 'inorganic ions & atoms'


def test_tsv_independent_sources_and_manual_evidence_in_json(example_model, tmp_path):
    import csv
    import json
    model_path = tmp_path / 'model.xml'
    model_path.write_text('mock model')
    directory = tmp_path / 'report'
    subject.main(model_path=model_path, all_metabolites=True, report_dir=directory, write_tsv=True)
    tsv_path = directory / 'met_chebi_class.tsv'
    with tsv_path.open() as handle:
        rows = list(csv.reader(handle, delimiter='\t'))
    assert rows[0] == ['bigg id', 'chebi id', 'chebi id source', 'chebi class',
                       'chebi class source', 'self defined super class']
    assert rows[1:] == [
        ['M_glc__D_e', 'CHEBI:17634: D-glucose', 'model',
         'CHEBI:35381: monosaccharide', 'automatic', 'simple sugars'],
        ['M_but_e', 'CHEBI:17968: butyrate', 'manual',
         'CHEBI:29067: carboxylic acid anion', 'automatic', 'carboxylic acids'],
        ['M_h2s_e', 'CHEBI:16136: hydrogen sulfide', 'model',
         'CHEBI:138675: gas molecular entity', 'manual', 'gases'],
    ]
    report = json.loads((directory / 'classification_report.json').read_text())
    assert len(report['results']) == len(rows) - 1
    assert report['results'][1]['effective_annotations'] == ['CHEBI:17968']
    assert report['results'][1]['manual_changes'][0]['reason']
    assert report['results'][2]['final']['status'] == 'manual_override'
    assert report['compound_names']['CHEBI:17634'] == 'D-glucose'


def test_tsv_missing_annotation_is_explicit(tmp_path):
    import csv
    model_path = tmp_path / 'model.xml'
    model_path.write_text('mock model')
    client = Graph({})
    client.cache = {}
    client.requests_made = 0
    results = [subject.classify_metabolite('unknown', [], client)]
    subject.save_report(model_path, client, results, tmp_path / 'report', write_tsv=True)
    with (tmp_path / 'report/met_chebi_class.tsv').open() as handle:
        rows = list(csv.reader(handle, delimiter='\t'))
    assert results[0]['final']['chebi_class'] is None
    assert rows[1] == ['unknown', '', '', '', '', 'other']


def test_tsv_option_requires_directory_and_never_overwrites(tmp_path):
    with pytest.raises(ValueError, match='requires report_dir'):
        subject.main(write_tsv=True)
    existing = tmp_path / 'met_chebi_class.tsv'
    existing.write_text('keep this file')
    with pytest.raises(FileExistsError):
        subject.main(report_dir=tmp_path, write_tsv=True)
    client = SimpleNamespace(cache={}, requests_made=0)
    with pytest.raises(FileExistsError):
        subject.save_report(tmp_path / 'unused.xml', client, [], tmp_path, write_tsv=True)
    assert existing.read_text() == 'keep this file'
    assert not (tmp_path / 'classification_report.json').exists()


def test_tsv_does_not_disguise_api_errors_as_other(tmp_path):
    result = subject.classify_metabolite('unknown', [], Graph({}))
    result['automated']['status'] = 'api_error'
    client = SimpleNamespace(cache={}, requests_made=0)
    with pytest.raises(ValueError, match='API errors'):
        subject.save_report(tmp_path / 'unused.xml', client, [result], tmp_path / 'report', write_tsv=True)
    assert not (tmp_path / 'report').exists()


def test_tsv_no_match_keeps_deterministic_model_id_and_json_keeps_all(tmp_path):
    import csv
    import json
    client = Graph({})
    client.cache = {}
    client.requests_made = 0
    model_path = tmp_path / 'model.xml'
    model_path.write_text('mock model')
    result = subject.classify_metabolite('M_unknown_e', ['CHEBI:20', 'CHEBI:3'], client)
    subject.save_report(model_path, client, [result], tmp_path / 'report', write_tsv=True)
    with (tmp_path / 'report/met_chebi_class.tsv').open() as handle:
        row = list(csv.DictReader(handle, delimiter='\t'))[0]
    assert row['chebi id'] == 'CHEBI:3: example compound'
    assert row['chebi id source'] == 'model'
    assert row['chebi class'] == row['chebi class source'] == ''
    report = json.loads((tmp_path / 'report/classification_report.json').read_text())
    assert report['results'][0]['model_annotations'] == ['CHEBI:20', 'CHEBI:3']
    assert report['results'][0]['final']['status'] == 'no_match'


def test_selected_model_id_prefers_match_not_lowest_number():
    assert subject.select_chebi_id(['CHEBI:3', 'CHEBI:20'], 'CHEBI:20') == 'CHEBI:20'
    assert subject.select_chebi_id(['CHEBI:20', 'CHEBI:3']) == 'CHEBI:3'
    assert subject.select_chebi_id([], 'CHEBI:20') == ''


def test_compound_name_cache_alias_and_html():
    calls = []
    def get(url, timeout):
        calls.append(url)
        data = {'chebi_accession': 'CHEBI:20', 'name': '<small>D</small>-example &amp; name'}
        return SimpleNamespace(raise_for_status=lambda: None, json=lambda: data)
    client = subject.ChebiClient(SimpleNamespace(get=get))
    client.cache['CHEBI:3'] = ('CHEBI:20', [])
    assert client.compound_name('CHEBI:3') == 'D-example & name'
    assert client.compound_name('CHEBI:20') == client.compound_name('CHEBI:3')
    assert calls == [subject.BASE_URL + '/compound/CHEBI:20/']
    assert client.requests_made == 1


def test_tsv_uses_successful_model_root_even_when_it_is_not_lowest(tmp_path):
    import csv
    client = Graph({'CHEBI:20': ['CHEBI:35381']})
    result = subject.classify_metabolite('M_example_e', ['CHEBI:3', 'CHEBI:20'], client)
    path = tmp_path / 'table.tsv'
    subject.write_classification_table([result], path, {'CHEBI:20': 'matched compound'})
    with path.open() as handle:
        row = list(csv.DictReader(handle, delimiter='\t'))[0]
    assert row['chebi id'] == 'CHEBI:20: matched compound'
    assert result['automated']['ancestry_path'][0] == 'CHEBI:20'


def test_failed_name_lookup_writes_neither_output(tmp_path):
    def fail(identifier):
        raise requests.HTTPError('Name lookup failed')
    client = Graph({})
    client.compound_name = fail
    result = subject.classify_metabolite('M_example_e', ['CHEBI:3'], client)
    with pytest.raises(requests.HTTPError, match='Name lookup failed'):
        subject.save_report(tmp_path / 'unused.xml', client, [result],
                            tmp_path / 'report', write_tsv=True)
    assert not (tmp_path / 'report').exists()


def test_removed_overrides_use_automatic_classes():
    for identifier in ['M_cellb_e', 'M_no2_e', 'M_so3_e', 'M_o2s_e']:
        assert identifier not in subject.CLASS_OVERRIDES
    graph = Graph({'CHEBI:36217': ['CHEBI:36233'], 'CHEBI:16301': ['CHEBI:24835']})
    cellobiose = subject.classify_metabolite('M_cellb_e', ['CHEBI:36217'], graph)
    assert cellobiose['final']['superclass'] == 'simple sugars'
    assert cellobiose['final']['status'] == 'classified'
    nitrite = subject.classify_metabolite('M_no2_e', ['CHEBI:16301'], graph)
    assert nitrite['final']['superclass'] == 'inorganic ions & atoms'
    assert nitrite['final']['status'] == 'classified'


def test_reviewed_addition_keeps_sources_and_original_annotations_in_json(tmp_path):
    import json
    client = Graph({'CHEBI:27689': ['CHEBI:58954']})
    client.cache = {}
    client.requests_made = 0
    row = subject.classify_metabolite('M_dca_e', [], client)
    assert row['model_annotations'] == []
    assert row['automated']['status'] == 'missing_annotation'
    assert row['final']['source_annotation'] == 'CHEBI:27689'
    assert row['final']['superclass'] == 'fatty acids'
    model_path = tmp_path / 'model.xml'
    model_path.write_text('mock model')
    subject.save_report(model_path, client, [row], tmp_path / 'report')
    report = json.loads((tmp_path / 'report/classification_report.json').read_text())
    change = report['results'][0]['manual_changes'][0]
    assert change['kind'] == 'annotation_replacement'
    assert change['added_by'] == 'Codex'
    assert 'https://www.ebi.ac.uk/chebi/CHEBI:27689' in change['sources']
    assert change['reason']


def test_reviews_assign_only_a_class():
    from scripts_python.chebi_annotation.metabolite_classification_manual import ANNOTATION_REVIEW_NOTES
    assert {"M_mcbtt_e", "M_gly_pro__L_e", "M_manb_e", "M_mbdg_e"} <= set(ANNOTATION_REVIEW_NOTES)
    from scripts_python.chebi_annotation.metabolite_classification_manual import CLASS_ONLY_NOTES
    assert ANNOTATION_REVIEW_NOTES.keys().isdisjoint(CLASS_ONLY_NOTES)
    assert subject.CLASS_OVERRIDES["M_xylan4_e"]["chebi_id"] == "CHEBI:50699"
    for identifier in ANNOTATION_REVIEW_NOTES.keys() | CLASS_ONLY_NOTES.keys():
        row = subject.classify_metabolite(identifier, [], Graph({}))
        # A class-only assignment must not introduce or replace a compound ID.
        existing = subject.ANNOTATION_ADDITIONS.get(identifier, {}).get("chebi_ids", [])
        assert row["effective_annotations"] == existing
        assert row["final"]["status"] == "manual_override"
        assert row["final"]["source_annotation"] is None
        assert row["final"]["ancestry_path"] == []
        assert row["manual_changes"][-1]["sources"]
        assert row["manual_changes"][-1]["kind"] == "class_override"


@pytest.mark.parametrize('verified,label', [(False, 'Codex'), (True, 'Codex (human verified)')])
def test_codex_sources_and_candidate_isolation(verified, label, tmp_path, monkeypatch):
    import csv
    import json
    from scripts_python.chebi_annotation import metabolite_classification_manual as manual

    monkeypatch.setitem(subject.ANNOTATION_ADDITIONS['M_dca_e'], 'human_verified', verified)
    monkeypatch.setitem(subject.CLASS_OVERRIDES['M_gly_pro__L_e'], 'human_verified', False)
    note = dict(manual.CLASS_ONLY_NOTES['M_xylan4_e'], human_verified=verified)
    monkeypatch.setitem(subject.CLASS_OVERRIDES, 'M_xylan4_e', manual.reviewed_class(note))
    client = Graph({'CHEBI:27689': ['CHEBI:58954']})
    client.cache = {}
    client.requests_made = 0
    client.compound_name = {'CHEBI:27689': 'decanoate'}.__getitem__
    results = [subject.classify_metabolite(k, [], client)
               for k in ['M_dca_e', 'M_xylan4_e', 'M_gly_pro__L_e', 'M_val__D_e']]
    path = tmp_path / 'report'
    model_path = tmp_path / 'model.xml'
    model_path.write_text('mock model')
    subject.save_report(model_path, client, results, path, write_tsv=True)
    with (path / 'met_chebi_class.tsv').open() as handle:
        acid, xylan, peptide, valine = csv.DictReader(handle, delimiter='\t')
    assert acid['chebi id'] == 'CHEBI:27689: decanoate'
    assert acid['chebi id source'] == label
    assert acid['chebi class source'] == 'automatic'
    assert xylan['chebi class source'] == label
    assert peptide['chebi class source'] == 'Codex'
    assert valine['chebi class source'] == 'manual'
    for row in (xylan, peptide, valine):
        assert row['chebi id'] == row['chebi id source'] == ''
    saved = json.loads((path / 'classification_report.json').read_text())['results']
    for row in saved[:2]:
        assert row['manual_changes'][0]['human_verified'] is verified
    assert saved[2]['manual_changes'][0]['candidate_chebi_id'] == 'CHEBI:70744'


def test_effective_match_survives_class_override(monkeypatch, tmp_path):
    import csv
    monkeypatch.setitem(subject.ANNOTATION_ADDITIONS, 'M_h2s_e', {
        'chebi_ids': ['CHEBI:3', 'CHEBI:20'], 'added_by': 'Codex', 'human_verified': False})
    row = subject.classify_metabolite('M_h2s_e', ['CHEBI:1'], Graph({'CHEBI:20': ['CHEBI:35381']}))
    path = tmp_path / 'table.tsv'
    subject.write_classification_table([row], path, {'CHEBI:20': 'matched compound'})
    with path.open() as handle:
        record = next(csv.DictReader(handle, delimiter='\t'))
    assert record['chebi id'] == 'CHEBI:20: matched compound'
    assert record['chebi id source'] == 'Codex'
    assert record['chebi class source'] == 'manual'
    assert row['model_annotations'] == ['CHEBI:1']


@pytest.mark.parametrize('identifier, class_id', [
    ('M_xylan8_e', 'CHEBI:50699'), ('M_algac__M_e', 'CHEBI:50699'),
    ('M_gly_cys_e', 'CHEBI:46761'), ('M_serglugly_e', 'CHEBI:47923'),
    ('M_R_3hdcaa_e', 'CHEBI:28868'), ('M_m2but_e', 'CHEBI:35366'),
])
def test_class_only_assignments(identifier, class_id):
    row = subject.classify_metabolite(identifier, [], Graph({}))
    assert row['final']['chebi_id'] == class_id
    assert row['effective_annotations'] == []
    assert row['manual_changes'][0]['added_by'] == 'Codex'
    assert 'M_tmanur_e' not in subject.CLASS_OVERRIDES


def test_reviewing_compound_does_not_verify_class(monkeypatch, tmp_path):
    import csv
    monkeypatch.setitem(subject.ANNOTATION_ADDITIONS['M_glyglu_e'], 'human_verified', True)
    monkeypatch.setitem(subject.CLASS_OVERRIDES['M_glyglu_e'], 'human_verified', False)
    row = subject.classify_metabolite('M_glyglu_e', [], Graph({}))
    path = tmp_path / 'table.tsv'
    subject.write_classification_table([row], path, {'CHEBI:73784': 'Gly-Glu'})
    with path.open() as handle:
        record = next(csv.DictReader(handle, delimiter='\t'))
    assert record['chebi id source'] == 'Codex (human verified)'
    assert record['chebi class source'] == 'Codex'
    assert record['chebi class'] == 'CHEBI:46761: dipeptide'
