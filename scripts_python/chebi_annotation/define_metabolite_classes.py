"""Read-only-by-default ChEBI classification experiment (Python 3.8+).

Follow only `is a` ancestry. Manual group priority comes first, then shortest
path, then class order in the rules file. Annotation order does not decide the
classification. Breadth-first search explores all annotations together. Historical manual
interventions are reported separately from the unmodified automated result.
"""
import csv
import hashlib
import json
from collections import deque
from datetime import datetime, timezone
from html.parser import HTMLParser
from pathlib import Path

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

try:
    from .metabolite_classification_rules import CLASS_RULES
    from .metabolite_classification_manual import ANNOTATION_ADDITIONS, CLASS_OVERRIDES
except ImportError:
    from metabolite_classification_rules import CLASS_RULES
    from metabolite_classification_manual import ANNOTATION_ADDITIONS, CLASS_OVERRIDES

ROOT = Path(__file__).resolve().parents[2]
MODEL = ROOT / 'models/universe_bacteria.xml.gz'
SAMPLE = ['M_glc__D_e', 'M_ala__L_e', 'M_nac_e', 'M_ascb__L_e',
          'M_but_e', 'M_h2s_e', 'M_cellb_e']
BASE_URL = 'https://www.ebi.ac.uk/chebi/backend/api/public'


def normalize_id(value):
    """Convert an ID such as 123 or a ChEBI URL to the form CHEBI:123."""
    # Accept a number, CHEBI:123, or an identifiers.org URL.
    number = str(value).rsplit('/', 1)[-1].rsplit(':', 1)[-1]
    if not number.isdigit():
        raise ValueError('Invalid ChEBI identifier: %r' % value)
    return 'CHEBI:' + str(int(number))


class ChebiClient:
    """Keep our ChEBI connection and previously fetched answers together.

    session sends HTTP requests; cache avoids fetching the same compound again.
    requests_made counts uncached lookups. A supplied session is useful in tests.
    """
    def __init__(self, session=None):
        self.session = session or requests.Session()
        if session is None:
            # Retry temporary server failures twice, with a short increasing wait.
            retry = Retry(total=2, backoff_factor=0.5,
                          status_forcelist=[429, 500, 502, 503, 504],
                          allowed_methods=['GET'])
            self.session.mount('https://', HTTPAdapter(max_retries=retry))
        self.cache = {}
        self.names = {}
        self.requests_made = 0

    def compound_name(self, identifier):
        """Fetch an official name once, sharing cached names between old/current IDs."""
        requested = normalize_id(identifier)
        # The ancestry lookup may already have resolved this model ID to an alias.
        canonical = self.cache.get(requested, (requested, []))[0]
        if canonical not in self.names:
            self.requests_made += 1
            response = self.session.get(BASE_URL + '/compound/' + canonical + '/',
                                        timeout=(10, 30))
            response.raise_for_status()
            data = response.json()
            # ChEBI names can contain formatting such as <small>D</small>.
            # Keep the text and decoded characters, without HTML tags in the TSV.
            parts = []
            parser = HTMLParser()
            parser.handle_data = parts.append
            parser.feed(data['name'])
            parser.close()
            name = ''.join(parts).strip()
            if not name:
                raise ValueError('Missing ChEBI compound name for ' + requested)
            self.names[canonical] = name
            self.names[normalize_id(data['chebi_accession'])] = name
        self.names[requested] = self.names[canonical]
        return self.names[requested]

    def parents(self, identifier):
        """Return (current ChEBI ID, sorted list of direct `is a` parent IDs).

        A parent is a broader chemical class. Old IDs may resolve to a different,
        current ID; both are cached. Roles are deliberately excluded.
        """
        requested = normalize_id(identifier)

        if requested in self.cache:
            return self.cache[requested]
        
        url = BASE_URL + '/ontology/parents/' + requested + '/'
        self.requests_made += 1


        # Get parent relations
            # Allow 10 seconds to connect and 30 seconds to receive a response.
        response = self.session.get(url, timeout=(10, 30))

            # An HTTP failure must not look like a compound with no parents.
        response.raise_for_status()
        data = response.json()
        canonical = normalize_id(data['chebi_accession'])

        relations = data['ontology_relations']['outgoing_relations']

        if not isinstance(relations, list):
            raise ValueError('Unexpected ChEBI relation schema for ' + requested)
        
        parents = set()

        # Look for relevant results
        for relation in relations:
            kind = relation['relation_type'].replace('_', ' ').strip().lower()
            if kind == 'is a':
                parents.add(normalize_id(relation['final_id']))
        result = (canonical, sorted(parents, key=lambda x: int(x.split(':')[1])))
        self.cache[requested] = result
        self.cache[canonical] = result
        return result


def find_class(chebi_ids, client):
    """Choose by group priority, shortest distance, then rule-file order.

    chebi_ids contains annotations for ONE model metabolite.
    Start all its distinct ChEBI IDs at distance zero. A queue visits every node
    one step away before nodes two steps away (breadth-first search). The first
    visit to a node therefore gives its shortest path from any starting annotation.
    """

    # Organises the target chebi classes for the given annotations by priority 
    targets = {}
    class_order = 0
    for group, rule in CLASS_RULES.items():
        for identifier, name in rule['chebi_classes'].items():
            targets[identifier] = (rule['priority'], class_order, name, group)
            class_order += 1
    highest_priority = min(rule['priority'] for rule in CLASS_RULES.values())

    # Sort original IDs for reproducible evidence, then merge aliases that resolve
    # to the same current ID. The original model annotation remains in the report.
    normalized = set()
    for annotation in chebi_ids:
        normalized.add(normalize_id(annotation))
    queue = deque()
    roots = set()

    # Initiate the queue for breadth-first search with multiple roots.
    for annotation in sorted(normalized, key=lambda value: int(value.split(':')[1])):
        # Get parent relations (http get)
        canonical, parents = client.parents(annotation)
        if canonical not in roots:
            # add to roots and queue
            roots.add(canonical)
            queue.append((canonical, annotation, []))

    visited = set()
    best = None
    best_rank = None

    # Traverse the graph using breadth-first search.
    while queue:
        current, annotation, path = queue.popleft()
        distance = len(path)
        # Once the highest priority has a match, deeper paths cannot improve it. Finish
        # its distance level first so equal-distance ties use the rule-file order.
        if best_rank is not None and best_rank[0] == highest_priority and distance > best_rank[1]:
            break

        # find the parent relations 
        canonical, parents = client.parents(current)
        if canonical in visited:
            continue
        visited.add(canonical)  # Also protects against cycles and converging branches.
        path = path + [canonical]


        if canonical in targets:
            priority, order, name, group = targets[canonical]
            rank = (priority, distance, order)
            if best_rank is None or rank < best_rank:
                best_rank = rank
                # Keep the best match found so far
                best = dict(chebi_id=canonical, chebi_class=name, superclass=group,
                            source_annotation=annotation, ancestry_path=path)
        for parent in parents:
            # Continue the search from parent nodes
            queue.append((parent, annotation, path))
    return best


def classify_annotations(chebi_ids, client):
    """Classify one metabolite's chebi_ids; distinguish missing data and API errors."""
    status = 'no_match'
    if not chebi_ids:
        status = 'missing_annotation'
    result = dict(status=status, chebi_id=None, chebi_class=None,
                  superclass='other', source_annotation=None, ancestry_path=[], error=None)
    
    if not chebi_ids:
        return result
    try:
        match = find_class(chebi_ids, client)
        if match is not None:
            result.update(match)
            result['status'] = 'classified'
    except (requests.RequestException, ValueError, KeyError, TypeError) as exc:
        result.update(status='api_error', error=str(exc))
    return result


def extract_annotations(model, selected=None):
    """Extract ChEBI ID lists from extracellular (C_e) model metabolites.

    For example, a missing annotation becomes {'M_but_e': []}.
    `selected=None` includes all external metabolites; a list selects a subset.
    """
    annotations_by_metabolite = {}
    for identifier, metabolite in model.metabolites.items():
        if metabolite.compartment == 'C_e':
            chebi_ids = metabolite.metadata.get('chebi') or []
            annotations_by_metabolite[identifier] = list(chebi_ids)
    if selected is None:
        return annotations_by_metabolite
    
    chosen = {}
    for identifier in selected:
        if identifier not in annotations_by_metabolite:
            raise ValueError('Selected extracellular metabolite not found: ' + identifier)
        chosen[identifier] = annotations_by_metabolite[identifier]
    return chosen


def classify_metabolite(identifier, chebi_ids, client):
    """Keep three stages: original annotations, corrected annotations, final override.

    Copies preserve earlier results so a manual change never hides the automatic
    answer. All manual rules and reasons live in the separate manual module.
    """
    # Stage 1: use only annotations found in the model.
    automatic = classify_annotations(chebi_ids, client)
    interventions = []
    effective_chebi_ids = chebi_ids

    # Stage 2: apply a historical annotation replacement, then classify again.
    if identifier in ANNOTATION_ADDITIONS:
        rule = ANNOTATION_ADDITIONS[identifier]
        effective_chebi_ids = rule['chebi_ids']
        change = rule.copy()
        change['kind'] = 'annotation_replacement'
        interventions.append(change)
        corrected = classify_annotations(effective_chebi_ids, client)
    else:
        corrected = dict(automatic)
    corrected_before_override = dict(corrected)

    # Stage 3: a manual class override can replace the final answer.
    if identifier in CLASS_OVERRIDES:
        rule = CLASS_OVERRIDES[identifier]
        change = rule.copy()
        change['kind'] = 'class_override'
        interventions.append(change)
        corrected = corrected.copy()
        corrected['status'] = 'manual_override'
        corrected['chebi_id'] = rule['chebi_id']
        corrected['chebi_class'] = rule['chebi_class']
        corrected['superclass'] = rule['superclass']
        
        # A manual override has no automatic ancestry path supporting it.
        corrected['source_annotation'] = None
        corrected['ancestry_path'] = []
    return dict(metabolite_id=identifier, model_annotations=chebi_ids,
                effective_annotations=effective_chebi_ids, automated=automatic,
                after_annotation_correction=corrected_before_override,
                final=corrected, manual_changes=interventions)


def print_classification(stage, result):
    """Print one classification stage, including its supporting path or error."""
    print(f"{stage}: {result['superclass']} ({result['status']})")
    if result['source_annotation']:
        print("  Matched model/effective annotation:", result['source_annotation'])
    if result['ancestry_path']:
        print("  ChEBI is-a path:", " -> ".join(result['ancestry_path']))
    if result['error']:
        print("  API error:", result['error'])


def print_details(row):
    """Explain one compound's automatic and manual stages in reading order."""
    print("\nMetabolite:", row['metabolite_id'])
    annotation_text = ', '.join(row['model_annotations']) or 'none'
    print("Model ChEBI annotations:", annotation_text)
    print_classification('Automatic result', row['automated'])
    for change in row['manual_changes']:
        if change['kind'] == 'annotation_replacement':
            print("Manual annotation supplied:", ', '.join(change['chebi_ids']))
            print("  Reason:", change['reason'])
            print_classification('After annotation correction', row['after_annotation_correction'])
        elif change['kind'] == 'class_override':
            print("Final class override:", change['superclass'])
            print("  Reason:", change['reason'])


def select_chebi_id(chebi_ids, matched_id=None):
    """Choose a supplied ID: the successful match, otherwise the lowest number.

    The fallback is only a reproducible representative, not a claim that this ID
    is chemically better than the other annotations. JSON retains the full list.
    """
    if not chebi_ids:
        return ''
    ids = sorted(set(normalize_id(value) for value in chebi_ids),
                 key=lambda value: int(value.split(':')[1]))
    if matched_id is not None and normalize_id(matched_id) in ids:
        return normalize_id(matched_id)
    return ids[0]


def selected_compound(row):
    """Prefer the effective traversal root, even if a class override follows."""
    return select_chebi_id(row['effective_annotations'],
                           row['after_annotation_correction']['source_annotation'])


def manual_source(change):
    """A Codex review of historical data does not change its authorship."""
    if change.get('added_by') != 'Codex':
        return 'manual'
    return 'Codex (human verified)' if change.get('human_verified') is True else 'Codex'


def write_classification_table(results, path, compound_names):
    """Export the effective compound and final class with independent sources."""
    with Path(path).open('x', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['bigg id', 'chebi id', 'chebi id source', 'chebi class',
                         'chebi class source', 'self defined super class'])
        for row in results:
            compound_id = selected_compound(row)
            final = row['final']
            compound_source = 'model' if compound_id else ''
            class_source = 'automatic' if final['chebi_id'] else ''
            for change in row['manual_changes']:
                if change['kind'] == 'annotation_replacement' and compound_id:
                    compound_source = manual_source(change)
                elif change['kind'] == 'class_override' and final['chebi_id']:
                    class_source = manual_source(change)

            compound_label = compound_id + ': ' + compound_names[compound_id] if compound_id else ''
            class_label = ''
            if final['chebi_id']:
                class_label = final['chebi_id'] + ': ' + final['chebi_class']
            writer.writerow([row['metabolite_id'], compound_label, compound_source,
                             class_label, class_source, final['superclass']])


def save_report(model_path, client, results, directory, write_tsv=False):
    """Save full JSON evidence and optionally the six-column classification TSV."""
    directory = Path(directory)
    output_names = ['classification_report.json']
    if write_tsv:
        output_names.append('met_chebi_class.tsv')
    # Check all requested outputs before creating either file.
    for name in output_names:
        if (directory / name).exists():
            raise FileExistsError('Refusing to overwrite: ' + str(directory / name))
    compound_names = {}
    if write_tsv:
        for row in results:
            for stage in ['automated', 'after_annotation_correction']:
                if row[stage]['status'] == 'api_error':
                    raise ValueError('Cannot export a classification TSV with API errors: '
                                     + row['metabolite_id'])
        # Resolve names before writing either output, so a failed lookup leaves
        # no incomplete report. Look up each selected compound only once.
        for row in results:
            compound_id = selected_compound(row)
            if compound_id and compound_id not in compound_names:
                compound_names[compound_id] = client.compound_name(compound_id)
    resolved_ids = {}
    for requested_id, answer in client.cache.items():
        resolved_ids[requested_id] = answer[0]
    report = dict(
        retrieved_at=datetime.now(timezone.utc).isoformat(),
        model=str(model_path.resolve()),
        model_sha256=hashlib.sha256(model_path.read_bytes()).hexdigest(),
        api_base_url=BASE_URL, endpoint='/ontology/parents/{chebi_id}/',
        method='Group priority, shortest is-a path, rule-file class order; multi-source breadth-first search',
        class_rules=CLASS_RULES, resolved_ids=resolved_ids,
        compound_names=compound_names,
        requests_made=client.requests_made, results=results,
    )

    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    with (directory / 'classification_report.json').open('x') as handle:
        json.dump(report, handle, indent=2)
        handle.write('\n')
    if write_tsv:
        write_classification_table(results, directory / 'met_chebi_class.tsv', compound_names)


def main(model_path=MODEL, metabolite_ids=None, all_metabolites=False, report_dir=None, verbose=False, write_tsv=False):
    """Run a subset; return results without export, or None after saving a report.

    main()                                   # Seven example compounds
    main(metabolite_ids=['M_glc__D_e'])        # One compound
    main(all_metabolites=True)               # Explicit full-model run

    Nothing is saved unless report_dir is supplied. Output files must be new.
    Add write_tsv=True to also save met_chebi_class.tsv using final classifications.
    Only compounds selected for this run are included; use all_metabolites=True
    for the full model. The original reference table is never modified.
    Default output is brief progress and one summary. Use verbose=True for paths
    and manual corrections; unchanged stages are not printed twice.
    API failures remain visible in the output instead of becoming ordinary 'other'.
    """
    # Check options before loading the model or contacting ChEBI.
    if write_tsv and report_dir is None:
        raise ValueError('write_tsv=True requires report_dir')
    if report_dir is not None:
        names = ['classification_report.json']
        if write_tsv:
            names.append('met_chebi_class.tsv')
        for name in names:
            if (Path(report_dir) / name).exists():
                raise FileExistsError('Refusing to overwrite: ' + str(Path(report_dir) / name))
    
    if all_metabolites and metabolite_ids is not None:
        raise ValueError('Choose either metabolite_ids or all_metabolites=True, not both')
    if all_metabolites:
        selected = None
    elif metabolite_ids is None:
        selected = SAMPLE
    else:
        if isinstance(metabolite_ids, str) or not metabolite_ids:
            raise ValueError('metabolite_ids must be a nonempty list of metabolite IDs')
        selected = metabolite_ids

    # 1. Load the local model and extract its original ChEBI annotations.
    import reframed
    model_path = Path(model_path)
    print('Loading local model:', model_path)
    model = reframed.load_cbmodel(str(model_path))
    annotations_by_metabolite = extract_annotations(model, selected)

    # 2. Reuse one connection/cache while classifying all selected compounds.
    client = ChebiClient()
    results = []
    for number, (identifier, chebi_ids) in enumerate(annotations_by_metabolite.items(), 1):
        if number == 1 or number % 50 == 0 or number == len(annotations_by_metabolite):
            print(f"Classifying {number}/{len(annotations_by_metabolite)}: {identifier}")
        row = classify_metabolite(identifier, chebi_ids, client)
        results.append(row)
        if verbose:
            print_details(row)

    # 3. Display a summary. Detailed evidence is exported only when requested.

    print('Uncached ChEBI lookups:', client.requests_made)
    if report_dir is not None:
        save_report(model_path, client, results, report_dir, write_tsv=write_tsv)
        print('Saved report in:', report_dir)
    else:
        print('No files written.')
        return results


if __name__ == '__main__':
    main()
