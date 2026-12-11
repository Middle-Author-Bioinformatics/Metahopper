"""Read saved, input-verified PathwayGenie component evidence for comparative views."""

# Allow direct execution from any working directory.
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
NOTE = ('Columns are configured PathwayGenie HMM components, not Bakta gene-name matches. '
        'Accepted HMM evidence does not establish specific enzyme activity or biological gene absence. '
        'Candidate hits are kept separate. Only components fully assayed across recovered, current sample bins appear; '
        'excluded components and their assay limitations are listed separately. '
        'Pseudogene flags belong to the Bakta view and are not inferred from HMM scores.')


def load_results(records, rank='genus'):
    from helper_script._internal.metahopper_pathway_view import read_results, result_directories
    results = {}
    for run, layout, _ in records:
        try:
            directories = result_directories(layout, rank)
            if not directories and (layout.base / 'pathways' / rank).is_dir():
                directories = [layout.base / 'pathways' / rank]
            if not directories:
                results[run.name] = dict(data=None, error='No saved PathwayGenie results for this sample')
                continue
            data = read_results(directories[0], layout.root, layout.stage, rank,
                                include_sequences=False, include_assets=False)
            results[run.name] = dict(data=data, error='')
        except (OSError, ValueError, KeyError, TypeError, AttributeError) as exc:
            results[run.name] = dict(data=None, error='PathwayGenie results unavailable: ' + str(exc))
    return results


def comparison(annotation, results):
    definitions, per_sample = {}, {}
    for sample, result in results.items():
        data = result.get('data')
        if not data: continue
        local = {}
        labels = {p['id']: p.get('label') or p['id'] for p in data.get('pathways', [])}
        panel = {p['component']: p for p in data.get('panel_genes', [])}
        for row in data['definitions']:
            component = row['component']
            local[component] = row
            gene = definitions.setdefault(component, dict(id=component, type='HMM component', category='Unassigned',
                product=panel.get(component, {}).get('gene') or row.get('label') or component, pathways=[], models=[]))
            category = labels.get(row['pathway'], row['pathway'])
            if category not in gene['pathways']: gene['pathways'].append(category)
            for model in panel.get(component, {}).get('models', '').split(';'):
                if model.strip() and model.strip() not in gene['models']: gene['models'].append(model.strip())
        for gene in definitions.values():
            gene['category'] = '; '.join(gene['pathways']) or 'Unassigned'
        per_sample[sample] = dict(data=data, definitions=local,
            bins={r['bin_id']: r for r in data['bins']},
            components={(r['bin_id'], r['component']): r for r in data['components']})
    genes = [definitions[k] for k in sorted(definitions)]
    genomes, matrix = [], []
    for original in annotation['genomes']:
        sample, name = original['sample'], original['bin']
        source = per_sample.get(sample)
        qc = source['bins'].get(name) if source else None
        trusted = bool(qc and qc.get('source_state') == 'current' and qc.get('status') == 'ok')
        reason = ('Current, input-verified PathwayGenie results' if trusted else
                  results.get(sample, {}).get('error') or ('No PathwayGenie assessment for this bin' if qc is None else
                  'PathwayGenie bin is ' + str(qc.get('source_state')) + ' / ' + str(qc.get('status'))))
        meta = dict(original, source='saved PathwayGenie HMM evidence', status='assessed' if trusted else 'not assessed',
                    annotation_note=reason)
        if source:
            meta['hmm_provenance'] = {key: source['data'].get(key) for key in ('directory', 'version', 'finished_utc', 'parameters', 'inputs')}
        cells = []
        for gene in genes:
            component, evidence, hits = gene['id'], reason, []
            copies, raw, scope = None, '', ''
            if original.get('bin_recovered') is False:
                state, evidence = 'Bin not recovered', 'No bin recovered in this sample; no gene-absence call'
            elif not trusted:
                state = 'Not assessed'
            elif component not in source['definitions']:
                state, evidence = 'Not assayed', 'This component is outside this sample\'s configured HMM panel'
            else:
                row = source['components'].get((name, component))
                scope = source['definitions'][component].get('assay_scope', '')
                if row is None:
                    state, evidence = 'Not assessed', 'Saved component evidence row is missing; no negative call inferred'
                else:
                    raw = row['state']
                    direct = [h for h in source['data']['hits'] if h['bin_id'] == name and component in h.get('components', '').split(';')]
                    accepted = [h for h in direct if h['status'] == 'accepted']
                    candidates = set(filter(None, row.get('candidate_proteins', '').split(';')))
                    hits = [dict(h) for h in source['data']['hits'] if h['bin_id'] == name and (
                        component in h.get('components', '').split(';') or h.get('protein') in candidates)]
                    if raw not in ('detected', 'candidate_only', 'not_detected', 'not_assayed', 'fusion_only_not_detected'):
                        state, evidence = 'Not assessed', 'Unsupported saved component state: ' + raw
                    elif raw == 'detected' and accepted:
                        state, copies = 'Detected', len({h['protein'] for h in accepted})
                    elif raw == 'detected' or accepted:
                        state, evidence = 'Not assessed', 'Component call and accepted HMM hits disagree; inspect saved outputs'
                    elif raw in ('not_assayed', 'fusion_only_not_detected'):
                        state = 'Not assayed'
                    elif raw == 'candidate_only' or candidates or direct:
                        state, copies = 'Candidate hit', 0
                    elif raw == 'not_detected':
                        state, copies = 'Not detected', 0
                    else:
                        state, evidence = 'Not assessed', 'Unsupported saved component state: ' + raw
                    if state != 'Not assessed':
                        evidence = ('Saved component state: ' + raw + '; assay scope: ' + scope + '. ' +
                                    str(row.get('notes') or '') + (' Fusion-only evidence does not separately assay this step.'
                                    if raw == 'fusion_only_not_detected' else ''))
                    if hits:
                        evidence += '\n' + '\n'.join(
                            f'{h.get("model_accession", "")} | {h["status"]} | {h.get("target_call", "")} | '
                            f'{h.get("protein", "")} {h.get("contig", "")}:{h.get("start", "")}-{h.get("end", "")} | '
                            f'bitscore {h.get("sequence_bit_score", "")}; E-value {h.get("sequence_evalue", "")}; '
                            f'HMM coverage {h.get("hmm_coverage", "")}' for h in hits)
            cells.append(dict(state=state, copies=copies, evidence=evidence, hits=hits, source_state=raw, assay_scope=scope))
        genomes.append(meta); matrix.append(cells)
    # Incomplete searches are validation errors. A panel deliberately lacking a
    # specific model is a different matter: do not plot its unmeasured reactions
    # as if they were gene calls. Use a common fully assayed component set.
    keep, excluded = [], []
    for j, gene in enumerate(genes):
        reasons = []
        for genome, row in zip(genomes, matrix):
            if genome.get('bin_recovered') is False or genome['status'] != 'assessed':
                continue
            cell = row[j]
            if cell['state'] == 'Not assayed' or cell['assay_scope'] != 'targeted':
                reasons.append(dict(sample=genome['sample'], reason=cell['evidence'], assay_scope=cell['assay_scope']))
        if reasons:
            excluded.append(dict(**gene, reasons=reasons))
        else:
            keep.append(j)
    return dict(schema='metahopper-gene-content-1', mode='pathway-hmm', genes=[genes[j] for j in keep], genomes=genomes,
                matrix=[[row[j] for j in keep] for row in matrix], excluded_components=excluded, note=NOTE,
                unavailable_reason='No fully assayed PathwayGenie components are available' if not keep else '')
