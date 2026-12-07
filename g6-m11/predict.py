"""Frozen GP08 cause-specific Cox scores; no fitting or absolute risk estimation."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent
EXPECTED_HASH = '9b66eb6b820a0fc765e15e8224c7db4d21c369e09745231d92ce9c7c4f0ff262'
ALIASES = {'G6': 'CORE6', 'M11': 'MIXED11', 'CORE6': 'CORE6', 'MIXED11': 'MIXED11'}

def load_model(name):
    if name not in ALIASES:
        raise ValueError('Unknown model: ' + str(name))
    raw = (ROOT / 'models/FROZEN_MODELS.json').read_bytes()
    if hashlib.sha256(raw).hexdigest() != EXPECTED_HASH:
        raise ValueError('Original frozen model checksum mismatch')
    return next(m for m in json.loads(raw)['models'] if m['entity'] == ALIASES[name])

def finite(value, field):
    try:
        x = float(value)
    except (ValueError, TypeError):
        raise ValueError('Missing or nonnumeric value: ' + field)
    if not math.isfinite(x):
        raise ValueError('Nonfinite value: ' + field)
    return x

def score(row, model):
    """Input mapping with CTS5 and Entrez ID keys, on original GP08 expression scale."""
    c = finite(row.get('CTS5'), 'CTS5')
    genes = {}
    medians = {}
    for term in model['terms']:
        for g, median in term['reference_medians'].items():
            if g in medians and medians[g] != median:
                raise ValueError('Inconsistent frozen median')
            medians[g] = median
            genes[g] = finite(row.get(g), g)
    delta = {g: genes[g]-m for g,m in medians.items()}
    if any(abs(x) >= 40 for x in delta.values()):
        raise ValueError('EXPONENT_RANGE: verify original expression scale')
    a = {g: 2.0**x for g,x in delta.items()}
    components = []
    for t in model['terms']:
        g, h, transform = t['a'], t['b'], t['transform']
        if transform == 'LINEAR':
            f = genes[g]
        elif transform == 'EXP':
            f = a[g]
        elif transform == 'RATIO':
            f = a[g] / a[h]
        else:
            raise ValueError('Unsupported transform: ' + transform)
        components.append(t['beta'] * ((f-t['mean'])/t['sd']))
    molecular = math.fsum(components)
    clinical = model['clinical_beta'] * (c-model['clinical_mean'])
    return {'molecular_score': molecular, 'clinical_score': clinical,
            'linear_predictor': clinical+molecular,
            'death_linear_predictor': model['death_clinical_beta']*c}

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--model', required=True, choices=ALIASES)
    parser.add_argument('--input', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    model = load_model(args.model)
    if args.input.resolve() == args.output.resolve():
        parser.error('Input and output must differ')
    results = []
    with args.input.open(newline='', encoding='utf-8-sig') as src:
        reader = csv.DictReader(src)
        required = {'CTS5'} | {g for t in model['terms'] for g in t['reference_medians']}
        headers = reader.fieldnames or []
        if len(headers) != len(set(headers)) or not required.issubset(headers):
            parser.error('Duplicate or missing input columns: ' + ', '.join(sorted(required-set(headers))))
        for i,row in enumerate(reader, 1):
            try:
                result = score(row, model)
            except ValueError as exc:
                parser.error('Row %d: %s' % (i,exc))
            results.append({'sample_id': row.get('sample_id', str(i)), 'model': model['entity'], **result})
    fields = ['sample_id','model','molecular_score','clinical_score','linear_predictor','death_linear_predictor']
    with args.output.open('w',newline='',encoding='utf-8') as dst:
        writer = csv.DictWriter(dst, fieldnames=fields)
        writer.writeheader()
        writer.writerows(results)

if __name__ == '__main__':
    main()
