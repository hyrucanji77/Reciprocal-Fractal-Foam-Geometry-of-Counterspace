#!/usr/bin/env python3
"""Audit reporting fidelity of the manufactured Z1 fixture.

Run consistency_recipe_audit.py first to recompute the scientific data. This
separate driver checks the CSV, the manuscript's reported numbers, four tail
expressions, and the scientific script digest. It does not certify floating-
point roundoff, physical boundary conditions, or the source-to-arithmetic map.
Only the Python standard library is required by this reporting driver.
"""
from __future__ import annotations
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FIXTURES = ('regular_16_cell', 'affine_skew_16_cell')
METRICS = (
    ('volume', '.12f'), ('energy_sum', '.12f'),
    ('q_infinity', '.12f'), ('derivative_norm_infinity', '.12f'),
    ('log_Z', '.12f'), ('minus_log_derivative', '.12f'),
    ('log_error', '.3e'), ('log_bound', '.3e'),
    ('derivative_error', '.3e'), ('derivative_bound', '.3e'),
    ('min_response_eigenvalue', '.12f'),
    ('factorization_max', '.3e'), ('trace_max', '.3e'),
)

def get_metric(data: dict, fixture: str, key: str) -> float:
    if key in ('factorization_max', 'trace_max'):
        part = 'resolvent_factorization' if key == 'factorization_max' else 'resolvent_trace'
        return max(float(data['checks'][f'{fixture}_{part}_{i}']['error']) for i in range(2))
    return float(data['fixtures'][fixture][key])

def tex_number(value: float, fmt: str) -> str:
    text = format(value, fmt)
    if 'e' in fmt:
        mantissa, exponent = text.split('e')
        return '$' + mantissa + r'\times10^{' + str(int(exponent)) + '}$'
    return '$' + text + '$'

def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, default=ROOT/'data/consistency_recipe_audit.json')
    parser.add_argument('--tex', type=Path, default=ROOT/'main.tex')
    parser.add_argument('--csv', type=Path, default=ROOT/'data/z1_fixture_summary.csv')
    parser.add_argument('--output', type=Path, default=ROOT/'verification/v7/z1_report_check.json')
    args = parser.parse_args()
    data = json.loads(args.data.read_text(encoding='utf-8'))
    text = args.tex.read_text(encoding='utf-8')
    with args.csv.open(newline='', encoding='utf-8') as handle:
        csv_rows = {row['quantity']: row for row in csv.DictReader(handle)}
    checks: list[dict] = []

    def record(name: str, passed: bool, **details: object) -> None:
        entry = {'name': name, 'passed': bool(passed), **details}
        checks.append(entry)
        if not passed:
            raise AssertionError(json.dumps(entry, sort_keys=True))

    script = ROOT/'code/consistency_recipe_audit.py'
    record('scientific_script_digest', hashlib.sha256(script.read_bytes()).hexdigest() == data['script_sha256'])
    record('scientific_checks_report_pass', all(x['passed'] is True for x in data['checks'].values()))
    record('declared_scientific_counts',
           sum(x['kind']=='exact_symbolic' for x in data['checks'].values()) == data['exact_count'] == 41
           and sum(x['kind']=='finite_precision' for x in data['checks'].values()) == data['numerical_count'] == 32)
    record('summary_metric_inventory', set(csv_rows) == {x[0] for x in METRICS})
    printed = 0
    for key, fmt in METRICS:
        for fixture in FIXTURES:
            actual = get_metric(data, fixture, key)
            stated = float(csv_rows[key][fixture])
            record(f'csv_{fixture}_{key}', stated == actual)
        marker = '% z1:' + key
        lines = [line for line in text.splitlines() if line.endswith(marker)]
        if lines:
            record('unique_table_row_'+key, len(lines) == 1)
            cells = lines[0].split('&')
            for index, fixture in enumerate(FIXTURES, start=1):
                expected = tex_number(get_metric(data, fixture, key), fmt)
                cell = cells[index].split(r'\\')[0].strip()
                record(f'printed_{fixture}_{key}', cell == expected, printed=cell)
                printed += 1
    is_main_table = r'\label{tab:v7-z1}' in text
    record('printed_table_completeness', printed == (26 if is_main_table else 0))
    if not is_main_table:
        # The companion deliberately cites the full table rather than duplicating it.
        for key, fmt in (('q_infinity','.12f'),('log_bound','.3e'),('factorization_max','.3e')):
            for fixture in FIXTURES:
                expected = tex_number(get_metric(data,fixture,key),fmt)
                record(f'companion_excerpt_{fixture}_{key}', expected in text, printed=expected)
                printed += 1
    for fixture in FIXTURES:
        f = data['fixtures'][fixture]
        n, Q, q, B = f['nodes'], f['Q'], f['q_infinity'], f['derivative_norm_infinity']
        record(fixture+'_finite_norm_domain', n == 9 and Q == 20 and 0 < q < 1 and B >= 0)
        for key, expected in (
            ('log_bound', n*q**(Q+1)/((Q+1)*(1-q))),
            ('derivative_bound', n*B*q**Q/(1-q)),
        ):
            recorded = f[key]
            record(fixture+'_recomputed_'+key, math.isclose(recorded,expected,rel_tol=5e-15), value=expected)
    report = {
        'scope': 'Reporting checks only; no new numerical experiment or continuum certificate.',
        'printed_comparisons': printed,
        'csv_comparisons': 26,
        'tail_formula_comparisons': 4,
        'checks': checks,
        'all_passed': all(c['passed'] for c in checks),
        'scientific_output_sha256': hashlib.sha256(args.data.read_bytes()).hexdigest(),
        'scientific_script_sha256': data['script_sha256'],
        'reporting_script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n',encoding='utf-8')
    print(json.dumps({k:v for k,v in report.items() if k!='checks'},indent=2))

if __name__ == '__main__':
    main()
