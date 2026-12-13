from pathlib import Path
import csv
import json
from decimal import Decimal as D, InvalidOperation


def number(text):
    try:
        return D(text)
    except InvalidOperation:
        return D('NaN')

out = Path(__file__).resolve().parent
reference = {'P': D('6842279.8774235262480592736744'),
             'rhoL': D('8676.4528556443341908204224'),
             'rhoV': D('8665.1463344039600528343775')}
radii = {'P': 'pressure_radius', 'rhoL': 'radiusL', 'rhoV': 'radiusV'}
reports = []
for mode in ('qualify', 'frozen'):
    with (out / f'software-{mode}.csv').open() as csv_file:
        rows = list(csv.DictReader(csv_file))
    errors = {name: [] for name in reference}
    failures = []
    enclosed = True
    for row in rows:
        issues = []
        for name, expected in reference.items():
            value, radius = number(row[name]), number(row[radii[name]])
            if value.is_finite():
                ratio = value / expected
                errors[name].append(abs(ratio - 1))
            if not value.is_finite() or value <= 0 or not radius.is_finite():
                issues.append(name)
                enclosed = False
            else:
                distance = abs(value - expected) if name == 'P' else abs(ratio.ln())
                if distance > radius:
                    issues.append(radii[name])
                    enclosed = False
        tolerance = number(row['requested_row_tolerance'])
        for field in ('raw_residual', 'classified_residual'):
            residual = number(row[field])
            if (not residual.is_finite() or not tolerance.is_finite()
                    or not 0 <= residual <= min(tolerance, D('1e-10'))):
                issues.append(field)
        if row['requested_tolerance'] != '1' or row['cause']:
            issues.append('closure_or_estimate')
        if row['decisions'] != '1' or row['activations'] != '1':
            issues.append('precision_activation')
        if row['success'] != '1' or row['bits'] != '64':
            issues.append('success_or_precision')
        if issues:
            failures.append(dict(row=row, checks=issues))
    maxima = {name: str(max(values)) if values else None for name, values in errors.items()}
    reports.append(dict(mode=mode, rows=len(rows), successes=sum(int(row['success']) for row in rows),
                        errors=maxima, enclosed=enclosed, bits=sorted({row['bits'] for row in rows}),
                        failures=failures))

(out / 'software-summary.json').write_text(json.dumps(reports, indent=2))
print(json.dumps(reports, indent=2))
assert all(report['rows'] == report['successes'] == 18 and report['enclosed']
           and report['bits'] == ['64'] and not report['failures']
           and max(D(report['errors'][name]) for name in reference) <= D('1e-7')
           for report in reports)
