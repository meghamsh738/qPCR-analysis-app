"""Cell-level hints for pasted qPCR instrument tables."""

from __future__ import annotations

import re

from qpcr_io import read_table, suggested_mapping


def paste_grid_issues(value: str) -> list[dict[str, int | str]]:
    if not value.strip():
        return []
    try:
        table, details = read_table(value.encode('utf-8'), 'Pasted plate.tsv')
    except (UnicodeError, ValueError) as error:
        return [{'row': 0, 'col': 0, 'message': str(error)}]

    match = re.search(r'header row (\d+)', details)
    header_row = max(0, int(match.group(1)) - 1) if match else 0
    columns = list(table.columns)
    mapping = suggested_mapping(table)
    issues: list[dict[str, int | str]] = []
    missing = [field for field in ['Well', 'Gene', 'Label', 'Cq'] if not mapping.get(field)]
    if missing:
        issues.append({
            'row': header_row,
            'col': 0,
            'message': f"Add or rename columns for: {', '.join(missing)}.",
        })

    for row_index, (_, row) in enumerate(table.iterrows(), start=header_row + 1):
        if not any(str(value).strip() for value in row.tolist()):
            issues.append({'row': row_index, 'col': 0, 'message': 'This row is blank.'})
            continue
        for field in ['Well', 'Gene', 'Label', 'Cq']:
            source = mapping.get(field)
            if not source:
                continue
            column = columns.index(source)
            raw = str(row[source])
            if not raw.strip():
                issues.append({'row': row_index, 'col': column, 'message': f'{field} is missing.'})
            elif field == 'Cq' and raw.strip().casefold() != 'undetermined':
                try:
                    float(raw)
                except ValueError:
                    issues.append({'row': row_index, 'col': column, 'message': 'Cq must be numeric or Undetermined.'})
    return issues
