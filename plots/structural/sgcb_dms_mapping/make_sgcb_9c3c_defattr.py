#!/usr/bin/env python3
"""Generate an SGCB per-residue DMS attribute file for rabbit 9C3C chain b.

Input: JCI168156.sdt1-6.xlsx, sheet 'Table S2 (All Scores)'
       9C3C (1).cif (experimental rabbit DGC)

Only Python standard library and Biopython are used; the input Excel file is
read-only. No clinical classifications, zero-imputations, or score rescaling.

Usage:
  python make_sgcb_9c3c_defattr.py --xlsx JCI168156.sdt1-6.xlsx \\
      --cif '9C3C (1).cif' --out results
"""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path
import statistics
import sys
import xml.etree.ElementTree as ET
from zipfile import ZipFile

from Bio.Align import PairwiseAligner
from Bio.PDB import MMCIFParser
from Bio.SeqUtils import seq1

MAIN_NS = 'http://schemas.openxmlformats.org/spreadsheetml/2006/main'
REL_NS = 'http://schemas.openxmlformats.org/officeDocument/2006/relationships'
PACK_NS = 'http://schemas.openxmlformats.org/package/2006/relationships'
SHEET_NAME = 'Table S2 (All Scores)'
CHAIN_ID = 'b'  # exact auth_asym_id in 9C3C, not uppercase B
ATTR_NAME = 'mean_sgcb_dms'


def tag(local):
    return '{' + MAIN_NS + '}' + local


def read_score_sheet(xlsx_path: Path) -> list[dict]:
    """Read only Table S2 with stdlib OOXML, resolving shared strings.

    This preserves the published numeric score values; no workbook modification.
    """
    with ZipFile(xlsx_path) as z:
        shared = []
        if 'xl/sharedStrings.xml' in z.namelist():
            for item in ET.fromstring(z.read('xl/sharedStrings.xml')):
                shared.append(''.join(t.text or '' for t in item.iter(tag('t'))))

        book = ET.fromstring(z.read('xl/workbook.xml'))
        relationships = ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))
        rel_to_target = {
            r.attrib['Id']: r.attrib['Target'].lstrip('/') for r in relationships
        }
        sheet_path = None
        for s in book.find(tag('sheets')):
            if s.attrib.get('name') == SHEET_NAME:
                target = rel_to_target[s.attrib['{' + REL_NS + '}id']]
                sheet_path = target if target.startswith('xl/') else 'xl/' + target
                break
        if sheet_path is None:
            raise ValueError(f'Expected worksheet not found: {SHEET_NAME}')

        xml = ET.fromstring(z.read(sheet_path))
        data = xml.find(tag('sheetData'))
        rows = []
        for row in data:
            cells = {}
            for c in row:
                addr = c.attrib['r']
                col = ''.join(x for x in addr if x.isalpha())
                v = c.find(tag('v'))
                inline = c.find(tag('is'))
                if v is None and inline is None:
                    continue
                if v is not None:
                    value = v.text if v.text is not None else ''
                    if c.attrib.get('t') == 's':
                        value = shared[int(value)]
                else:
                    value = ''.join(t.text or '' for t in inline.iter(tag('t')))
                cells[col] = value
            if cells:
                rows.append(cells)

    if not rows:
        raise ValueError('SGCB score sheet is empty')
    name_to_col = {str(value).strip(): col for col, value in rows[0].items()}
    wanted = (
        'AA1', 'Position', 'AA2', 'Variant', 'Consequence',
        'Functional_Score_Prediction', 'Functional_Score',
    )
    missing = [name for name in wanted if name not in name_to_col]
    if missing:
        raise ValueError('Missing columns in Table S2: ' + ', '.join(missing))

    result = []
    for index, r in enumerate(rows[1:], start=2):
        item = {name: r.get(name_to_col[name], '').strip() for name in wanted}
        if not item['Position']:
            continue
        try:
            item['position'] = int(item['Position'])
        except ValueError as exc:
            raise ValueError(f'Invalid SGCB position on Excel row {index}') from exc
        if item['Consequence'].strip().lower() != 'missense':
            continue
        raw_score = item['Functional_Score']
        if raw_score in ('', '-', 'NA', 'NaN', 'nan'):
            item['score'] = None
        else:
            try:
                item['score'] = float(raw_score)
            except ValueError as exc:
                raise ValueError(f'Invalid SGCB Functional_Score at Excel row {index}: {raw_score}') from exc
        item['excel_row'] = index
        result.append(item)
    return result


def get_human_means(rows: list[dict]) -> tuple[list[dict], dict[int, str]]:
    by_position = defaultdict(list)
    for row in rows:
        by_position[row['position']].append(row)
    means = []
    human_sequence = {}
    for position in sorted(by_position):
        group = by_position[position]
        refs = {r['AA1'] for r in group}
        if len(refs) != 1:
            raise ValueError(f'Conflicting human SGCB reference AA at {position}: {refs}')
        ref = refs.pop()
        human_sequence[position] = ref
        for r in group:
            if r['AA2'] == ref:
                raise ValueError(f'Self substitution at position {position}: {r["Variant"]}')
            # A published Variant-label typo is reported separately; the AA1,
            # Position and AA2 columns define the actual substitution.
            r['variant_label_matches_columns'] = (
                r['Variant'] == f'{ref}{position}{r["AA2"]}'
            )
        alternate_set = {r['AA2'] for r in group}
        if len(group) != len(alternate_set) or len(alternate_set) != 19:
            raise ValueError(f'Expected 19 unique substitutions at SGCB {position}, found {len(group)}')
        values = [r['score'] for r in group if r['score'] is not None]
        if not values:
            mean_score, median_score = None, None
        else:
            mean_score = statistics.fmean(values)
            median_score = statistics.median(values)
        means.append({
            'human_position': position,
            'human_WT_AA': ref,
            'mean_Functional_Score': mean_score,
            'median_Functional_Score': median_score,
            'n_total_substitutions': len(group),
            'n_scored_substitutions': len(values),
            'n_missing_scores': len(group) - len(values),
            'n_nonfunctional_called': sum(
                r['Functional_Score_Prediction'] == 'Non-Functional' for r in group
            ),
            'n_functional_called': sum(
                r['Functional_Score_Prediction'] == 'Functional' for r in group
            ),
        })
    return means, human_sequence


def get_rabbit_residues(cif_path: Path) -> dict[int, str]:
    st = MMCIFParser(QUIET=True, auth_chains=True, auth_residues=True).get_structure('9C3C', str(cif_path))
    model = next(st.get_models())
    if CHAIN_ID not in model:
        raise ValueError(f'Chain {CHAIN_ID!r} not present in 9C3C, found {[c.id for c in model]}')
    chain = model[CHAIN_ID]
    result = {}
    for residue in chain:
        if residue.id[0] != ' ':
            continue
        number = residue.id[1]
        if residue.id[2] != ' ':
            raise ValueError('Unexpected SGCB insertion code; need explicit mapping')
        amino = seq1(residue.resname, custom_map={'UNK': 'X'})
        if len(amino) != 1 or amino == 'X':
            raise ValueError(f'Unexpected SGCB residue at {number}: {residue.resname}')
        if number in result:
            raise ValueError(f'Duplicate rabbit SGCB residue number: {number}')
        result[number] = amino
    return result


def verify_numbering(human_seq: dict[int, str], rabbit: dict[int, str]):
    """Check no internal gap is preferred when aligning covered human/rabbit stretch."""
    mapped = sorted(set(human_seq) & set(rabbit))
    if not mapped or mapped != list(range(min(mapped), max(mapped) + 1)):
        raise ValueError('SGCB matched numbering not consecutive; check mapping manually')
    human_letters = ''.join(human_seq[i] for i in mapped)
    rabbit_letters = ''.join(rabbit[i] for i in mapped)
    aligner = PairwiseAligner()
    aligner.mode = 'global'
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -6
    aligner.extend_gap_score = -1
    align = aligner.align(human_letters, rabbit_letters)[0]
    if any((end1 - start1) != (end2 - start2) for (start1, end1), (start2, end2) in zip(*align.aligned)):
        raise ValueError('Alignment suggests sequence insertion/deletion: do not assume 1:1 numbering')
    if len(align.aligned[0]) != 1 or len(align.aligned[1]) != 1:
        raise ValueError('Internal gaps identified; verify human-rabbit numbering manually')
    return mapped


def fmt(value):
    return '' if value is None else format(value, '.12g') if isinstance(value, float) else str(value)


def write_tsv(path: Path, fields: list[str], rows: list[dict]):
    with path.open('w', encoding='utf-8', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=fields, delimiter='\t', lineterminator='\n', extrasaction='ignore')
        writer.writeheader()
        for row in rows:
            writer.writerow({k: fmt(row.get(k)) for k in fields})


def write_defattr(path: Path, records: list[dict], conserved_only: bool = False):
    with path.open('w', encoding='utf-8', newline='\n') as f:
        f.write('# Human SGCB JCI 2023 Table S2 missense Functional_Score averaged per position.\n')
        f.write('# Rabbit SGCB 9C3C auth chain b; matching human numbering 57-317.\n')
        f.write('# Nine non-identical rabbit reference AA positions included unless conserved-only.\n')
        f.write('# Blanks omitted, never imputed. Lower scores = worse SGCB function.\n')
        f.write(f'attribute: {ATTR_NAME}\n')
        f.write('match mode: any\n')
        f.write('recipient: residues\n')
        for rec in records:
            score = rec['mean_Functional_Score']
            if score is None or rec['human_position'] is None:
                continue
            if conserved_only and rec['reference_status'] != 'same_AA':
                continue
            # Leading and separating tab characters required by ChimeraX defattr format.
            f.write(f'\t/{CHAIN_ID}:{rec["rabbit_position"]}\t{fmt(score)}\n')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--xlsx', type=Path, required=True, help='JCI168156.sdt1-6.xlsx')
    ap.add_argument('--cif', type=Path, required=True, help='9C3C mmCIF rabbit structure')
    ap.add_argument('--out', type=Path, default=Path('SGCB_9C3C_output'))
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    raw = read_score_sheet(args.xlsx)
    human_means, human = get_human_means(raw)
    rabbit = get_rabbit_residues(args.cif)
    mapped_pos = verify_numbering(human, rabbit)
    means_lookup = {r['human_position']: r for r in human_means}
    rabbit_rows = []
    discrepancies = []
    for pos in sorted(rabbit):
        if pos not in means_lookup:
            rec = {
                'rabbit_position': pos, 'rabbit_WT_AA': rabbit[pos],
                'human_position': None, 'human_WT_AA': None,
                'reference_status': 'no_human_counterpart',
                'mean_Functional_Score': None, 'median_Functional_Score': None,
                'n_scored_substitutions': 0, 'n_missing_scores': None,
            }
        else:
            h = means_lookup[pos]
            status = 'same_AA' if h['human_WT_AA'] == rabbit[pos] else 'different_AA'
            rec = {
                'rabbit_position': pos, 'rabbit_WT_AA': rabbit[pos],
                'human_position': pos, 'human_WT_AA': h['human_WT_AA'],
                'reference_status': status,
                'mean_Functional_Score': h['mean_Functional_Score'],
                'median_Functional_Score': h['median_Functional_Score'],
                'n_scored_substitutions': h['n_scored_substitutions'],
                'n_missing_scores': h['n_missing_scores'],
            }
        rabbit_rows.append(rec)
        if rec['reference_status'] != 'same_AA':
            discrepancies.append(rec)

    human_fields = list(human_means[0].keys())
    rabbit_fields = list(rabbit_rows[0].keys())
    write_tsv(args.out / '01_SGCB_human_position_means.tsv', human_fields, human_means)
    write_tsv(args.out / '02_SGCB_rabbit_9C3C_position_means.tsv', rabbit_fields, rabbit_rows)
    write_tsv(args.out / '03_SGCB_rabbit_human_reference_differences.tsv', rabbit_fields, discrepancies)
    write_defattr(args.out / 'mean_score_sgcb_rabbit_9C3C.defattr', rabbit_rows)
    write_defattr(args.out / 'mean_score_sgcb_rabbit_9C3C_conserved_only.defattr', rabbit_rows, True)

    variant_fields = [
        'human_position', 'human_WT_AA', 'mutant_AA', 'variant',
        'published_Variant', 'variant_label_matches_columns',
        'Functional_Score', 'Functional_Score_Prediction', 'rabbit_WT_AA',
        'rabbit_position', 'reference_status', 'excel_row',
    ]
    rabbit_lookup = {r['rabbit_position']: r for r in rabbit_rows}
    variants = []
    for r in sorted(raw, key=lambda x: (x['position'], x['AA2'])):
        rr = rabbit_lookup.get(r['position'])
        variants.append({
            'human_position': r['position'], 'human_WT_AA': r['AA1'],
            'mutant_AA': r['AA2'],
            'variant': f'{r["AA1"]}{r["position"]}{r["AA2"]}',
            'published_Variant': r['Variant'],
            'variant_label_matches_columns': r['variant_label_matches_columns'],
            'Functional_Score': r['score'],
            'Functional_Score_Prediction': r['Functional_Score_Prediction'],
            'rabbit_WT_AA': rr['rabbit_WT_AA'] if rr is not None else None,
            'rabbit_position': rr['rabbit_position'] if rr is not None else None,
            'reference_status': rr['reference_status'] if rr is not None else 'not_resolved_9C3C',
            'excel_row': r['excel_row'],
        })
    write_tsv(args.out / '04_SGCB_all_variant_scores_mapped.tsv', variant_fields, variants)

    published_label_discrepancies = [r for r in raw if not r['variant_label_matches_columns']]
    write_tsv(args.out / '05_published_variant_label_discrepancies.tsv',
              ['excel_row', 'position', 'AA1', 'AA2', 'Variant', 'score'],
              published_label_discrepancies)
    sample = [r['mean_Functional_Score'] for r in human_means if r['mean_Functional_Score'] is not None]
    full = sum(r['n_scored_substitutions'] for r in human_means)
    summary = '\n'.join([
        'SGCB DMS -> rabbit 9C3C analysis',
        'Source sheet: Table S2 (All Scores) / Functional_Score',
        f'Human positions: {len(human_means)}',
        f'Variants: {len(raw)}',
        f'Numeric scores: {full}',
        f'Missing scores excluded: {len(raw) - full}',
        f'Inconsistent source Variant labels (AA1/Position/AA2 used): {[(r["excel_row"], r["Variant"], r["AA1"] + str(r["position"]) + r["AA2"]) for r in published_label_discrepancies]}',
        f'Rabbit chain b resolved residues: {len(rabbit)} ({min(rabbit)}-{max(rabbit)})',
        f'Rabbit positions with human DMS counterpart: {sum(r["human_position"] is not None for r in rabbit_rows)}',
        f'Conserved rabbit reference AA positions: {sum(r["reference_status"] == "same_AA" for r in rabbit_rows)}',
        f'Rabbit/human AA-different positions: {[r["rabbit_position"] for r in rabbit_rows if r["reference_status"] == "different_AA"]}',
        f'Unmapped rabbit residues: {[r["rabbit_position"] for r in rabbit_rows if r["reference_status"] == "no_human_counterpart"]}',
        f'Human means range: {min(sample):.4f} to {max(sample):.4f}',
        f'Human means median: {statistics.median(sample):.4f}',
        '',
        'Interpretation: lower Functional_Score = poorer SGCB surface-expression assay outcome.',
        'Human SGCA SMuRF and published SGCB DMS scores have different score scales.',
        'Raw score values must not be treated as quantitatively interchangeable.',
        '',
    ])
    (args.out / '00_quality_control.txt').write_text(summary, encoding='utf-8')
    print(summary)


if __name__ == '__main__':
    main()
