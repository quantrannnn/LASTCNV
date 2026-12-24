import argparse
import os
import re
import pandas as pd


def process_main(row, min_cov=80):
    cov = pd.to_numeric(str(row['covPct']).strip().rstrip('%'), errors='coerce')
    return ('P' if row['strand2'] == '+' else 'p') if pd.notna(cov) and cov >= min_cov else 'F'


def process_table(path, kind, min_cov):
    if not os.path.isfile(path):
        return None
    df = pd.read_csv(path, sep='\t', dtype={'sample': str, 'name1': str})
    if df.empty:
        print(f'Skipping empty file: {path}')
        return None
    if 'sample' not in df.columns:
        raise ValueError(f"Missing 'sample' column: {path}")
    if kind == 'main':
        df['qual'] = df.apply(lambda row: process_main(row, min_cov), axis=1)
    else:
        positive, negative = ('U', 'u') if kind == 'upstream' else ('D', 'd')
        df['qual'] = df['strand2'].map(lambda s: positive if s == '+' else negative)
    return df


def process_sequence(sequence):
    sequence = ''.join(c for c in sequence if c in 'UuPpDd')
    upper = re.search(r'U(P+)D', sequence)
    lower = re.search(r'd(p+)u', sequence)
    if upper or lower:
        return 'yes', max(len(upper.group(1)) if upper else 0,
                          len(lower.group(1)) if lower else 0)
    return 'no', max((len(m.group()) for m in re.finditer(r'[P]+|[p]+', sequence)), default=0)


def calculate_metrics(group):
    filtered = group[group['qual'].isin(list('PpUuDd'))].reset_index(drop=True)
    seq = ''.join(filtered['qual'].astype(str))
    upper = re.search(r'U(P+)D', seq)
    lower = re.search(r'd(p+)u', seq)
    overlap_length = None
    if upper or lower:
        match = upper if upper else lower
        start = match.start(1)
        end = match.end(1)
        p_rows = filtered.iloc[start:end]
        left = filtered.iloc[match.start()]
        right = filtered.iloc[match.end() - 1]
        if len(p_rows) >= 2:
            overlap_length = float(p_rows.iloc[0]['end1']) - float(p_rows.iloc[1]['zstart1'])
        numerator = float(right['zstart1']) - float(left['end1'])
        if overlap_length is not None and overlap_length > 50:
            numerator += overlap_length * (len(p_rows) - 1)
        size = float(p_rows.iloc[0]['size2'])
        return (round(numerator / size) if size else None), overlap_length

    for pattern in ('UD', 'du'):
        match = re.search(pattern, seq)
        if match:
            left = filtered.iloc[match.start()]
            right = filtered.iloc[match.start() + 1]
            gap = float(right['zstart1']) - float(left['end1'])
            size = float(left['size2'])
            if -500 < gap < 0.5 * size:
                return 0, None
            break
    return None, None


def main():
    parser = argparse.ArgumentParser(description='Combine LASTZ results and calculate P counts.')
    parser.add_argument('-C', type=float, default=80, metavar='PERCENT',
                        help='Minimum covPct for P/p (default: 80)')
    args = parser.parse_args()
    if not 0 <= args.C <= 100:
        parser.error('-C must be between 0 and 100')

    base = os.getcwd()
    tables = []
    for position in sorted(os.listdir(base)):
        directory = os.path.join(base, position, 'lastz_result')
        if not os.path.isdir(directory):
            continue
        print(f'Processing {position}')
        pieces = []
        for suffix, kind in (('', 'main'), ('_upstream', 'upstream'), ('_downstream', 'downstream')):
            path = os.path.join(directory, f'{position}{suffix}.txt')
            table = process_table(path, kind, args.C)
            if table is not None:
                pieces.append(table)
        if pieces:
            combined = pd.concat(pieces, ignore_index=True)
            combined.insert(0, 'position', position)
            tables.append(combined)
    if not tables:
        parser.error('No nonempty LASTZ result tables found')

    df = pd.concat(tables, ignore_index=True)
    df['zstart1'] = pd.to_numeric(df['zstart1'], errors='coerce')
    df = df.sort_values(['position', 'name1', 'zstart1'], kind='stable')
    df.to_csv(os.path.join(base, 'lastz_output.txt'), sep='\t', index=False)

    df['ID'] = df['position'].astype(str) + '_' + df['sample'].astype(str) + '_' + df['name1'].astype(str)
    df = df.sort_values(['ID', 'zstart1'], kind='stable')
    results = []
    for identifier, group in df.groupby('ID', sort=False):
        sequence = ''.join(group['qual'].fillna('').astype(str))
        full, p_count = process_sequence(sequence)
        p_cal, overlap_length = calculate_metrics(group)
        if p_cal == 0:
            full = 'yes'
        results.append({'ID': identifier, 'full': full, 'sequence': sequence,
                        'p_count': p_count, 'p_cal': p_cal,
                        'overlap_length': overlap_length})
    pd.DataFrame(results, columns=['ID', 'full', 'sequence', 'p_count', 'p_cal', 'overlap_length']).to_csv(
        os.path.join(base, 'p_count_table.txt'), sep='\t', index=False)
    print(f'Saved lastz_output.txt and p_count_table.txt ({len(results)} IDs)')


if __name__ == '__main__':
    main()
