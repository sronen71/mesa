"""Compare two short MESA histories on the same sequence of model numbers."""
import math
import sys
from pathlib import Path


def read_history(folder):
    rows = (Path(folder) / 'LOGS/history.data').read_text().splitlines()
    names = rows[5].split()
    values = [dict(zip(names, map(float, row.split()), strict=True)) for row in rows[6:] if row.strip()]
    if not values or 'termination code: max_model_number' not in (Path(folder) / 'log').read_text():
        raise ValueError(f'Incomplete run in {folder}')
    return values


def compare(stock, candidate):
    pairs = list(zip(read_history(stock), read_history(candidate), strict=True))
    if any(a['model_number'] != b['model_number'] for a, b in pairs):
        raise ValueError('Compare at matched physical stages instead')
    print(f'{len(pairs)} matched models including first untimed step')
    for key in ('num_zones', 'time_step', 'center_ye', 'log_center_T', 'log_center_Rho',
                'center_entropy', 'center_o16', 'log_Lnuc', 'log_Lneu', 'radius', 'v_surf_km_s'):
        relative = key in ('time_step', 'radius')
        diffs = []
        for a, b in pairs:
            x, y = a[key], b[key]
            if not math.isfinite(x) or not math.isfinite(y):
                raise ValueError(f'Nonfinite {key}')
            diffs.append(abs(x - y) / (abs(x) if relative else 1))
        print(key, 'max relative' if relative else 'max absolute', f'{max(diffs):.6g}')


if __name__ == '__main__':
    compare(*sys.argv[1:])
