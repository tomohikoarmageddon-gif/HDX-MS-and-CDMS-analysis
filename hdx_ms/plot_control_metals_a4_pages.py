#!/usr/bin/env python3
"""Create only separate 5 x 10 A4 PNG pages for a Control/CaCl2/MgCl2 pool."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import plot_uptake_pool_a4 as base


def run_pages(input_file, output_dir, dpi=100):
    input_file, output_dir = Path(input_file).expanduser().resolve(), Path(output_dir)
    base.STATE_COLORS = {'Control': '#1565c0', 'CaCl2': '#d62728', 'MgCl2': '#2ca02c', 'NaCl': '#1565c0'}
    base.STATE_ORDER = ('Control', 'CaCl2', 'MgCl2')
    pool, stats = base.read_pool(input_file)
    for states in pool.values():
        if 'NaCl' in states:
            if 'Control' in states:
                raise ValueError('Both NaCl and Control exist for the same peptide; do not merge them automatically.')
            states['Control'] = states.pop('NaCl')
    summary, _ = base.summarize_pool(pool)
    keys = sorted(summary, key=lambda k:(k[0], k[1], k[2], k[3]))
    output_dir.mkdir(parents=True, exist_ok=True)
    page_count = math.ceil(len(keys)/50)
    pages = []
    for number in range(1, page_count+1):
        offset = (number-1)*50
        filename = f'{input_file.stem}_uptake_Da_A4_{dpi}dpi_p{number:02d}.png'
        path = output_dir/filename
        base.draw_page(path, keys[offset:offset+50], summary, number, page_count, offset+1,
                       'AAV8 Control CaCl2 MgCl2', dpi)
        pages.append(path)
        print(f'Page {number}/{page_count}: {len(keys[offset:offset+50])} peptides', flush=True)
    # The audit stays in the local staging folder; deliver only the PNG pages.
    audit = dict(input_file=str(input_file), sha256=hashlib.sha256(input_file.read_bytes()).hexdigest(),
                 peptides=len(keys), pages=page_count, dpi=dpi, grid=[5,10], paper='A4 portrait',
                 raw_unit='#D', output_unit='Da', conversion_factor=base.MASS_DELTA_DA,
                 normalization='none', state_alias={'NaCl':'Control'},
                 colors={k:base.STATE_COLORS[k] for k in base.STATE_ORDER},
                 entries=[dict(number=i+1, protein=k[0], start=k[1], end=k[2], sequence=k[3],
                               page=i//50+1, row=(i%50)//5+1, column=i%5+1)
                          for i,k in enumerate(keys)], **stats)
    (output_dir/'local_validation.json').write_text(json.dumps(audit,indent=2),encoding='utf-8')
    return pages


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input_file',type=Path)
    parser.add_argument('output_dir',type=Path)
    parser.add_argument('--dpi',type=int,default=100)
    args = parser.parse_args()
    run_pages(args.input_file,args.output_dir,args.dpi)
