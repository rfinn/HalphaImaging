#!/usr/bin/env python
"""
Find out how many rounds of flattening each INT coadd had.

Older versions of getzp.py reset ZPNFLAT when they were rerun, so the headers of the renamed
VF-*-INT-*.fits coadds can't be trusted. The flattened images were copied from the
processed directories by INT_gathercoadds_2026remake.py, and rerunning getzp changes only
the header. This script finds the file with the same pixels in the processed
directories, and counts the rounds from its name:

  pointing022_r.coadd.fits     not flattened
  fpointing022_r.coadd.fits    1 round  (also fs... = spline, fp... = polynomial)
  ffpointing022_r.coadd.fits   2 rounds

It writes a csv table and changes nothing, unless you add --apply, which saves the record in
the headers of the coadds that have a match (FLATN, FLATHST='recovered', FLATMn, FLATFn).

USAGE, from anywhere on draco:

python ~/github/HalphaImaging/python3/INT_recover_flattening.py --coadds /data-pool/Halpha/coadds-v20260330 --processed /data-pool/Halpha/processed
"""
import argparse
import csv
import glob
import os
import re
import time
from collections import Counter

import numpy as np
from astropy.io import fits

RUNDIRS = ['2019febINT-all', '2019nelvy-all', '2022MayINT-allfiles-v2']
NAME = re.compile(r'^((?:fs|fp|f)*)(pointing|lmpointing|target_)')
METHOD = {'f': 'unknown', 'fs': 'spline', 'fp': 'poly'}


def flat_rounds(filename):
    """list of flattening methods, one per round, from the file name; None if not recognized"""
    m = NAME.match(os.path.basename(filename))
    if m is None:
        return None
    # the last flattening step is written first in the name
    return [METHOD[t] for t in re.findall('fs|fp|f', m.group(1))][::-1]


def key(header):
    """coadds of the same field and filter share these"""
    return (header['NAXIS1'], header['NAXIS2'], round(header['CRVAL1'], 5),
            round(header['CRVAL2'], 5), str(header.get('FILTER')).strip())


def sample(filename, nside=60):
    """pixels on a coarse grid, read without loading the whole image"""
    with fits.open(filename, memmap=True) as hdu:
        ny, nx = hdu[0].shape
        iy = np.linspace(0.02*ny, 0.98*ny, nside).astype(int)
        ix = np.linspace(0.02*nx, 0.98*nx, nside).astype(int)
        return np.array([hdu[0].section[y, :][ix] for y in iy], dtype='f4')


def same_pixels(a, b):
    good = np.isfinite(a) & np.isfinite(b) & ((a != 0) | (b != 0))
    return good.sum() > 100 and np.allclose(a[good], b[good], rtol=1e-6, atol=0)


def correction_range(flat, raw):
    """range of flattened/original over the image"""
    good = np.isfinite(flat) & np.isfinite(raw) & (raw != 0) & (flat != 0)
    if good.sum() < 100:
        return '', ''
    lo, hi = np.percentile(flat[good]/raw[good], [1, 99])
    return f'{lo:.3f}', f'{hi:.3f}'


def apply_record(coadd, rounds, source):
    with fits.open(coadd, mode='update', memmap=True) as hdu:
        h = hdu[0].header
        h['FLATN'] = (len(rounds), 'flattening rounds recorded for these pixels')
        h['FLATHST'] = ('recovered', 'is the flattening record complete?')
        for n, method in enumerate(rounds, 1):
            h[f'FLATM{n}'] = (method, f'flattening round {n}: method')
        h['FLATSRC'] = os.path.basename(source)
        for k in ['ZPNFLAT', 'ZPFLAT', 'ZPFSPL', 'ZPFORD', 'ZPFMETH']:
            h.remove(k, ignore_missing=True)
        h.add_history(f"INT_recover_flattening {time.strftime('%Y-%m-%d')}: {len(rounds)} round(s)")


def main():
    p = argparse.ArgumentParser(description='Recover the flattening record of INT coadds')
    p.add_argument('--coadds', required=True, help='directory with the VF-*-INT-*.fits coadds')
    p.add_argument('--processed', required=True, help='directory with the INT run directories')
    p.add_argument('--out', default='INT_flattening_record.csv', help='output table')
    p.add_argument('--apply', action='store_true', help='save the record in the coadd headers')
    args = p.parse_args()

    # index the processed files by field and filter
    index = {}
    for rundir in RUNDIRS:
        for f in glob.glob(os.path.join(args.processed, rundir, '*', '*coadd.fits')):
            if flat_rounds(f) is None:
                continue
            try:
                index.setdefault(key(fits.getheader(f)), []).append(f)
            except (OSError, KeyError) as e:
                print(f'skipping {f}: {e}')
    print(f'found {sum(map(len, index.values()))} processed coadds')

    coadds = [f for f in sorted(glob.glob(os.path.join(args.coadds, 'VF-*-INT-*.fits')))
              if re.search(r'-(r|Halpha|Ha6657)\.fits$', f)]
    rows = []
    for coadd in coadds:
        header = fits.getheader(coadd)
        pix = sample(coadd)
        row = {'coadd': os.path.basename(coadd), 'filter': header.get('FILTER'), 'status': 'unknown',
               'rounds': '', 'methods': '', 'flat_min': '', 'flat_max': '',
               'other_files': '', 'source_date': '', 'source': ''}
        files = index.get(key(header), [])
        samples = {f: sample(f) for f in files}
        match = [f for f in files if same_pixels(pix, samples[f])]
        counts = {len(flat_rounds(f)) for f in match}
        if len(counts) == 1:
            source = match[0]
            rounds = flat_rounds(source)
            row.update(status='matched', rounds=len(rounds), methods=' '.join(rounds), source=source,
                       source_date=time.strftime('%Y-%m-%d', time.localtime(os.path.getmtime(source))))
            raw = [f for f in files if not flat_rounds(f) and os.path.dirname(f) == os.path.dirname(source)]
            if rounds and raw:
                row['flat_min'], row['flat_max'] = correction_range(pix, samples[raw[0]])
        elif len(counts) > 1:
            row['status'] = 'ambiguous'
        row['other_files'] = ' '.join(sorted(os.path.basename(f) for f in files if f not in match))
        rows.append(row)
        print(row['coadd'], row['status'], row['rounds'])
        if args.apply and row['status'] == 'matched':
            # never replace a record that getzp wrote itself
            if header.get('FLATN', 0) > 0 or header.get('FLATHST') == 'complete':
                print('   already has a record; header not changed')
            else:
                apply_record(coadd, rounds, source)

    if not rows:
        print('no INT coadds found in', args.coadds)
        return
    with open(args.out, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f'\nwrote {args.out}')
    for (filt, status, n), c in sorted(Counter((r['filter'], r['status'], str(r['rounds'])) for r in rows).items()):
        print(f'{filt:8s} {status:10s} rounds={n or "?"}: {c}')
    if not args.apply:
        print('No headers were changed. Add --apply to save the matched records.')


if __name__ == '__main__':
    main()
