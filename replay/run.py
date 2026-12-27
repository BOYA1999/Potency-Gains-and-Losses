"""Reproduce the fluorine scan analyses and compare them with the reference tables."""
import argparse
import hashlib
import sys
from pathlib import Path

import pandas as pd
import check
import expand
import extra_score
import verify
import source_checks

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=check.ROOT / 'recalculated',
                        help='Directory for recalculated tables (default: recalculated)')
    parser.add_argument('--exact', action='store_true', help='Require identical CSV files byte for byte')
    args = parser.parse_args()
    if not __debug__:
        parser.error("Do not use -O or PYTHONOPTIMIZE. They disable internal checks.")
    dest = args.out.resolve()
    if dest in {check.ROOT,check.R,check.OUT}:
        parser.error("Choose a separate output directory.")
    manifest = check.csv(check.R / 'inputs_manifest.csv')
    assert len(manifest)==14
    for record in manifest.itertuples(index=False):
        path = check.R / record.file
        if hashlib.sha256(path.read_bytes()).hexdigest() != record.sha256:
            raise ValueError(f"Input checksum mismatch for {record.file}.")
    print('All input checksums passed.')
    dest.mkdir(parents=True,exist_ok=True)
    expected = check.OUT
    check.OUT = verify.OUT = dest
    try:
        check.main()
        expand.analyze()
        extra_score.run()
        verify.main()
        source_checks.run()
    finally:
        check.OUT = verify.OUT = expected
    files = sorted(expected.glob('*.csv'))
    assert len(files)==19
    same = 0
    for ref in files:
        actual = dest / ref.name
        if actual.read_bytes() == ref.read_bytes():
            same += 1
        else:
            if args.exact:
                raise ValueError(f"Byte mismatch for {ref.name}.")
            pd.testing.assert_frame_equal(check.csv(actual),check.csv(ref),
                                          check_exact=False,rtol=1e-7,atol=1e-8,
                                          obj=ref.name)
    print(f"Validated {len(files)} result tables. {same} matched byte for byte.")

if __name__ == '__main__':
    main()
