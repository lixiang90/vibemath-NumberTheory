"""Prepare one local Lean input from two pinned upstream index modules and our corollary.

Run from a mathlib v4.33.1 project with an openai/math clone as the argument.
The generated file is .period-join/JointCheck.lean in the working directory.
The generated input is for v4.33.1. No upstream files are modified.
"""
import argparse
from hashlib import sha1
from pathlib import Path
from subprocess import check_output

HERE = Path(__file__).resolve().parent
PIN = '0a7d702ba75db81ba09de7600adeefcd637588c1'
PREFIX = 'lean/OAI/NumberTheory/Transcendence/MixedTate/Dirichlet'
BLOBS = {'Index': '82f12911d7021c61705234b20ecb1a32b06bc5e5',
         'TrivialIndex': '4b312e96bb64c8604c24df3e5e6f7001f8527c68'}


def prepare(repo):
    imports = []
    bodies = []
    for name, digest in BLOBS.items():
        path = f'{PREFIX}/{name}.lean'
        raw = check_output(['git', '-C', str(repo), 'show', f'{PIN}:{path}'])
        if sha1(f'blob {len(raw)}\0'.encode() + raw).hexdigest() != digest:
            raise ValueError(f'Unexpected upstream Git blob for {path}')
        src = raw.decode('utf8')
        if name == 'Index':
            if src.count('ite_eq_left he,') != 1:
                raise ValueError('Expected the v4.34 conditional rewrite once')
            src = src.replace('ite_eq_left he,', 'if_pos he,')
        for line in src.splitlines():
            imp = line.removeprefix('public ')
            if imp.startswith('import Mathlib.') and imp not in imports:
                imports.append(imp)
        # Drop only module declarations/imports and public section modifiers.
        start = src.index('@[expose] public noncomputable section')
        bodies.append(src[start:].replace('@[expose] public ', '', 1) + '\nend\n')
    local = (HERE / 'PeriodJoin.lean').read_text(encoding='utf8')
    for line in local.splitlines():
        if line.startswith('import Mathlib.'):
            imports.append(line)
    local = local[local.index('/-!'):]
    header = f'/- Local check. openai/math {PIN}, Apache-2.0. See {PREFIX}. -/'
    out = Path.cwd() / '.period-join' / 'JointCheck.lean'
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text('\n'.join([header, *imports, *bodies, local]), encoding='utf8')
    print(out)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('repo', type=Path)
    prepare(parser.parse_args().repo)
