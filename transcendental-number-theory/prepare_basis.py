"""From a Lean 4.33.1 project root, pass the local openai/math repository as argument."""
from pathlib import Path
import argparse
from prepare_lean import prepare


def build(repo):
    root = Path(__file__).resolve().parent
    prepare(repo)
    content = (Path.cwd() / '.period-join/JointCheck.lean').read_text(encoding='utf8')
    extra = (root / 'GammaBasis.lean').read_text(encoding='utf8')
    imports, local = extra.split('/-!', 1)
    header = '\n'.join(line for line in imports.splitlines() if line.startswith('import Mathlib.'))
    dst = Path.cwd() / '.period-join/FourRows.lean'
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text(header + '\n' + content + '\n/-!' + local, encoding='utf8')
    print(dst)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('repo', type=Path)
    build(parser.parse_args().repo)
