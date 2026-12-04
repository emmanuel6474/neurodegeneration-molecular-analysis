"""Reconstruct the association, catalytic and convergence analyses."""
import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import zipfile

ROOT = Path(__file__).resolve().parent


def prepare_data(directory=None):
    directory = Path(directory).resolve() if directory else ROOT / 'data' / 'imex'
    expected = dict((name, digest) for digest, name in
                    (line.split() for line in (ROOT / 'data' / 'SHA256SUMS').read_text().splitlines()))
    if directory == ROOT / 'data' / 'imex':
        directory.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(ROOT / 'data' / 'imex.zip') as archive:
            for name in expected:
                if not (directory / name).exists():
                    archive.extract(name, directory)
    for name, digest in expected.items():
        with (directory / name).open('rb') as handle:
            actual = hashlib.file_digest(handle, 'sha256').hexdigest()
        if actual != digest:
            raise ValueError(f'SHA-256 mismatch: {directory / name}')
    return directory


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, help='Directory containing the three IMEx feature tables')
    parser.add_argument('--output', type=Path, default=ROOT / 'results')
    parser.add_argument('--stage', choices=['all', 'association', 'catalytic', 'network', 'configurations', 'convergence', 'evidence'], default='all')
    args = parser.parse_args()
    env = dict(os.environ, MAKISE_RESULTS=str(args.output.resolve()), PYTHONHASHSEED='0')

    def run(module, *arguments):
        subprocess.run([sys.executable, '-m', 'analysis.' + module, *map(str, arguments)], cwd=ROOT, env=env, check=True)

    stage = args.stage
    if stage in ('all', 'catalytic'):
        run('association.catalytic')
    if stage in ('all', 'association', 'evidence'):
        data = prepare_data(args.data)
    if stage in ('all', 'association'):
        run('association.imex', data, '--depths', 3, 4, 5, '--seconds', 3)
        run('association.propagate', '--depths', 3, 4, 5)
        run('association.propagate', '--canonical', '--depths', 3, 4, 5)
    if stage in ('all', 'network'):
        for mode in ('isoform', 'canonical'):
            run('network.screen', mode)
            run('network.selectivity', mode)
    if stage in ('all', 'configurations'):
        for module in ('global_scan', 'cycles', 'convergence', 'sensitivity'):
            run('configurations.' + module)
    if stage in ('all', 'convergence'):
        run('convergence.scan')
        run('convergence.pathways')
    if stage in ('all', 'evidence'):
        run('network.evidence', data)
        run('evidence', data)


if __name__ == '__main__':
    main()
