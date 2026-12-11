#!/usr/bin/env python3
"""Create a MetaHopper site configuration using the installation guide's paths."""

# Allow direct execution from any working directory.
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1]))
import argparse
import json
import os
from pathlib import Path
import sys


ENVIRONMENTS = {
    'tiara': 'mh-tiara',
    'phyloFlash.pl': 'mh-phyloflash',
    'unicycler': 'unicycler_env',
    'checkm': 'checkm_env',
    'bakta': 'bakta_env',
}


def absolute_path(value):
    return Path(os.path.expandvars(str(value))).expanduser().resolve()


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--db-root', default=os.environ.get('MH_DB_ROOT') or
                        str(Path.home() / 'databases/metahopper'),
                        help='Database root (default: MH_DB_ROOT or ~/databases/metahopper).')
    parser.add_argument('--nr', default=os.environ.get('MH_NR') or None,
                        help='Taxonomy-enabled NR .dmnd file (overrides MH_NR).')
    parser.add_argument('--taxdump', default=os.environ.get('MH_TAXDUMP') or None,
                        help='Taxonomy directory (overrides MH_TAXDUMP).')
    parser.add_argument('--phyloflash-db', default=os.environ.get('MH_PHYLOFLASH') or None,
                        help='Prepared phyloFlash database directory (overrides MH_PHYLOFLASH).')
    parser.add_argument('--bakta-db', default=os.environ.get('MH_BAKTA') or None,
                        help='Bakta database directory (overrides MH_BAKTA).')
    parser.add_argument('--output', default=str(Path.home() / '.config/metahopper/config.json'),
                        help='New configuration file (default: ~/.config/metahopper/config.json).')
    return parser.parse_args(argv)


def build_config(args):
    root = absolute_path(args.db_root)
    paths = {
        'diamond_db': absolute_path(args.nr or root / 'nr/nr.dmnd'),
        'taxdump': absolute_path(args.taxdump or root / 'taxdump'),
        'phyloflash_db': absolute_path(args.phyloflash_db or root / 'phyloflash/144'),
        'bakta_db': absolute_path(args.bakta_db or root / 'bakta/db'),
    }
    files = [
        ('NR DIAMOND database', paths['diamond_db']),
        ('Taxonomy nodes', paths['taxdump'] / 'nodes.dmp'),
        ('Taxonomy names', paths['taxdump'] / 'names.dmp'),
    ]
    missing = [f'{label}: {path} (missing or empty file)'
               for label, path in files if not path.is_file() or path.stat().st_size == 0]
    for key in ('phyloflash_db', 'bakta_db'):
        path = paths[key]
        if not path.is_dir() or not any(path.iterdir()):
            missing.append(f'{key}: {path} (missing or empty directory)')
    if missing:
        raise ValueError('Database setup is incomplete:\n  ' + '\n  '.join(missing) +
                         '\nComplete installation steps 3–6, or select existing database paths '
                         'with the MH_* variables or the options shown by --help.')
    return {
        **{key: str(path) for key, path in paths.items()},
        'diamond_args': ['--evalue', '1e-5', '--max-target-seqs', '25'],
        'bakta_args': ['--skip-plot'],
        'tools': {
            tool: ['conda', 'run', '--no-capture-output', '-n', env, tool]
            for tool, env in ENVIRONMENTS.items()
        },
    }


def main(argv=None):
    args = parse_args(argv)
    output = absolute_path(args.output)
    try:
        if output.exists() or output.is_symlink():
            raise FileExistsError(f'Configuration already exists: {output}\n'
                                  'Your existing file was preserved. Use it with -c, '
                                  'or choose a different filename with --output.')
        config = build_config(args)
        output.parent.mkdir(parents=True, exist_ok=True)
        with output.open('x') as handle:
            json.dump(config, handle, indent=2)
            handle.write('\n')
    except (OSError, ValueError) as error:
        print(f'Error: {error}', file=sys.stderr)
        return 1
    print(f'Created configuration: {output}')
    print('Database paths and tool launchers are saved. Continue with the installation checks.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
