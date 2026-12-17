#!/usr/bin/env python3
"""Copy thread labels into the generated table in THREADS.md."""
import argparse
import html
from pathlib import Path
import re
import tempfile
import time
from urllib.parse import quote, unquote

START = '<!-- thread-index:start -->'
END = '<!-- thread-index:end -->'
FIELDS = {
    'Scientific stage': {'Exploratory', 'Evaluating', 'Consolidating', 'Publication', 'Unassessed'},
    'Implementation stage': {'Prototype', 'Structured', 'Reproducible', 'Maintained', 'Unassessed'},
    'Work status': {'Active', 'Parked', 'Closed', 'Unassessed'},
}
COLORS = {
    'Exploratory': ('#fef3c7', '#713f12'), 'Evaluating': ('#dbeafe', '#1e3a8a'),
    'Consolidating': ('#ede9fe', '#4c1d95'), 'Publication': ('#dcfce7', '#14532d'),
    'Prototype': ('#ffedd5', '#7c2d12'), 'Structured': ('#dbeafe', '#1e3a8a'),
    'Reproducible': ('#ede9fe', '#4c1d95'), 'Maintained': ('#dcfce7', '#14532d'),
    'Active': ('#dcfce7', '#14532d'), 'Parked': ('#fef3c7', '#713f12'),
    'Closed': ('#e5e7eb', '#1f2937'), 'Unassessed': ('#f3f4f6', '#374151'),
}


def read_thread(path):
    # Ignore examples in fenced code blocks.
    content = re.sub(r'(?ms)^```.*?^```[^\n]*$', '', path.read_text(encoding='utf-8'))
    titles = re.findall(r'^# (.+)$', content, re.M)
    if len(titles) != 1:
        raise ValueError(f'{path.name}: expected one # title')
    labels = []
    for field, allowed in FIELDS.items():
        values = re.findall(r'^\*\*' + re.escape(field) + r':\*\*[ \t]*(.*)$', content, re.M)
        if len(values) != 1 or values[0].strip() not in allowed:
            raise ValueError(f'{path.name}: choose one valid {field}: {", ".join(sorted(allowed))}')
        labels.append(values[0].strip())
    return titles[0].strip(), labels


def sync(root, check=False):
    index = root / 'THREADS.md'
    original = index.read_text(encoding='utf-8')
    if original.count(START) != 1 or original.count(END) != 1:
        raise ValueError('THREADS.md must have one pair of thread-index markers')
    before, rest = original.split(START, 1)
    table, after = rest.split(END, 1)
    paths = {p.name: p for p in (root / 'threads').glob('*.md')
             if p.name not in {'README.md', 'TEMPLATE.md'} and not p.name.startswith('.') and not p.is_symlink()}
    links = re.findall(r'\]\(threads/([^\)]+)\)', table) or re.findall(r'href="threads/([^"]+)"', table)
    order = [unquote(html.unescape(p)) for p in links]
    order = list(dict.fromkeys(name for name in order if name in paths))
    order += sorted(set(paths) - set(order))
    rows = ['<table>', '<thead><tr><th>Thread</th><th>Scientific stage</th><th>Implementation stage</th><th>Work status</th></tr></thead>', '<tbody>']
    for filename in order:
        title, labels = read_thread(paths[filename])
        rows.append(f'<tr><td><a href="threads/{quote(filename, safe="")}">{html.escape(title)}</a></td>')
        for label in labels:
            background, foreground = COLORS[label]
            rows.append(f'<td bgcolor="{background}" style="background-color: {background}; color: {foreground}; padding: 8px 12px;">{label}</td>')
        rows.append('</tr>')
    rows.extend(['</tbody>', '</table>'])
    updated = before + START + '\n\n' + '\n'.join(rows) + '\n\n' + END + after
    if updated == original:
        return False
    if not check:
        # Validate all threads before replacing anything; retain prose outside the markers.
        if index.read_text(encoding='utf-8') != original:
            raise ValueError('THREADS.md changed during synchronization; retry')
        temporary = None
        try:
            with tempfile.NamedTemporaryFile(mode='w', encoding='utf-8', dir=root,
                                             prefix='.thread-index-', delete=False) as handle:
                temporary = Path(handle.name)
                handle.write(updated)
            temporary.chmod(index.stat().st_mode & 0o777)
            temporary.replace(index)
        finally:
            if temporary is not None and temporary.exists():
                temporary.unlink()
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[1])
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--watch', action='store_true', help='Sync on saved changes until Ctrl+C')
    mode.add_argument('--check', action='store_true', help='Exit with code 1 if the table needs updating')
    args = parser.parse_args()
    previous_error = None
    if args.watch:
        print('Watching thread files; press Ctrl+C to stop.', flush=True)
    try:
        while True:
            try:
                changed = sync(args.root.resolve(), check=args.check)
                if args.check:
                    print('Index needs updating.' if changed else 'Index is synchronized.')
                    return int(changed)
                if changed or not args.watch:
                    print('Updated THREADS.md.' if changed else 'Index is synchronized.', flush=True)
                if previous_error:
                    print('Thread fields are valid again.', flush=True)
                previous_error = None
            except (OSError, ValueError) as exc:
                if str(exc) != previous_error:
                    print(f'Index left unchanged: {exc}', flush=True)
                previous_error = str(exc)
                if not args.watch:
                    return 2
            if not args.watch:
                return 0
            time.sleep(1)
    except KeyboardInterrupt:
        print('\nStopped watching.')
        return 0


if __name__ == '__main__':
    raise SystemExit(main())
