#!/usr/bin/env python3
"""Put the files of Pyodide that the page needs into the site, from Pyodide's own release.

  python3 scripts/map/pyodide_files.py docs                       # fetches the archive (6.8 MB) and two licences (31 kB)
  python3 scripts/map/pyodide_files.py docs --archive FILE        # the archive, fetched already
  python3 scripts/map/pyodide_files.py docs --unpacked FOLDER     # the archive, unpacked already (tar -xjf FILE -C FOLDER)
  ... --licence FILE --python-licence FILE                        # with either: the licences, fetched already

The page runs tandem.py itself when a visitor pastes a sequence: by Pyodide,
which is Python built for the browser. Its files are kept in SITE/pyodide/, so
that the page loads nothing from another site, and they are in the repository
as the release has them. This script is how they got there, and how to check
that: run it again and the files do not change.

One archive is all it takes: the core of one release. Its length and its
SHA-256 are written here, and so is the SHA-256 of each of the five files a
browser fetches: the loader, the interpreter in two parts, the standard
library and the list of packages. Whichever way the archive comes, a file
that is not the one written here is not put into the site. The archive also
holds what a command line needs, which is left where it is.

The archive holds no text of a licence. Pyodide's package.json, in the
archive, names the Mozilla Public License 2.0, and the text of it is the file
LICENSE of Pyodide's repository at the tag of the release. The Python inside
Pyodide is CPython, whose own licence is the file LICENSE of its repository at
the tag of the version the archive's list of packages names. Both are put
beside the other files, each checked against a SHA-256 written here like them,
and the note this script writes there says where everything comes from.

Needs only the standard library. Nothing from the archive is run.
"""
import argparse
import hashlib
import io
import json
import os
import sys
import tarfile
import urllib.request

VERSION = '314.0.8'
ARCHIVE = f'https://github.com/pyodide/pyodide/releases/download/{VERSION}/pyodide-core-{VERSION}.tar.bz2'
BYTES = 6_759_200
SHA256 = 'ff3e5f9d9bc8e98ff30b99515535fc24d375994f47a978c61975d653e162ca37'       # the digest the release gives for the archive
NEEDED = {                                                                        # what a browser fetches, each as the archive has it
    'pyodide.mjs': '1bb8cc14f9405aaa7cd4e00c12edd0a8539de9cc026618d6ee5a9663f367dc70',
    'pyodide.asm.mjs': '22514b8be6980e28a02c8b1d6387ce8dfe666fc4edf8d547cff5dce29ff4d972',
    'pyodide.asm.wasm': 'e14d49ceca9b4a0e274ea918f3a898de2d3880b6e5573a6cfe1a2267ecc70329',
    'python_stdlib.zip': '2bd3394a145bfbbe5bbc9d9d6ab9136abbb986c6fef6c142b3a2962227aa5c28',
    'pyodide-lock.json': '5dc2fc119108bc148c7457dc86e7675b5c87e1cafd420b9c34c1eaef7b36c010',
}
LICENCE = 'MPL-2.0'      # what package.json in the archive must name, for the note to say it
PYTHON = '3.14.2'        # the Python the archive's list of packages must name, for the second licence to be the right one
# the two licences: the name each gets beside the files, where it comes from, its length and its SHA-256
LICENCES = {
    'LICENSE': (f'https://raw.githubusercontent.com/pyodide/pyodide/{VERSION}/LICENSE', 16_725,
                '1f256ecad192880510e84ad60474eab7589218784b9a50bc7ceee34c2b91f1d5'),            # Pyodide's own, at the release's tag
    'LICENSE-PYTHON': (f'https://raw.githubusercontent.com/python/cpython/v{PYTHON}/LICENSE', 13_804,
                       'b0e25a78cffb43f4d92de8b61ccfa1f1f98ecbc22330b54b5251e7b6ba010231'),     # CPython's, at the tag of that version
}


def from_archive(data):
    """The needed files and package.json out of the archive's bytes: plain files only, by name, nothing unpacked to disk."""
    digest = hashlib.sha256(data).hexdigest()
    print(f'{os.path.basename(ARCHIVE)}: {len(data):,} bytes, SHA-256 {digest}', file=sys.stderr)
    if len(data) != BYTES or digest != SHA256:
        raise SystemExit(f'the archive should be {BYTES:,} bytes with the SHA-256 {SHA256}: nothing was written')
    found = {}
    with tarfile.open(fileobj=io.BytesIO(data), mode='r:bz2') as archive:
        for member in archive:
            name = os.path.basename(member.name)
            if member.isfile() and (name in NEEDED or name == 'package.json'):
                found[name] = archive.extractfile(member).read()
    return found


def from_folder(folder):
    """The same out of a folder that tar unpacked the archive into."""
    inner = os.path.join(folder, 'pyodide') if os.path.isdir(os.path.join(folder, 'pyodide')) else folder
    found = {}
    for name in list(NEEDED) + ['package.json']:
        path = os.path.join(inner, name)
        if os.path.isfile(path) and not os.path.islink(path):
            with open(path, 'rb') as handle:
                found[name] = handle.read()
    return found


def fetch(url):
    request = urllib.request.Request(url, headers={'user-agent': 'tandem-check'})
    with urllib.request.urlopen(request, timeout=120) as answer:
        return answer.read()


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('site', help='the folder of the site: the files go to SITE/pyodide/')
    ap.add_argument('--archive', help='the archive, if it was fetched already')
    ap.add_argument('--unpacked', help='the folder the archive was unpacked into, if it was')
    ap.add_argument('--licence', help="the text of Pyodide's licence, if it was fetched already")
    ap.add_argument('--python-licence', help="the text of Python's licence, if it was fetched already")
    args = ap.parse_args()

    if args.unpacked:
        found = from_folder(args.unpacked)
    elif args.archive:
        with open(args.archive, 'rb') as handle:
            found = from_archive(handle.read())
    else:
        found = from_archive(fetch(ARCHIVE))

    wrong = [name for name, digest in NEEDED.items() if name not in found or hashlib.sha256(found[name]).hexdigest() != digest]
    if wrong:
        raise SystemExit(f'not the files of Pyodide {VERSION}: {", ".join(wrong)} missing or changed. Nothing was written')
    said = json.loads(found.get('package.json', b'{}')).get('license')
    if said != LICENCE:
        raise SystemExit(f'package.json names the licence {said!r}, not {LICENCE}: nothing was written')
    inside = json.loads(found['pyodide-lock.json']).get('info', {}).get('python')
    if inside != PYTHON:
        raise SystemExit(f'the list of packages names Python {inside!r}, not {PYTHON}: nothing was written')

    out = os.path.join(args.site, 'pyodide')
    texts = {}
    for name, given in (('LICENSE', args.licence), ('LICENSE-PYTHON', args.python_licence)):
        address, length, digest = LICENCES[name]
        kept = os.path.join(out, name)
        if given or os.path.exists(kept):                  # given, or there from an earlier run; fetched only when the archive is
            with open(given or kept, 'rb') as handle:
                text = handle.read()
        elif not (args.archive or args.unpacked):
            text = fetch(address)
        else:
            continue
        if len(text) != length or hashlib.sha256(text).hexdigest() != digest:
            raise SystemExit(f'{name} should be {length:,} bytes with the SHA-256 {digest}: nothing was written')
        texts[name] = text

    os.makedirs(out, exist_ok=True)
    for name in NEEDED:
        with open(os.path.join(out, name), 'wb') as handle:
            handle.write(found[name])
        print(f'{name}\t{len(found[name]):,} bytes\t{NEEDED[name]}')
    for name, text in texts.items():
        with open(os.path.join(out, name), 'wb') as handle:
            handle.write(text)
        print(f'{name}\t{len(text):,} bytes\t{LICENCES[name][2]}')

    def where(name, what):
        """One sentence on a licence's text: the file beside this note, or where it is to be read."""
        address, length, digest = LICENCES[name]
        return (f'`{name}` here is {what}, unchanged: {length:,} bytes with the SHA-256 `{digest}`. ' if name in texts
                else f'Its text is not here; it is {what} (<{address}>). ')

    with open(os.path.join(out, 'README.md'), 'w') as handle:
        handle.write(f'# Pyodide {VERSION}\n\n'
                     'Python built for the browser, with which the page runs `tandem.py` on a sequence a visitor pastes. '
                     'The page fetches these files from here, and only when a visitor asks for that; it fetches nothing from any other site.\n\n'
                     f'The five files are those of the archive `{os.path.basename(ARCHIVE)}` of [the release]'
                     f'(https://github.com/pyodide/pyodide/releases/tag/{VERSION}), unchanged. The archive is {BYTES:,} bytes with the SHA-256 `{SHA256}`. '
                     'It also holds what a command line needs; none of that is here.\n\n'
                     '| file | bytes | SHA-256 |\n| --- | ---: | --- |\n'
                     + ''.join(f'| `{name}` | {len(found[name]):,} | `{digest}` |\n' for name, digest in NEEDED.items())
                     + '\n`python3 scripts/map/pyodide_files.py docs` fetches the archive, checks it against these numbers and writes the files again.\n\n'
                     '## Licences\n\n'
                     'Pyodide is distributed under the Mozilla Public License 2.0: the `package.json` of the archive names it (`"license": "MPL-2.0"`). '
                     'The archive holds no text of a licence. '
                     + where('LICENSE', f'the file `LICENSE` of Pyodide\'s repository at the tag `{VERSION}`')
                     + f'The source these files were built from is <https://github.com/pyodide/pyodide>, at that tag.\n\n'
                     f'The interpreter and the standard library inside them are those of CPython {PYTHON} (the list of packages says which), '
                     'which the Python Software Foundation distributes under its own licence. '
                     + where('LICENSE-PYTHON', f'the file `LICENSE` of CPython\'s repository at the tag `v{PYTHON}`')
                     + 'Its source is <https://github.com/python/cpython>, at that tag.\n')
    print(f'{len(NEEDED)} files, {sum(len(found[name]) for name in NEEDED) / 1e6:.2f} MB, in {out}', file=sys.stderr)


if __name__ == '__main__':
    main()
