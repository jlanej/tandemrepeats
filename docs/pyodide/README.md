# Pyodide 314.0.8

Python built for the browser, with which the page runs `tandem.py` on a sequence a visitor pastes. The page fetches these files from here, and only when a visitor asks for that; it fetches nothing from any other site.

The five files are those of the archive `pyodide-core-314.0.8.tar.bz2` of [the release](https://github.com/pyodide/pyodide/releases/tag/314.0.8), unchanged. The archive is 6,759,200 bytes with the SHA-256 `ff3e5f9d9bc8e98ff30b99515535fc24d375994f47a978c61975d653e162ca37`. It also holds what a command line needs; none of that is here.

| file | bytes | SHA-256 |
| --- | ---: | --- |
| `pyodide.mjs` | 17,758 | `1bb8cc14f9405aaa7cd4e00c12edd0a8539de9cc026618d6ee5a9663f367dc70` |
| `pyodide.asm.mjs` | 1,250,259 | `22514b8be6980e28a02c8b1d6387ce8dfe666fc4edf8d547cff5dce29ff4d972` |
| `pyodide.asm.wasm` | 9,597,892 | `e14d49ceca9b4a0e274ea918f3a898de2d3880b6e5573a6cfe1a2267ecc70329` |
| `python_stdlib.zip` | 2,545,550 | `2bd3394a145bfbbe5bbc9d9d6ab9136abbb986c6fef6c142b3a2962227aa5c28` |
| `pyodide-lock.json` | 119,077 | `5dc2fc119108bc148c7457dc86e7675b5c87e1cafd420b9c34c1eaef7b36c010` |

`python3 scripts/map/pyodide_files.py docs` fetches the archive, checks it against these numbers and writes the files again.

## Licences

Pyodide is distributed under the Mozilla Public License 2.0: the `package.json` of the archive names it (`"license": "MPL-2.0"`). The archive holds no text of a licence. `LICENSE` here is the file `LICENSE` of Pyodide's repository at the tag `314.0.8`, unchanged: 16,725 bytes with the SHA-256 `1f256ecad192880510e84ad60474eab7589218784b9a50bc7ceee34c2b91f1d5`. The source these files were built from is <https://github.com/pyodide/pyodide>, at that tag.

The interpreter and the standard library inside them are those of CPython 3.14.2 (the list of packages says which), which the Python Software Foundation distributes under its own licence. `LICENSE-PYTHON` here is the file `LICENSE` of CPython's repository at the tag `v3.14.2`, unchanged: 13,804 bytes with the SHA-256 `b0e25a78cffb43f4d92de8b61ccfa1f1f98ecbc22330b54b5251e7b6ba010231`. Its source is <https://github.com/python/cpython>, at that tag.
