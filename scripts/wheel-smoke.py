"""Smoke test of an installed alignwave wheel (release.yml, `wheels` job).

Usage: python scripts/wheel-smoke.py GIT_HASH

Aligns tests/data/prot1.fasta and prot2.fasta (global, defaults), writes a
bundle and checks what a wheel built from the sdist would get wrong: the
manifest's git_hash must be GIT_HASH (not "unknown") and viewer.html must
be the web app, not the "web build missing" stub. Run it from the
repository root, outside the source tree's python/ directory, so the
installed wheel is imported.
"""

import os
import sys
import tempfile

import alignwave


def main() -> None:
    want_hash = sys.argv[1]
    data = os.path.join("tests", "data")
    a = alignwave.read_fasta(os.path.join(data, "prot1.fasta"))[0]
    b = alignwave.read_fasta(os.path.join(data, "prot2.fasta"))[0]
    r = alignwave.align(a, b)
    print(f"alignwave {alignwave.__version__}: prot1 x prot2 global score {r.score}")
    assert r.score == 47.0, r.score
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, "smoke.awb")
        alignwave.write_bundle(r, path)
        bundle = alignwave.read_bundle(path)
        got_hash = bundle.manifest["git_hash"]
        viewer = bundle.read("viewer.html")
    print(f"manifest git_hash {got_hash}, viewer.html {len(viewer)} bytes")
    # Short hashes may differ in length between two gits (core.abbrev).
    ok = got_hash != "unknown" and (got_hash.startswith(want_hash) or want_hash.startswith(got_hash))
    assert ok, f"git_hash {got_hash!r}, expected {want_hash!r}"
    assert b"web build missing" not in viewer, "viewer.html is the stub page"
    assert len(viewer) > 100_000, "viewer.html is too small for the web app"


if __name__ == "__main__":
    main()
