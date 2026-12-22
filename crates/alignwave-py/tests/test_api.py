"""The alignwave Python API end to end.

Fixtures come from tests/data (bibymaths/SequenceAligner files/). The MSA
tests use the first 1000 bases of dna1-dna4, as the CLI tests do: the full
files are up to 66 kb, far too slow for a debug build.
"""

import json
import os
import zipfile
from pathlib import Path

import numpy as np
import pytest

import alignwave as aw

DATA = Path(__file__).resolve().parents[3] / "tests" / "data"


def dna_prefixes(tmp_path, n=1000):
    """dna1-dna4 cut to their first `n` bases, written to `tmp_path`."""
    paths = []
    for k in range(1, 5):
        lines = (DATA / f"dna{k}.fasta").read_text().splitlines()
        seq = "".join(lines[1:])[:n]
        p = tmp_path / f"dna{k}.fasta"
        p.write_text(f"{lines[0]}\n{seq}\n")
        paths.append(p)
    return paths


# ---------------------------------------------------------------- pairwise


def test_nw_wikipedia_scores_zero():
    r = aw.align("GATTACA", "GCATGCU", match=1, mismatch=-1, gap_open=-1, gap_extend=-1)
    assert r.score == 0.0
    assert isinstance(r.score, float)
    assert len(r.aligned_a) == len(r.aligned_b)
    assert r.aligned_a.replace("-", "") == "GATTACA"
    assert r.aligned_b.replace("-", "") == "GCATGCU"
    assert r.mode == "global"


def test_path_is_run_length_ops():
    r = aw.align("GATTACA", "GCATGCU", match=1, mismatch=-1, gap_open=-1, gap_extend=-1)
    assert r.path, r.path
    assert all(op in ("D", "U", "L") and isinstance(k, int) and k > 0 for op, k in r.path)
    # Consecutive runs never repeat the same op.
    assert all(a[0] != b[0] for a, b in zip(r.path, r.path[1:]))
    assert sum(k for _, k in r.path) == len(r.aligned_a)


def test_stats_dict():
    r = aw.align("ACGTACGT", "ACGTACGT")
    s = r.stats
    assert s["length"] == 8
    assert s["identities"] == 8
    assert s["gaps"] == 0
    assert s["identity_pct"] == 100.0


def test_default_gaps_and_modes():
    a, b = "ACGTTTACGATCG", "ACGTACGATCGAA"
    for mode in ("global", "local", "semiglobal", "lcs"):
        r = aw.align(a, b, mode=mode)
        assert r.mode == mode
    assert aw.align(a, b).gaps == (-5.0, -1.0)
    with pytest.raises(ValueError, match="mode"):
        aw.align(a, b, mode="nope")


def test_dp_shape_7x7():
    r = aw.align("GATTACA", "GCATGCU", match=1, mismatch=-1, gap_open=-1, gap_extend=-1)
    h = r.dp()
    assert isinstance(h, np.ndarray)
    assert h.shape == (8, 8)
    assert h.dtype == np.float64
    # Global: H[0][j] = open + (j - 1) * extend; the end cell is the score.
    assert h[0, 0] == 0.0
    assert list(h[0, 1:4]) == [-1.0, -2.0, -3.0]
    assert h[7, 7] == r.score
    for layer in ("E", "F"):
        assert r.dp(layer).shape == (8, 8)
    with pytest.raises(ValueError, match="layer"):
        r.dp("Q")


def test_dp_with_playback_matches_without():
    a, b = "ACGTTTACGATCGGA", "ACGTACGATCGAATT"
    with_pb = aw.align(a, b, playback=True, tile=4)
    without = aw.align(a, b, playback=False, tile=4)
    assert np.array_equal(with_pb.dp(), without.dp())
    assert with_pb.score == without.score


def test_dp_tile_matches_full_matrix():
    a, b = "ACGTTTACGATCGGA", "ACGTACGATCGAATT"
    r = aw.align(a, b, tile=4, playback=True)
    full = r.dp()
    g = r.tile_grid
    assert (g["m"], g["n"], g["tile"]) == (15, 15, 4)
    assert (g["tiles_r"], g["tiles_c"]) == (4, 4)
    t = r.dp_tile(1, 2)
    # Tile (1, 2) covers DP rows 5..8 and columns 9..12.
    assert t.shape == (4, 4)
    assert np.array_equal(t, full[5:9, 9:13])
    with pytest.raises(ValueError):
        r.dp_tile(9, 0)


def test_dp_too_large_points_to_dp_tile():
    a = "ACGT" * 1300
    b = "TGCA" * 1300
    r = aw.align(a, b, mode="local")
    with pytest.raises(ValueError, match="dp_tile"):
        r.dp()
    assert r.dp_tile(0, 0).shape == (256, 256)


def test_matrix_and_gap_validation():
    with pytest.raises(ValueError, match="0.25"):
        aw.align("ACGT", "ACGT", gap_open=-0.3)
    with pytest.raises(ValueError):
        aw.align("ACGT", "ACGT", matrix="NOPE")
    with pytest.raises(ValueError, match="mismatch"):
        aw.align("ACGT", "ACGT", match=1)
    # Durbin et al., Biological Sequence Analysis, fig. 2.5: BLOSUM50, linear gap -8.
    r = aw.align("HEAGAWGHEE", "PAWHEAE", matrix="BLOSUM50", gap_open=-8, gap_extend=-8)
    assert r.score == 1.0


def test_input_changes_are_warnings():
    with pytest.warns(aw.AlignwaveWarning) as caught:
        r = aw.align("acgt-acgt", "ACGTACGT")
    codes = {w["code"] for w in r.warnings}
    assert {"lowercase", "gap_in_input"} <= codes
    assert all(set(w) >= {"code", "message"} for w in r.warnings)
    # The same changes are emitted as Python warnings, as read_fasta does.
    emitted = " ".join(str(w.message) for w in caught)
    assert "lowercase" in emitted and "gap_in_input" in emitted


def test_msa_strings_emit_warnings_and_rename_duplicates():
    seqs = [aw.Record("x", "ACGTACGTTAGC"), aw.Record("x", "acgtccgttagc"), "ACGTACGTAGC"]
    with pytest.warns(aw.AlignwaveWarning) as caught:
        m = aw.msa(seqs, builders=["progressive"], gap_open=-5, gap_extend=-1, refine_rounds=0)
    assert m.ids == ["x", "x_2", "seq3"]
    codes = {w["code"] for w in m.warnings}
    assert {"duplicate_id", "lowercase"} <= codes
    emitted = " ".join(str(w.message) for w in caught)
    assert "duplicate_id" in emitted


def test_align_keeps_ids_as_the_cli_does():
    # Each align argument is its own input, as two CLI files are: no rename.
    r = aw.align(aw.Record("x", "ACGT"), aw.Record("x", "ACGA"))
    assert (r.id_a, r.id_b) == ("x", "x")
    assert r.run_id == "pair-global-x-x"
    assert not any(w["code"] == "duplicate_id" for w in r.warnings)


def test_command_is_python_source(tmp_path):
    r = aw.align(aw.Record("it's", "ACGT"), "ACGA")
    p = tmp_path / "c.awb"
    aw.write_bundle(r, p)
    cmd = aw.read_bundle(p).manifest["command"]
    assert cmd.startswith("alignwave.align(\"it's\", 'b', mode='global', ")
    assert "gap_open=-5.0" in cmd and "playback=False" in cmd
    m = aw.msa(["ACGTAC", "ACGTTC"], builders=["progressive"], refine_rounds=0)
    aw.write_bundle(m, p)
    cmd = aw.read_bundle(p).manifest["command"]
    assert cmd.startswith("alignwave.msa(<2 sequences>, alphabet='dna', ")
    assert "gap_open=None" in cmd and "ref_gaps=None" in cmd
    assert "builders=['progressive']" in cmd and "seed=42" in cmd


def test_gil_released_threads_run_concurrently():
    import threading

    a, b = "ACGT" * 300, "TGCA" * 300
    out = []
    ts = [threading.Thread(target=lambda: out.append(aw.align(a, b).score)) for _ in range(4)]
    for t in ts:
        t.start()
    for t in ts:
        t.join()
    assert len(out) == 4 and len(set(out)) == 1


def test_gil_is_released_during_compute():
    import threading

    a, b = "ACGT" * 1000, "TGCA" * 1000
    t = threading.Thread(target=lambda: aw.align(a, b, mode="local"))
    t.start()
    spins = 0
    while t.is_alive():
        spins += 1
    t.join()
    # With the GIL held for the whole call this loop would barely run.
    assert spins > 1000


# ---------------------------------------------------------------- fasta


def test_read_fasta_records():
    recs = aw.read_fasta(DATA / "dna2.fasta")
    assert len(recs) == 1
    r = recs[0]
    assert r.id and r.seq and set(r.seq) <= set("ACGTN")
    assert r.source_file.endswith("dna2.fasta")
    assert len(r) == len(r.seq)


def test_read_fasta_missing_file():
    with pytest.raises(OSError):
        aw.read_fasta("/nonexistent/x.fasta")


def test_record_constructor():
    r = aw.Record("x1", "ACGT", description="a test")
    assert (r.id, r.seq, r.description) == ("x1", "ACGT", "a test")


# ---------------------------------------------------------------- msa


def test_msa_dna1_4_rows_equal_length(tmp_path):
    recs = [r for p in dna_prefixes(tmp_path) for r in aw.read_fasta(p)]
    m = aw.msa(recs)
    assert len(m.rows) == 4
    assert len({len(r) for r in m.rows}) == 1
    assert m.ids == [r.id for r in recs]
    for row, rec in zip(m.rows, recs):
        assert row.replace("-", "") == rec.seq
    assert m.newick.endswith(";")
    assert m.chosen_builder in ("progressive", "fft", "library")
    assert isinstance(m.identity, np.ndarray)
    assert m.identity.shape == (4, 4)
    assert np.allclose(np.diag(m.identity), 1.0)
    assert m.seed == 42


def test_msa_strings_and_options():
    seqs = ["ACGTACGTTAGC", "ACGTCCGTTAGC", "ACGTACGTAGC"]
    m = aw.msa(seqs, builders=["progressive"], gap_open=-5, gap_extend=-1, seed=7, refine_rounds=1)
    assert len(m.rows) == 3
    assert m.chosen_builder == "progressive"
    assert m.gaps == (-5.0, -1.0)
    assert m.seed == 7
    with pytest.raises(ValueError, match="seed"):
        aw.msa(seqs, seed=-1)
    with pytest.raises((ValueError, OverflowError)):
        aw.msa(seqs, seed=2**64)
    aw.msa(seqs, seed=2**64 - 1, builders=["progressive"], refine_rounds=0)
    with pytest.raises(ValueError, match="2 sequences"):
        aw.msa(seqs[:1])


def test_library_memory_estimate():
    est = aw.library_memory_estimate(10, 3000)
    assert isinstance(est, int) and est > 0


# ---------------------------------------------------------------- bundles


def test_pairwise_bundle_round_trips(tmp_path):
    r = aw.align("GATTACA", "GCATGCU", match=1, mismatch=-1, gap_open=-1, gap_extend=-1, playback=True)
    p = tmp_path / "pair.awb"
    aw.write_bundle(r, p)
    assert zipfile.is_zipfile(p)
    b = aw.read_bundle(p)
    m = b.manifest
    assert m["score_scale"] == 4
    assert m["runs"][0]["run_id"] == r.run_id
    assert m["runs"][0]["mode"] == "global"
    assert m["environment"]["workers"] >= 1
    assert "simd" in m["environment"]
    assert "alignment/stats.tsv" in b.files
    summary = json.loads(b.read("report/summary.json"))
    assert summary["results"][0]["score"] == 0.0
    assert any(f.startswith(f"dp/{r.run_id}/t_") for f in b.files)
    assert any(f.startswith("plots/") and f.endswith(".pdf") for f in b.files)
    assert "viewer.html" in b.files


def test_msa_bundle_round_trips(tmp_path):
    recs = [r for p in dna_prefixes(tmp_path, 300) for r in aw.read_fasta(p)]
    m = aw.msa(recs, seed=3)
    p = tmp_path / "msa.awb"
    aw.write_bundle(m, p)
    b = aw.open_bundle(p)  # alias of read_bundle
    man = b.manifest
    assert man["seeds"] == [3]
    assert len(man["inputs"]) == 4
    assert all(len(i["sha256"]) == 64 for i in man["inputs"])
    aln = b.read("alignment/msa.fasta").decode()
    assert aln.count(">") == 4
    assert b.read("tree/guide_tree.nwk").decode().strip() == m.newick


def test_bundle_open_rejects_garbage(tmp_path):
    p = tmp_path / "bad.awb"
    p.write_bytes(b"not a zip")
    with pytest.raises(ValueError):
        aw.read_bundle(p)


def test_plots_writes_charton_figures(tmp_path):
    r = aw.align("ACGTTTACGATCGGA", "ACGTACGATCGAATT", playback=True)
    written = aw.plots(r, tmp_path / "out")
    assert written
    exts = {os.path.splitext(w)[1] for w in written}
    assert exts == {".pdf", ".svg"}
    assert all(Path(w).is_file() for w in written)
    png = aw.plots(r, tmp_path / "png", formats=("svg",), png=True)
    assert {os.path.splitext(w)[1] for w in png} == {".svg", ".png"}


# ---------------------------------------------------------------- interrupt
# Last in the file: an interrupted worker unwinds at its next progress event.


def test_keyboard_interrupt_stops_a_long_call():
    import _thread
    import threading
    import time

    # Size the call to take about 6 s on this build (debug or release), in
    # linear space (global, no playback: Hirschberg); interrupt it after
    # 0.3 s and require control back well before it would have finished.
    t0 = time.monotonic()
    aw.align("ACGT" * 250, "TGCA" * 250)
    per_cell = max(time.monotonic() - t0, 1e-4) / 1e6
    side = min(int((6.0 / per_cell) ** 0.5), 400_000)
    a, b = "ACGT" * (side // 4), "TGCA" * (side // 4)
    timer = threading.Timer(0.3, _thread.interrupt_main)
    t0 = time.monotonic()
    timer.start()
    with pytest.raises(KeyboardInterrupt):
        aw.align(a, b)
    assert time.monotonic() - t0 < 2.5
    # The module still works afterwards.
    assert aw.align("ACGT", "ACGT").score > 0
