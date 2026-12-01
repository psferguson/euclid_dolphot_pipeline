"""stream.Streamer: restart logic of stage_in (regression for 5e94954), clean-up with GAVEUP tasks and AST frames,
chunk ordering."""
import os
import threading
from types import SimpleNamespace

import pandas as pd

from euclid_dolphot import stream as S
from euclid_dolphot.stream import Streamer, make_chunks


class R:
    def __init__(self, w):
        self.w = w

    def pdir(self, n, b):
        return f"{self.w}/{'patches' if b == 'VISJ' else 'patches_H'}/{n}"


def make_streamer(tmp_path, need, chunk_frames, sc=None):
    s = Streamer.__new__(Streamer)
    chips, raw = tmp_path / "chips", tmp_path / "raw"
    chips.mkdir(exist_ok=True)
    raw.mkdir(exist_ok=True)
    s.cfg = SimpleNamespace(chips_dir=str(chips), work_dir=str(tmp_path / "work"), path="x.yaml")
    s.sc = {"chunk": "tile", "max_raw_gb": None, "lookahead": 1, "delete_mosaics": False, "delete_raw_after_prep": True,
            "gc_gaveup": True, **(sc or {})}
    s.depths, s.bands = ["d"], ("VISJ", "H")
    s.runners = {"d": R(str(tmp_path / "work"))}
    s.need = need
    s.chunk_frames = chunk_frames
    s.chunks = [["p1", "p2"]] * len(chunk_frames)
    s.fr = pd.DataFrame(dict(file_name=sorted(need), raw_dir=str(raw), key=[f"k/{f}" for f in sorted(need)])).set_index(
        "file_name", drop=False)
    s.ledger_path = str(tmp_path / "work" / "stream_ledger.csv")
    s.cond, s._ledger_lock = threading.Condition(), threading.Lock()
    s.chunk_running, s.ndl, s.keep = False, {}, set()
    s.log = lambda m: None
    return s


def done(tmp_path, n, b, marker="DONE"):
    p = R(str(tmp_path / "work")).pdir(n, b)
    os.makedirs(p, exist_ok=True)
    open(f"{p}/{marker}", "w").write("x")


def test_stage_in_restart_skips_finished_frames(tmp_path, monkeypatch):
    need = {"f_done.fits": {("d", "p1", "VISJ")}, "f_half.fits": {("d", "p1", "VISJ"), ("d", "p2", "VISJ")},
            "f_new.fits": {("d", "p2", "VISJ")}}
    s = make_streamer(tmp_path, need, [set(need)])
    for f in ("f_done", "f_half"):                         # both were deleted by gc after the first run
        open(tmp_path / "chips" / f"{f}.gc", "w").write("x")
    done(tmp_path, "p1", "VISJ")
    fetched, prepped = [], []
    monkeypatch.setattr(S.F, "fetch", lambda keys, d, j, log: fetched.extend(keys) or True)
    monkeypatch.setattr(s, "_prep", lambda fr: prepped.extend(fr))
    monkeypatch.setattr(s, "_fetch_mosaics", lambda k: None)
    s.stage_in(0)
    assert sorted(fetched) == ["k/f_half.fits", "k/f_new.fits"]       # f_done: every task DONE -> not re-fetched
    assert sorted(prepped) == ["f_half.fits", "f_new.fits"]
    assert not (tmp_path / "chips" / "f_half.gc").exists() and (tmp_path / "chips" / "f_done.gc").exists()
    led = pd.read_csv(s.ledger_path)
    assert set(led.frame) == set(need)


def test_gc_counts_gaveup_and_keeps_ast_frames(tmp_path):
    need = {"a.fits": {("d", "p1", "VISJ")}, "b.fits": {("d", "p2", "VISJ")}, "c.fits": {("d", "p2", "VISJ")}}
    s = make_streamer(tmp_path, need, [set(need)])
    for f in need:
        open(tmp_path / "chips" / f.replace(".fits", ".chips.json"), "w").write("[]")
        open(tmp_path / "chips" / f.replace(".fits", ".chip1.fits"), "w").write("x")
    done(tmp_path, "p1", "VISJ")
    done(tmp_path, "p2", "VISJ", "GAVEUP")
    s.keep = {"c.fits"}
    s.gc()
    assert s.state("a.fits") == "deleted" and s.state("b.fits") == "deleted" and s.state("c.fits") == "prepped"
    s2 = make_streamer(tmp_path, {"c.fits": need["c.fits"]}, [{"c.fits"}], sc={"gc_gaveup": False})
    assert s2.n_done("c.fits") == 0


def test_make_chunks_tiles_and_numbers():
    p = pd.DataFrame(dict(name=[f"t{t}_{i}{j}" for t in (1, 2) for i in range(2) for j in range(2)],
                          tile=[t for t in (1, 2) for _ in range(4)], tile_ra=[10.0] * 4 + [10.5] * 4, tile_dec=0.0,
                          ix=[i for _ in (1, 2) for i in range(2) for _ in range(2)],
                          iy=[j for _ in (1, 2) for _ in range(2) for j in range(2)]))
    ch = make_chunks(p)
    assert len(ch) == 2 and sorted(sum(ch, [])) == sorted(p.name)
    assert [len(c) for c in make_chunks(p, 3)] == [3, 3, 2]
