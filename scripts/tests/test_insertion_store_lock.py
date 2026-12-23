"""The cross-node lock of an insertion bundle (LINGRAPH_SHARED_FS_LOCKS=1) is
kept by a live holder however long it holds it; only an abandoned lock is
taken over."""
import os
import sys
import threading
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import graphvcfmerge_insertion_store as store  # noqa: E402


def fast_clock(monkeypatch):
    monkeypatch.setenv(store.SHARED_FS_LOCKS, "1")
    monkeypatch.setattr(store, "STALE_LOCK_SECONDS", 0.6)
    monkeypatch.setattr(store, "LOCK_REFRESH_SECONDS", 0.1)
    store._REFRESHER["pid"] = None          # a refresher with the short interval


def test_a_lock_held_longer_than_the_stale_time_is_not_taken_over(tmp_path, monkeypatch, capsys):
    """Before 2026-11-17 the waiter removed the lock after the stale time,
    both used the bundle, and the holder failed releasing a missing lock."""
    fast_clock(monkeypatch)
    bundle = str(tmp_path / "insertions-01.bundle")
    events, errors = [], []

    def holder():
        try:
            with store._node_lock(bundle):
                events.append(("holder in", time.monotonic()))
                time.sleep(1.8)                      # three times the stale time
                events.append(("holder out", time.monotonic()))
        except Exception as error:                   # the old failure: FileNotFoundError
            errors.append(error)

    def waiter():
        try:
            with store._node_lock(bundle):
                events.append(("waiter in", time.monotonic()))
        except Exception as error:
            errors.append(error)

    first = threading.Thread(target=holder)
    first.start()
    time.sleep(0.2)
    second = threading.Thread(target=waiter)
    second.start()
    first.join()
    second.join()
    assert not errors
    order = [name for name, _when in sorted(events, key=lambda item: item[1])]
    assert order == ["holder in", "holder out", "waiter in"]
    assert "removed a stale lock" not in capsys.readouterr().err
    assert not os.path.exists(bundle + ".lock") and not store._HELD


def test_an_abandoned_lock_is_still_taken_over(tmp_path, monkeypatch, capsys):
    fast_clock(monkeypatch)
    bundle = str(tmp_path / "insertions-02.bundle")
    os.mkdir(bundle + ".lock")                       # left by a killed job
    old = time.time() - 5
    os.utime(bundle + ".lock", (old, old))
    started = time.monotonic()
    with store._node_lock(bundle):
        assert time.monotonic() - started < 1
    assert "removed a stale lock" in capsys.readouterr().err
    assert not os.path.exists(bundle + ".lock")


def test_a_forked_worker_starts_without_its_parents_locks(tmp_path, monkeypatch):
    fast_clock(monkeypatch)
    bundle = str(tmp_path / "insertions-03.bundle")
    with store._node_lock(bundle):
        pid = os.fork()
        if pid == 0:
            os._exit(0 if not store._HELD and store._REFRESHER["pid"] is None else 1)
        _pid, status = os.waitpid(pid, 0)
        assert os.WEXITSTATUS(status) == 0
        assert store._HELD == {bundle + ".lock"}
