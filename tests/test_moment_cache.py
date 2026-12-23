"""DECISIONS Sec 35: the on-disk evaluation cache (simulate.MOMENT_CACHE) is a
checkpoint: a run cut after k evaluations and restarted replays them from the
cache and ends bit-identical to an uninterrupted run."""
import json
import os

import numpy as np
import pytest

import kmv_earnings.simulate as sim
from kmv_earnings.estimate import estimate
from kmv_earnings import kmv_method as km

SIM = dict(n_workers=2000, n_years_keep=5, steps_per_quarter=1, lifecycle=False, burn_in_years=5,
           reset_jumps=True, kmv_euler=False, exact_integral=True, cross_section=True, d5_gap=4,
           seed=11)
BOUNDS = {"lambda1": (0.01, 2.0), "beta1": (0.05, 20.0), "sigma1": (0.2, 3.0),
          "lambda2": (0.001, 2.0), "beta2": (0.0005, 20.0), "sigma2": (0.2, 3.0)}


class _Stop(Exception):
    pass


def _run(cache, stop_after=None):
    sim.MOMENT_CACHE, sim._CACHE_MEM = cache, None
    n = [0]
    orig = sim._model_moments

    def counted(*a, **k):
        n[0] += 1
        if stop_after is not None and n[0] > stop_after:
            raise _Stop
        return orig(*a, **k)

    sim._model_moments = counted
    try:
        p, _ = estimate(dict(km.KMV_TARGETS), bounds=BOUNDS, weights=km.KMV_WEIGHTS, sim_kwargs=SIM,
                        maxiter=2, popsize=3, nm_maxiter=15, seed=5, disp=False)
        return p, n[0]
    finally:
        sim._model_moments = orig
        sim.MOMENT_CACHE, sim._CACHE_MEM = None, None


def test_default_off_is_unchanged():
    assert sim.MOMENT_CACHE is None
    p = dict(km.KMV_GUESS, beta1=0.8)
    a = sim.model_moments(p, **SIM)
    b = sim._model_moments(p, None, SIM["d5_gap"], SIM["cross_section"],
                           **{k: v for k, v in SIM.items() if k not in ("d5_gap", "cross_section")})
    assert a == b


def test_resume_bit_identical(tmp_path):
    p_ref, n_ref = _run(None)
    c = str(tmp_path / "c.jsonl")
    with pytest.raises(_Stop):
        _run(c, stop_after=n_ref // 2)
    # a power-off can also cut the last line
    with open(c, "a") as fh:
        fh.write('{"k": "trunc')
    p_res, n_new = _run(c)
    assert p_res == p_ref
    assert 0 < n_new < n_ref
    good = 0
    for l in open(c):
        try:
            json.loads(l)
            good += 1
        except ValueError:
            pass
    assert n_ref - 5 <= good <= n_ref     # repeated points are evaluated once
