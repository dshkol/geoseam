import json
import os
import subprocess
from pathlib import Path

import pytest
import geoseam

ROOT = Path(__file__).resolve().parents[1]


def test_stale_marks(tmp_path):
    binary = tmp_path / 'check'
    subprocess.run([os.environ.get('CXX', 'c++'), '-std=c++17', '-I', ROOT/'src',
                    ROOT/'tests/connectivity.cpp', '-o', binary], check=True)
    subprocess.run([binary], check=True)


def solve(tmp_path, instance, problem, seconds=.3, out='labels'):
    task = tmp_path / 'task'
    task.write_text(json.dumps(dict(instance=instance, problem=problem)))
    return subprocess.run([geoseam._binary(), '--task', task, '--out', tmp_path/out,
                           '--deadline', str(seconds), '--method', 'evolve'],
                          timeout=seconds+.3).returncode


BASE = dict(n=4, x=[[i] for i in range(4)], edges=[[0,1],[0,2],[0,3],[1,2],[2,3]])


@pytest.mark.parametrize('problem,changes', [
    (dict(k=1, upper=2), {}),
    (dict(k=4, lower=1, upper=1e12), dict(w=[0,1,6e11,6e11])),
    (dict(k=2, upper=0), {}),
    (dict(k=[2]), {}),
    (dict(k=2), dict(x=[[1,2],[],[1],[2]])),
    (dict(k=2), dict(w=[1])),
    (dict(k=2), dict(edge_weight=[1])),
    (dict(k=2), dict(edges=[[0,1],[2,3]])),
    (dict(k=2), dict(edges=[[0,4]])),
])
def test_refuse_invalid(tmp_path, problem, changes):
    assert solve(tmp_path, BASE | changes, problem) in (2,3)
    assert not (tmp_path/'labels').exists()


def test_write_failure(tmp_path):
    assert solve(tmp_path, BASE, dict(k=2), out='missing/out') != 0


def test_hub_budget(tmp_path):
    n = 100000
    instance = dict(n=n, edges=[[0,i] for i in range(1,n)], x=[[i] for i in range(n)])
    assert solve(tmp_path, instance, dict(k=2), 5) == 0
    labels = json.loads((tmp_path/'labels').read_text())
    assert len(labels) == n and sum(x != labels[0] for x in labels) == 1


def test_initial_feasible(tmp_path):
    assert solve(tmp_path, BASE, dict(k=2), .01) == 0


@pytest.mark.parametrize('changes', [
    dict(x=[[1e200],[1],[2],[3]]), dict(w=[]), dict(edge_weight=[]),
    dict(edges=[[0,1],[1,2],[2,3],[0,0]])])
def test_invalid_numbers(tmp_path, changes):
    assert solve(tmp_path, BASE | changes, dict(k=2)) == 2
