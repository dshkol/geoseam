"""The C++ core by itself, and that both packages hold the same core and version. Needs pytest and a C++14 compiler."""
import os, re, subprocess
from pathlib import Path
import pytest

ROOT = Path(__file__).resolve().parents[2]


@pytest.fixture(scope="session")
def core_test(tmp_path_factory):
    exe = tmp_path_factory.mktemp("core") / "core_test"
    subprocess.run([os.environ.get("CXX", "c++"), "-std=c++14", "-O2", "-pthread", "-o", exe, ROOT / "core/tests/core_test.cpp", ROOT / "core/src/geoseam.cpp"], check=True)
    return exe


@pytest.mark.parametrize("name", ["totals", "hub", "start", "small", "answers", "same", "cores", "halt", "team", "stop", "refused", "noise"])
def test_core(core_test, name):
    """What each one checks is written in core_test.cpp."""
    r = subprocess.run([core_test, name], capture_output=True, text=True)
    assert r.returncode == 0 and r.stdout.endswith("ok\n"), r.stdout


def test_both_packages_hold_the_same_core():
    r = subprocess.run(["sh", ROOT / "tools/sync-core.sh", "--check"], capture_output=True, text=True)
    assert r.returncode == 0, r.stdout


def test_both_packages_have_the_same_version():
    r = re.search(r"^Version: (\S+)", (ROOT / "r/DESCRIPTION").read_text(), re.M)[1]
    python = re.search(r'"(.+)"', (ROOT / "python/src/geoseam/_version.py").read_text())[1]
    assert r == python
