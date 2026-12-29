"""Compiles core/, the copy of the C++ made by tools/sync-core.sh, into the package as `geoseam-solver`."""
import subprocess
from pathlib import Path
from setuptools import setup
from setuptools.command.build_py import build_py
from setuptools.dist import Distribution

ROOT = Path(__file__).resolve().parent


class Build(build_py):
    def run(self):
        super().run()
        where = ROOT if self.editable_mode else Path(self.build_lib).resolve()
        out = where / "geoseam" / "geoseam-solver"
        out.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run(["sh", str(ROOT / "core" / "cli" / "build.sh"), str(out)], check=True)


class Compiled(Distribution):          # the wheel holds a program for one kind of machine
    def has_ext_modules(self):
        return True


setup(cmdclass={"build_py": Build}, distclass=Compiled)
