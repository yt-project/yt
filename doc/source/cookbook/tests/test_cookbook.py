"""Module for cookbook testing


This test should be run from main yt directory.

Example:

      $ python -m pytest doc/source/cookbook/tests/test_cookbook.py -v
"""

import subprocess
import sys

from pathlib import Path

import pytest

BLACKLIST = [
    "matplotlib-animation.py",
]

COOKBOOK_DIR = Path("doc", "source", "cookbook")
RECIPES = [
    fname
    for fname in sorted(COOKBOOK_DIR.glob("*.py"))
    if fname.name not in BLACKLIST
]


@pytest.mark.parametrize("fname", RECIPES, ids=[fname.name for fname in RECIPES])
def test_recipe(fname):
    """Run one of the cookbook's recipes"""
    check_recipe(["python", str(fname)])


def check_recipe(cmd):
    """Run single recipe"""
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    out, err = proc.communicate()
    if out:
        sys.stdout.write(out.decode("utf8"))
    if err:
        sys.stderr.write(err.decode("utf8"))

    if proc.returncode != 0:
        retstderr = " ".join(cmd)
        retstderr += "\n\nTHIS IS THE REAL CAUSE OF THE FAILURE:\n"
        retstderr += err.decode("UTF-8") + "\n"
        raise subprocess.CalledProcessError(proc.returncode, retstderr)
