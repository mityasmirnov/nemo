import doctest
from pathlib import Path


def test_readme_example_runs():
    r = doctest.testfile(str(Path(__file__).parents[1] / "README.md"), module_relative=False)
    assert r.failed == 0 and r.attempted > 0
