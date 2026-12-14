def test_imports():
    import stim, sinter, pymatching, ldpc  # noqa: F401
    import numpy, scipy, matplotlib  # noqa: F401


def test_locked_versions():
    import importlib.metadata as md
    import pathlib
    lock = pathlib.Path(__file__).resolve().parents[1] / "requirements.lock"
    for line in lock.read_text().split():
        name, ver = line.split("==")
        assert md.version(name) == ver, name
