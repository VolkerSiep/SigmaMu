# global pytest fixtures to be applied for doctest code both in doc/source and
# in src/simu.

from pytest import fixture
from simu import print_nested_mapping


@fixture(autouse=True)
def late_bind_stdout_for_doctest(doctest_namespace):
    """Fetch stdout at runtime, not definition time
    Otherwise, output will not be streamed to doctest engine.
    """
    def pnm(structure, fmt=""):
        from sys import stdout
        return print_nested_mapping(structure, fmt, stdout)

    doctest_namespace["print_nested_mapping"] = pnm
