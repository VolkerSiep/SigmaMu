# stdlib
from sys import stdout
from io import Writer
from collections.abc import Mapping

# internal
from .types import Map, NestedMap


class ProgressTableOutput:
    """Based on defined column headings and printing format strings for the
    table elements, print the provided data successively to the given stream.

    The header is not printed before the first row of data is provided. The
    space taken by the row elements then determines the individual column
    widths. Example:

    >>> from sys import stdout
    >>> from simu import  Quantity

    >>> cols = {"m": ("Magnitude", "{:9.2g}"), "u": ("Unit", "{:>15s}")}
    >>> table = ProgressTableOutput(cols, stdout)
    >>> table.row(Quantity(20, "m/s"))
    Magnitude           Unit
    --------- --------------
           20 meter / second
    >>> table.row(Quantity(10, "degC"))
           10 degree_Celsius

    """
    def __init__(self, columns: Map[tuple[str, str]],
                 output: Writer[str] | None):
        """
        The constructor configures the table based on the following parameters:

        :param columns:  The keys of the dictionary are the names of the
          attributes to tabulate. THe value tuple represents the column header
          (first element) and the formatting string (second element).
        :param output:  The used output stream. If ``None``, no output will be
          generated.
        """
        self.__cols = columns
        self._first = True
        self._write = (lambda t: None) if (output is None) else output.write

    def row(self, data: object):
        """Print a data row, whereas the attributes are extracted from the given
        ``object``. If this is the first row of the table, the headers will be
        printed with it, and the column width thereby determined.

        :param data: The object, which must have the attributes as defined as
          keys in the ``columns`` mapping given to the constructor.
        """
        write = self._write

        elem = [c[1].format(getattr(data, k)) for k, c in self.__cols.items()]

        if self._first:
            headings = [f"{c[0]:>{len(e)}s}"
                        for e, c in zip(elem, self.__cols.values())]
            write(" ".join(headings) + "\n")
            write(" ".join("-" * len(h) for h in headings) + "\n")
            self._first = False

        write(" ".join(elem) + "\n")


def print_nested_mapping[T](
        structure: NestedMap[T],
        fmt: str = "",
        output: Writer[str] | None = stdout):
    """Print the nested structure like the terminal `tree` command.

    Examples:

    >>> from sys import stdout
    >>> s = {'a': {'b': 1, 'c': {'d': 2, 'e': 3}}, 'f': {'g': 3}}

    .. note::

        The output arg in the next line is only needed for doctest to evaluate
        ``stdout`` at call time and thus yield the output in the correct stream.

    >>> print_nested_mapping(s, output=stdout)
    ├── a
    │   ├── b: 1
    │   └── c
    │       ├── d: 2
    │       └── e: 3
    └── f
        └── g: 3

    >>> from simu import Quantity
    >>> s = {
    ...     'H0S0ReferenceState': {
    ...         'T_ref': Quantity(25, 'degC'),
    ...         'dh_form': {'Methane': Quantity(-74.87, 'kJ/mol')},
    ...         'p_ref': Quantity(1, 'atm'),
    ...         's_0': {'Methane': Quantity(188.66, 'J/mol/K')}},
    ...     'LinearHeatCapacity': {
    ...         'cp_a': {'Methane': Quantity(35.64, 'J/mol/K')},
    ...         'cp_b': {'Methane': Quantity(0.0476 , 'J/mol/K^2')}}
    ... }
    >>> print_nested_mapping(s, fmt="~P", output=stdout)
    ├── H0S0ReferenceState
    │   ├── T_ref: 25 °C
    │   ├── dh_form
    │   │   └── Methane: -74.87 kJ/mol
    │   ├── p_ref: 1 atm
    │   └── s_0
    │       └── Methane: 188.66 J/K/mol
    └── LinearHeatCapacity
        ├── cp_a
        │   └── Methane: 35.64 J/K/mol
        └── cp_b
            └── Methane: 0.0476 J/K²/mol

    :param structure: The nested mapping to print.
    :param fmt: The format string used for leaf nodes.
    :param output: The output stream to write to. If None, nothing is printed.
    """
    write = (lambda t: None) if (output is None) else output.write

    def _print(node: NestedMap[T] | T, prefix: str = ""):
        if not isinstance(node, Mapping):
            write(f"{prefix}{node:{fmt}}\n")
            return
        items = list(node.items())
        for i, (key, val) in enumerate(items):
            is_last = (i == len(items) - 1)
            connector = "└── " if is_last else "├── "
            if isinstance(val, Mapping):
                write(f"{prefix}{connector}{key}\n")
                extension = "    " if is_last else "│   "
                _print(val, prefix + extension)
            else:
                write(f"{prefix}{connector}{key}: {val:{fmt}}\n")

    _print(structure)
