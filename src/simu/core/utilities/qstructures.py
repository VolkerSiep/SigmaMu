"""This module contains data structures that build on the quantity datatype"""

# stdlibs
from collections.abc import (
    Callable, Iterable, Mapping, MutableMapping, Iterator, Sequence
)
from dataclasses import dataclass

# external libs
import casadi as cas
import numpy as np

# internal libs
from .structures import (
    flatten_dictionary, path_to_flat_key, unflatten_dictionary
)
from .quantity import Quantity, SymbolQuantity, base_unit, qvertcat, qpow, qsqrt
from .types import Map, NestedMap, NestedStrDict, NestedMutMap
from .errors import DimensionalityError


class ParameterDictionary(dict):
    """This class is a nested dictionary of SymbolQuantities to represent
    parameters with functionality to be populated using the ``register_*``
    methods.
    """
    class SparseArray(dict):
        """This helper class represents a nested dictionary that contains
        an arbitrary level of nested keys to address a value that is
        represented by a quantity. """

        def __init__(self, order):
            super().__init__()
            self._order = order

        def pair_items(self):
            yield from self._pairs(self, [])

        def _pairs(self, current, path):
            try:
                items = current.items()
            except AttributeError:
                yield *path, current
            else:
                for key, value in items:
                    yield from self._pairs(value, path + [key])

        def set(self, value, *keys):
            if (lk:=len(keys)) != (o:=self._order):
                raise ValueError(f"Parameter dimension mismatch: {lk} <-> {o}")
            current = self
            for k_i in keys[:-1]:
                try:
                    current = current[k_i]
                except KeyError:
                    current[k_i] = (c := {})
                    current = c
            current[keys[-1]] = value


    def register_scalar(self, key: str, unit: str):
        """Create a scalar quantity and add the structure to the dictionary.
        The given unit is converted to base units before being applied. Calling
        the method returns the created quantity

            >>> pdict = ParameterDictionary()
            >>> print(pdict.register_scalar("speed", "cm/h"))
            speed meter / second

        In this output, ``speed`` is the name of the ``casadi.SX`` node
        representing the magnitude of returned Quantity. The dictionary then
        contains the following entry:

            >>> print(pdict)
            {'speed': Quantity(SX(speed), "meter / second")}
        """
        unit = base_unit(unit)
        quantity = SymbolQuantity(key, unit)
        self[key] = quantity
        return quantity

    def register_vector(self, key: str, sub_keys: Iterable[str],
                        unit: str) -> Quantity:
        """Create a quantity vector with symbols and add the structure to
        the dictionary. The given unit is converted to base units before being
        applied. Calling the method returns the created quantity

            >>> pdict = ParameterDictionary()
            >>> print(pdict.register_vector("velocity", "xyz", "knot"))
            [velocity.x, velocity.y, velocity.z] meter / second

        The dictionary then contains the following entries:

            >>> from pprint import pprint
            >>> pprint(pdict)
            {'velocity': {'x': Quantity(SX(velocity.x), "meter / second"),
                          'y': Quantity(SX(velocity.y), "meter / second"),
                          'z': Quantity(SX(velocity.z), "meter / second")}}
        """
        unit = base_unit(unit)
        self[key] = {s: SymbolQuantity(f"{key}.{s}", unit) for s in sub_keys}
        return qvertcat(*self[key].values())

    def register_sparse_matrix(self, key: str, pairs: Iterable[tuple[str, str]],
                               unit: str) -> NestedMap[Quantity]:
        """Create a sparse matrix quantity and add the structure to the
        dictionary. The given unit is converted to base units before being
        applied.

            >>> pdict = ParameterDictionary()
            >>> binaries = [("H2O", "CO2"), ("H2O", "CH4")]
            >>> from pprint import pprint
            >>> pprint(pdict.register_sparse_matrix("K_ij", binaries, "K"))
            {'H2O': {'CH4': Quantity(SX(K_ij.H2O.CH4), "kelvin"),
                     'CO2': Quantity(SX(K_ij.H2O.CO2), "kelvin")}}

        After above call, the dictionary contains the following entries:

            >>> from pprint import pprint
            >>> pprint(pdict)
            {'K_ij': {'H2O': {'CH4': Quantity(SX(K_ij.H2O.CH4), "kelvin"),
                              'CO2': Quantity(SX(K_ij.H2O.CO2), "kelvin")}}}
        """
        unit = base_unit(unit)
        res = ParameterDictionary.SparseArray(order=2)
        for first, second in pairs:
            quantity = SymbolQuantity(f"{key}.{first}.{second}", unit)
            res.set(quantity, first, second)
        self[key] = res
        return res

    def register_sparse_3d(self, key: str,
                           pairs: Iterable[tuple[str, str, str]],
                           unit: str) -> NestedMap[Quantity]:
        """Create a sparse 3d matrix quantity and add the structure to the
        dictionary. The given unit is converted to base units before being
        applied.

            >>> pdict = ParameterDictionary()
            >>> ternaries = [("A", "B", "C"), ("A", "C", "D")]
            >>> from pprint import pprint
            >>> pprint(pdict.register_sparse_3d("C", ternaries, "K"))
            {'A': {'B': {'C': Quantity(SX(C.A.B.C), "kelvin")},
                   'C': {'D': Quantity(SX(C.A.C.D), "kelvin")}}}

        After above call, the dictionary contains the following entries:

            >>> from pprint import pprint
            >>> pprint(pdict)
            {'C': {'A': {'B': {'C': Quantity(SX(C.A.B.C), "kelvin")},
                         'C': {'D': Quantity(SX(C.A.C.D), "kelvin")}}}}
        """
        unit = base_unit(unit)
        res = ParameterDictionary.SparseArray(order=3)
        for elements in pairs:
            quantity = SymbolQuantity(f"{key}.{'.'.join(elements)}", unit)
            res.set(quantity, *elements)
        self[key] = res
        return res

    def get_quantity(self, *keys):
        """Extract a quantity from the given sequence of key. Being a nested
        dictionary, each key from the argument list is used to navigate into
        the structure. The value of the most inner addressed key is returned.
        For normal usage, this should be of type ``Quantity``."""
        entry = self
        for key in keys:
            entry = entry[key]
        return entry

    def get_vector_quantity(self, *keys):
        """Extract a vector quantity from the given sequence of keys. The
        method extracts the values of the structure below the sequence of
        argument keys, and concatenates them as a single vector property.
        """
        entry = self
        for key in keys:
            entry = entry[key]
        return qvertcat(*entry.values())


type _OType = float | Quantity | Mapping[str, Quantity]
type _SType = float | cas.SX


class QuantityDict(dict[str, Quantity]):
    """Many properties on process modeling level are vectorial. This includes
    any species-specific properties, such as for instance mole fractions,
    chemical potentials or partial enthalpy. By keeping such data in instances
    of this class, they can always be accessed as a dictionary, using the
    bracket-operator (``__get_item__``).

    Additionally, this class supports most arithmetic operations, such as
    ``+, -, *, /, **`` - all of them interpreted element-wise. As two instances
    can have deviating keys (mostly species), there are some rules:

    - missing elements are assumed as zero, and structural zeros are
      omitted, i.e.

      >>> a = QuantityDict({
      ...         "A": Quantity("1 m"),
      ...         "B": Quantity("50 cm")})
      >>> b = QuantityDict({
      ...         "B": Quantity("1 m"),
      ...         "C": Quantity("50 cm")})
      >>> y = a + b
      >>> for key, value in y.items(): print(f"{key}: {value:~}")
      A: 1 m
      B: 150.0 cm
      C: 50 cm

      >>> y = a * b
      >>> for key, value in y.items(): print(f"{key}: {value:~}")
      B: 50 cm * m

    - A missing denominator element in division directly raises
      ``ZeroDivisionError``

      >>> y = a / b
      Traceback (most recent call last):
      ...
      ZeroDivisionError: Missing denominator element in QuantityDict division

    - Operations can be mixed with scalar Quantities

      >>> y = a["A"] * b
      >>> for key, value in y.items(): print(f"{key}: {value:~}")
      B: 1 m ** 2
      C: 50 cm * m

    - floats as second operands in binary operators act as dimensionless
      quantities

      >>> y = 3 * a
      >>> for key, value in y.items(): print(f"{key}: {value:~}")
      A: 3 m
      B: 150 cm

      >>> y = 3 + a
      Traceback (most recent call last):
      ...
      pint.errors.DimensionalityError: ...
    """
    def __init__(self, dictionary: Map[Quantity]):
        super().__init__(dictionary)


    @classmethod
    def from_vector_quantity(cls, quantity: Quantity,
                             keys: Sequence[str]) -> QuantityDict:
        """As the magnitude of a ``Quantity`` can be a container itself,
        this convenience factory method combines such a vector quantity with
        a set of given keys into a ``QuantityDict`` object

        >>> raw = Quantity([1, 2, 3], "m")
        >>> dic = QuantityDict.from_vector_quantity(raw, ["A", "B", "C"])
        >>> for name, value in dic.items():
        ...     print(f"{name}: {value:~}")
        A: 1 m
        B: 2 m
        C: 3 m
        """
        try:
            l_magnitude = len(quantity.magnitude)
        except TypeError:
            l_magnitude = quantity.magnitude.size1()
        if l_magnitude != len(keys):
            raise ValueError("Dimension mismatch in resolving vector quantity: "
                             f"{l_magnitude} != {len(keys)}")
        return cls({key: quantity[k] for k, key in enumerate(keys)})

    def __add__(self, other: _OType) -> QuantityDict:
        if not isinstance(other, Mapping):
            return QuantityDict({k: v + other for k, v in self.items()})

        result = self.copy()
        for key, value in other.items():
            result[key] = (result[key] + value) if key in self else value
        return QuantityDict(result)

    def __radd__(self, other: _OType) -> QuantityDict:
        return self + other

    def __mul__(self, other: _OType) -> QuantityDict:
        if isinstance(other, Mapping):
            result = {k: v * other[k] for k, v in self.items() if k in other}
        else:
            result = {k: v * other for k, v in self.items()}

        return QuantityDict(result)

    def __rmul__(self, other: _OType) -> QuantityDict:
        return self * other

    def __pos__(self) -> QuantityDict:
        return self

    def __neg__(self) -> QuantityDict:
        return QuantityDict({k: -v for k, v in self.items()})

    def __sub__(self, other: _OType) -> QuantityDict:
        if isinstance(other, Mapping) and not isinstance(other, QuantityDict):
            other = QuantityDict({k: -v for k, v in self.items()})
        return self + (-other)

    def __rsub__(self, other: _OType) -> QuantityDict:
        return (-self) + other

    def __truediv__(self, other: _OType) -> QuantityDict:
        if not isinstance(other, Mapping):
            return QuantityDict({k: v / other for k, v in self.items()})
        try:
            result = {k: v / other[k] for k, v in self.items()}
        except KeyError:
            msg = "Missing denominator element in QuantityDict division"
            raise ZeroDivisionError(msg) from None
        return QuantityDict(result)

    def __rtruediv__(self, other: _OType) -> QuantityDict:
        if not isinstance(other, Mapping):
            return QuantityDict({k: other / v for k, v in self.items()})

        try:
            result = {k: v / self[k] for k, v in other.items()}
        except KeyError:
            msg = "Missing denominator element in QuantityDict division"
            raise ZeroDivisionError(msg) from None
        return QuantityDict(result)

    def __matmul__(self, other: QuantityDict) -> Quantity:
        """Can assume other to be QuantityDict, otherwise use
        *-operator instead."""
        return (self * other).sum()

    def __rmatmul__(self, other) -> Quantity:
        """For 2 vectors, scalar product is commutative"""
        return other @ self

    def __pow__(self, other: _OType) -> QuantityDict:
        if not isinstance(other, Mapping):
            result = {k: qpow(v, other) for k, v in self.items()}
        else:
            result = {k: qpow(v, other.get(k, 0)) for k, v in self.items()}
            for k, v in other.items():
                if k not in self:
                    result[k] = qpow(Quantity(0.0), v)
        return QuantityDict(result)

    def __rpow__(self, other: _OType) -> QuantityDict:
        if not isinstance(other, Mapping):
            result = {k: qpow(other, v) for k, v in self.items()}
        else:
            result = {k: qpow(other.get(k, 0) , v) for k, v in self.items()}
            for k, v in other.items():
                if k not in self:
                    result[k] = qpow(v, Quantity(0.0))
        return QuantityDict(result)

    def sum(self) -> Quantity:
        """Sum all elements of the QuantityDict object. Naturally, all
        elements must have equal physical dimensions

        >>> a = QuantityDict({
        ...         "B": Quantity("1 m"),
        ...         "C": Quantity("50 cm")})
        >>> print(f"{a.sum():~}")
        1.5 m
        """
        return sum(self.values())  # type: ignore[type-error]


type V = float | Quantity | Mapping[str, Quantity]
type UFuncType[T: V] = Callable[[T], T]


def unary_func[V](quantity: V, func: UFuncType) -> V:
    """Call a unary function that requires a dimensionless argument on the
    argument, accepting that argument to be a float, a scalar quantity,
    a symbolic quantity, or a QuantityDict object (well, any dictionary
    of the above, actually)."""
    def scalar_func(value):
        """Call the unary function on the value's magnitude"""
        try:
            value = value.to_base_units()
            magnitude = value.magnitude
        except AttributeError:
            magnitude = value
        else:
            if not value.dimensionless:
                raise DimensionalityError(value.units, "dimensionless")
        return Quantity(func(magnitude))

    try:
        items = quantity.items()
    except AttributeError:
        return scalar_func(quantity)
    return QuantityDict({k: unary_func(v, func) for k, v in items})


def sqrt[V](quantity: V) -> V:
    """The square root function is a special case of a unary function in that
    the argument is not required to be dimensionless.

    >>> a = QuantityDict({
    ...         "B": Quantity("1 m**2"),
    ...         "C": Quantity("2500 cm**2")})
    >>> print(sqrt(a))
    {'B': Quantity(1.0, "meter"), 'C': Quantity(50.0, "centimeter")}
    """
    try:
        items = quantity.items()
    except AttributeError:
        return qsqrt(quantity)
    return QuantityDict({k: qsqrt(v) for k, v in items})


def log[V](quantity: V) -> V:
    """Determine natural logarithms, considering units of
    measurements. The main intent is to use this version for symbolic
    quantities and QuantityDict objects, but it also works on floats.

    >>> x = Quantity(10.0, "cm/m")
    >>> log(x)
    Quantity(-2.3025850929940455, "dimensionless")

    >>> a = {"A": SymbolQuantity("A", "dimless"),
    ...      "B": SymbolQuantity("B", "dimless")}
    >>> y = log(a)
    >>> for key, value in y.items(): print(f"{key}: {value:~}")
    A: log(A)
    B: log(B)

    >>> log(10)
    Quantity(2.302585092994046, "dimensionless")

    The other unary functions are defined in the same manner.
    """
    return unary_func(quantity, cas.log)


log10: UFuncType = lambda x: unary_func(x, cas.log10)
exp: UFuncType = lambda x: unary_func(x, cas.exp)
sin: UFuncType = lambda x: unary_func(x, cas.sin)
cos: UFuncType = lambda x: unary_func(x, cas.cos)
tan: UFuncType = lambda x: unary_func(x, cas.tan)
arcsin: UFuncType = lambda x: unary_func(x, cas.arcsin)
arccos: UFuncType = lambda x: unary_func(x, cas.arccos)
arctan: UFuncType = lambda x: unary_func(x, cas.arctan)
sinh: UFuncType = lambda x: unary_func(x, cas.sinh)
cosh: UFuncType = lambda x: unary_func(x, cas.cosh)
tanh: UFuncType = lambda x: unary_func(x, cas.tanh)
arcsinh: UFuncType = lambda x: unary_func(x, cas.arcsinh)
arccosh: UFuncType = lambda x: unary_func(x, cas.arccosh)
arctanh: UFuncType = lambda x: unary_func(x, cas.arctanh)


@dataclass
class _FlatQMeta:
    start: int
    end: int
    unit: str


class FlatQDictionary(MutableMapping[str, Quantity]):
    """A flattened representation of the dictionary that stores the values
    in a single linear array, suitable to be efficiently consumed by
    :class:`~simu.core.utilities.qfunction.QFunction` objects.

    While single elements can be queried and altered by using the flattened
    key (see :func:`~simu.core.utilities.structures.flatten_dictionary`),
    it is not allowed to add or remove items.

    """
    def __init__(self, source: NestedMap[Quantity], units: Map[str]):
        """
        Constructs the flat dictionary object based on

        :param source: The nested map of Quantity objects
        :param units: The units to be applied for each entry, given the
          flattened key.
        """
        flat = flatten_dictionary(source)
        self.values = np.hstack([v.to(units[k]).m for k, v in flat.items()])
        start = 0
        self._meta = {
            key: _FlatQMeta(
                start=start,
                end=(start := start + _general_length(value.m)),
                unit=units[key])
            for key, value in flat.items()
        }

    def __setitem__(self, key: str, value: Quantity, /):
        meta = self._meta[key]
        assert _general_length(value.m) == meta.end - meta.start
        self.values[meta.start: meta.end] = value.to(meta.unit).m

    def __delitem__(self, key: str, /):
        raise RuntimeError("Deletion from FlatQDictionary is not permitted")

    def __getitem__(self, key: str, /) -> Quantity:
        meta = self._meta[key]
        value = self.values[meta.start: meta.end]
        if meta.end - meta.start == 1:
            value = float(value[0])
        return Quantity(value, meta.unit)

    def get_by_path(self, path: Sequence[str]) -> Quantity:
        return self[path_to_flat_key(path)]

    def set_by_path(self, path: Sequence[str], value: Quantity):
        self[path_to_flat_key(path)] = value

    def __len__(self) -> int:
        return len(self._meta)

    def __iter__(self) -> Iterator[str]:
        return iter(self._meta)

    def to_nested_map(self) -> NestedMutMap[Quantity]:
        return unflatten_dictionary({k: self[k] for k in self})

    def update_nested(self, data: NestedMap[Quantity]):
        def pairs(d: NestedMap[Quantity] | Quantity, p: list[str]):
            for k, v in d.items():
                p2 = p + [k]
                if isinstance(v, Quantity):
                    yield p2, v
                else:
                    yield from pairs(v, p2)

        for path, value in pairs(data, []):
            self.set_by_path(path, value)


def _general_length(arr) -> int:
    try:
        return len(arr)
    except TypeError:
        return 1

def parse_quantities_in_struct(
    struct: NestedMap[str] | str
) -> Quantity | NestedMap[Quantity]:
    """Return a new struct that contains parsed quantities at the leaf
    values of the given input structure.

    The structure can be a nested dictionary, given the keys as strings and the
    leaf values as strings that can be parsed as ``pint`` quantities.
    For example:

    >>> from pprint import pprint
    >>> y = parse_quantities_in_struct({
    ...    'speed': {
    ...        'car': '100 km/hr',
    ...        'snail': '1 cm/min',
    ...        'fingernail': '1.2 mm/week'},
    ...    'weight': {
    ...        'car': '1.5 t',
    ...        'snail': '10 g',
    ...        'fingernail': '300 mg'}
    ... })
    >>> pprint(y)
    {'speed': {'car': Quantity(100.0, "kilometer / hour"),
               'fingernail': Quantity(1.2, "millimeter / week"),
               'snail': Quantity(1.0, "centimeter / minute")},
     'weight': {'car': Quantity(1.5, "metric_ton"),
                'fingernail': Quantity(300, "milligram"),
                'snail': Quantity(10, "gram")}}
    """
    if not isinstance(struct, Mapping):
        return Quantity(struct)
    return {k: parse_quantities_in_struct(v) for k, v in struct.items()}


def quantity_dict_to_strings(struct: Quantity | NestedMap[Quantity],
                             significant_digits: int = 17) \
        -> str | NestedStrDict[str]:
    """Return a new structure with the quantity instances replaced by a string
    representation that is parsable by the :class:`simu.Quantity` constructor.

    Example:

    >>> from pprint import pprint
    >>> from simu import Quantity
    >>> data = {'speed': {'car': Quantity(400 / 3, 'kilometer / hour'),
    ...                     'fingernail': Quantity(1.2, 'millimeter / day'),
    ...                     'snail': Quantity(1.0, 'centimeter / minute')},
    ...           'weight': {'car': Quantity(1.5, 'metric_ton'),
    ...                      'fingernail': Quantity(300, 'milligram'),
    ...                      'snail': Quantity(10, 'gram')}}
    >>> pprint(quantity_dict_to_strings(data))
    {'speed': {'car': '133.33333333333334 km / h',
               'fingernail': '1.2 mm / d',
               'snail': '1 cm / min'},
     'weight': {'car': '1.5 t', 'fingernail': '300 mg', 'snail': '10 g'}}

    """
    if isinstance(struct, Quantity):
        return f"{struct:.{significant_digits}g~}"

    return {key: quantity_dict_to_strings(value, significant_digits)
            for key, value in struct.items()}


def extract_sub_structure(source: NestedMap[Quantity],
                          structure: NestedMap[str]) -> NestedStrDict[Quantity]:
    """Given a nested structure map ``structure`` that defines the units of
    measurement of leaf value quantities, extract those quantities from a source
    structure ``source``. A ``KeyError`` is raised if the source structure does
    not contain the requested data, and a ``DimensionalityError`` is raised if
    the queried quantity is of incompatible dimensions.

    Example:

    >>> from simu import Quantity
    >>> src = {"a": {"b": Quantity(1, "km")},
    ...        "c": Quantity(3, "degC"),
    ...        "d": {"e": Quantity(2, "s"), "f": Quantity(3, "kJ")}}
    >>> struct = {"a": {"b": "m"}, "d": {"e": "s"}}
    >>> print(extract_sub_structure(src, struct))
    {'a': {'b': Quantity(1, "kilometer")}, 'd': {'e': Quantity(2, "second")}}
    """
    def prepare(name: str, key: str, query: NestedMap[str] | str,
                src: NestedMap[Quantity]) -> NestedMap[Quantity]:
        name = f"{name}.{key}" if name else key
        if isinstance(query, Mapping):
            return {k: prepare(name, k, q, src[key]) for k, q in query.items()}
        try:
            src[key].to(query)
        except DimensionalityError as err:
            err.extra_msg = f" - Error fetching thermo parameter '{name}'."
            raise err from None
        return src[key]

    return {k: prepare("", k, s, source) for k, s in structure.items()}
