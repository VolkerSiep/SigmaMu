from collections.abc import Sequence, Iterator, Mapping

from ..utilities.quantity import Quantity, SymbolQuantity
from ..utilities.structures import ReadOnlyMap
from ..utilities.qstructures import QuantityDict
from ..utilities.types import MutMap

type QtyObject = Quantity | QuantityDict


class VariableProxy(ReadOnlyMap[Quantity | QuantityDict]):
    def __init__(self):
        super().__init__()
        self._values: MutMap[QtyObject] = {}

    def get_initial_value(self, item: str) -> QtyObject:
        return self._values[item]


class VariableHandler(VariableProxy):
    r"""Variables represent additional unknowns in the equation system, which
    are not introduced as thermodynamic states of materials. Typically, these
    can be for instance

    - Unknowns in implicit constitutive equations.
    - Flux variables of material or heat in irreversible transport processes
    - Unknowns in shortcut calculations, such as intermediate temperatures in
      a multi-layered heat transfer problem.

    Overly use of these variables in *classical* process modeling is a red flag,
    because a wide range of process models is with advantage naturally expressed
    solely by explicit expressions in terms of *canonical* (thermodynamic state)
    variables.

    A textbook example for proper use is the Colebrook & White equation for
    calculating the friction factor of liquids inside a tube:

    .. math::

        x = 2\,\log_{10} \left (
            \frac{\varepsilon}{3.7\,d_h} + \frac{2.51\,x}{\mathrm{Re}}
        \right ) \quad\text{with}\quad x = \frac1{\sqrt{f}}

    .. note::

        Thermodynamically introduced (via materials) free variables ...


    """
    def define(
            self, name: str,
            initial_value: float,
            unit: str
    ) -> Quantity:
        if name in self._entries:
            raise KeyError(f"Variable '{name}' already defined")
        result = self._entries[name] = SymbolQuantity(name, unit)
        self._values[name] = Quantity(initial_value, unit)
        return result

    def define_mapping(
            self, name: str,
            sub_keys: Sequence[str],
            initial_values: Sequence[Quantity],
            unit: str
    ) -> QuantityDict:
        if name in self._entries:
            raise KeyError(f"Variable '{name}' already defined")
        symbols = SymbolQuantity(name, unit, sub_keys)
        result = QuantityDict.from_vector_quantity(symbols, sub_keys)
        self._entries[name] = result
        self._values[name] = QuantityDict({
            k: Quantity(v, unit) for k, v in zip(sub_keys, initial_values)
        })
        return result

    def __enter__(self): return self
    def __exit__(self, exc_type, exc_val, exc_tb): return
    def create_proxy(self) -> VariableProxy: return self
