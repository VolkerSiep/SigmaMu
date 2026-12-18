from collections.abc import Callable

from simu.core.model.base import ModelProxy
from simu.core.thermo.parameters import ThermoParameterStore
from simu.core.utilities.quantity import Quantity
from simu.core.utilities.types import NestedMutMap

type CollectorCallback = Callable[[ModelProxy], NestedMutMap[Quantity]]
type TraverserCallback = Callable[[ModelProxy], None]


def fetch_data(model: ModelProxy, callback: CollectorCallback,
               type_name: str) -> NestedMutMap[Quantity]:
    """Drills recursively into child models to collect all data via the
    ``callback`` function. The result is a nested dictionary, such that name
    clashes between child models and parameters are not permitted and raise a
    ``ValueError``.
    """
    def fetch(proxy: ModelProxy, path: list[str]):
        result: NestedMutMap[Quantity] = callback(proxy)
        for name, child in proxy.hierarchy.handler.items():
            if name in result:
                context = ".".join(path)
                msg = f"Child model / {type_name} name clash:" \
                      f"'{name}' in {context}"
                raise ValueError(msg)
            res_i = fetch(child, path + [name])
            if res_i:
                result[name] = res_i
        return result

    return fetch(model, [])


def traverse_models(self, model: ModelProxy, callback: TraverserCallback):
    """Drill recursively into child modules to perform some action."""
    callback(model)
    for proxy in model.hierarchy.handler.values():
        self.traverse_models(proxy, callback)


def fetch_thermo_stores(model: ModelProxy) -> set[ThermoParameterStore]:
    """Collect the super-set of all thermo-stores used by the model and its
    children."""
    result = {m.definition.store
              for m in model.materials.handler.values()}
    for proxy in model.hierarchy.handler.values():
        result |= fetch_thermo_stores(proxy)
    return result