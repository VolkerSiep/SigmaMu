from collections.abc import Callable

from simu.core.model.base import ModelProxy
from simu.core.thermo.parameters import ThermoParameterStore
from simu.core.numeric.filter import PropertyFilter
from simu.core.utilities.quantity import Quantity
from simu.core.utilities.types import MutMap, NestedMap, NestedMutMap
from simu.core.utilities.errors import DataFlowError

type CollectorCallback = Callable[[ModelProxy], NestedMutMap[Quantity]]
type TraverserCallback = Callable[[ModelProxy], None]


def fetch_data(
        model: ModelProxy,
        callback: CollectorCallback,
        type_name: str
) -> NestedMutMap[Quantity]:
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


def fetch_store_parameters(model: ModelProxy) -> NestedMap[Quantity]:
    """fetch thermodynamic parameter values from the thermo stores"""
    stores = fetch_thermo_stores(model)
    names = {store.name for store in stores}
    if len(names) < len(stores):
        raise ValueError(
            "When using multiple ThermoPropertyStores, "
            "they have to have unique names"
            )
    return {store.name: store.get_all_values() for store in stores}


def fetch_states(model: ModelProxy) -> NestedMutMap[Quantity]:
    """Fetch the initial state variables from the materials of a
    specific model"""
    result = {}
    mat_proxy = model.materials
    for k, m in mat_proxy.handler.items():
        if k in mat_proxy:
            continue  # this is a connected port, don't collect twice

        init = m.initial_state
        frame = m.definition.frame
        param_struct = frame.parameter_structure
        try:
            params = m.definition.store.get_values(param_struct)
        except KeyError:
            msg = "Missing values for thermodynamic parameters"
            raise DataFlowError(msg)
        state = frame.initial_state(init, params)
        # TODO: can I ask for proper state names from  frame?
        #  to do this, I had to get it from StateDefinition and add
        #  query functionality there.
        dic = {f"x_{i:03d}": Quantity(x) for i, x in enumerate(state)}
        result[k] = dic
    return result


def fetch_residuals(
        model: ModelProxy,
        normed: bool = False
) -> NestedMutMap[Quantity]:
    """fetch residuals from a specific model"""

    def extract(entity):
        if normed:
            return (entity.value / entity.tolerance).to("")
        return entity.value

    # find residuals of materials
    mat_proxy = model.materials
    res = {k: m.residuals(normed) for k, m in mat_proxy.handler.items()
           if k not in mat_proxy}
    # add residuals of model (detect name clashes)
    clash = set(res.keys()) & set(model.residuals.keys())
    if clash:
        clash = ", ".join(clash)
        msg = f"Name clash of residuals and child modules: {clash}"
        raise ValueError(msg)

    res.update({k: extract(v) for k, v in model.residuals.items()})
    return res


def fetch_bounds(model: ModelProxy) -> NestedMutMap[Quantity]:
    mat_proxy = model.materials
    res = {k: m.bounds for k, m in mat_proxy.handler.items()
           if k not in mat_proxy}
    clash = set(res.keys()) & set(model.bounds.keys())
    if clash:
        clash = ", ".join(clash)
        msg = f"Name clash of bounds and child modules: {clash}"
        raise ValueError(msg)
    res.update(model.bounds.items())
    return res


def fetch_mod_props(model: ModelProxy) -> MutMap[Quantity]:
    """fetch model properties from a specific model"""
    return dict(model.properties.items())


def fetch_thermo_props(
        model: ModelProxy, ports: bool,
        property_filter: PropertyFilter | None
) -> NestedMutMap[Quantity]:
    """fetch properties of materials in a specific model"""
    mat_proxy = model.materials
    f = (lambda x: x) if property_filter is None else property_filter.filter
    # below does not strictly return a mutable mapping. I need to decide whether
    # I should deepcopy the structure to assure that.
    # Alternatively, why do I allow mutating the results? It's worth tracking
    # where this is practically required.
    return {k: f(v) for k, v in mat_proxy.handler.items()
            if ports or k not in mat_proxy}