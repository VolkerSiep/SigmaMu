"""This module implements functionality concerning the numerical handling
of the top model instance."""

# std lib
from collections.abc import Sequence
from copy import deepcopy

# external
from numpy import array, hstack, squeeze, asarray
from casadi import vertcat

# internal
from simu.core.numeric.modelvisitor import (
    fetch_data, fetch_thermo_stores, fetch_store_parameters, fetch_states,
    fetch_residuals, fetch_bounds, fetch_mod_props, fetch_thermo_props)
from simu.core.utilities.quantity import Quantity
from simu.core.utilities.qfunction import QFunction
from simu.core.utilities.structures import (
    flatten_dictionary, unflatten_dictionary)
from simu.core.utilities.types import NestedMap, NestedMutMap, MutMap
from simu.core.model.base import ModelProxy

from .filter import PropertyFilter
from .keys import NHKeys
from .state import StateHandler


class NumericHandler:
    """This class implements the function object describing the top level
    model."""

    def __init__(self, model: ModelProxy, *,
                 property_filter: PropertyFilter | None = None,
                 port_properties: bool = False):
        """Create a numerical wrapper around a given model. This step is to be
        applied to any (top level) model that is to be numerically evaluated
        in any way (for solving, optimization, etc.).

        :param model: The model to be wrapped. This model does not need to be
          square or well-posed. Such details are for the applied solvers to be
          fought with.
        :param property_filter: Larger models produce tens of thousands of
          properties. The house-keeping of those creates overhead internally,
          but also creates clutter for the client code. Applying a filter can
          help to limit the number of exported properties to a manageable level.
        :param port_properties: This parameter determines whether the properties
            of connected materials are also reported from a child model's
            perspective by the name of their ports. This is normally not
            interesting and thus off by default. In a generic front-end however,
            one might like to address a stream not only by its identifier in the
            containing context, but also via the port of a containing sub-model.
        """
        self.options = {
            "port_properties": port_properties
        }
        self.state_handler = StateHandler(model)
        self.model = model
        self._property_filter = property_filter
        # the name vectors of vector arguments
        self.__vec_arg_names: MutMap[Sequence[str]] = {}
        self.__vec_res_names: MutMap[Sequence[str]] = {}

        # the symbolic argument structure
        self.__sym_args: NestedMutMap[Quantity] = self.__collect_arguments()
        # the symbolic result structure
        self.__sym_res: NestedMap[Quantity] = self.__collect_results()
        # the numerical argument structure with initial values
        self.__arguments: MutMap[Quantity] = {}

    @property
    def function(self) -> QFunction:
        """Create a Function object based on currently available argument
        and result structures."""
        return QFunction(self.__sym_args, self.__sym_res, "model")

    @property
    def sym_args(self) -> NestedMap[Quantity]:
        return self.__sym_args

    @property
    def sym_res(self) -> NestedMap[Quantity]:
        return self.__sym_res

    def vector_arg_names(self, key: str) -> Sequence[str]:
        """Return the names for the argument vector of given ``key``"""
        return self.__vec_arg_names[key]

    def vector_res_names(self, key: str) -> Sequence[str]:
        """Return the names for the result vector of given ``key``"""
        return self.__vec_res_names[key]

    @property
    def arguments(self) -> NestedMutMap[Quantity]:
        """The function arguments as numerical values. A DataFlowError is
        thrown, if not all numerical values are known.
        A deep-copy of the structure is provided, so the returned data can be
        altered without side effects.
        """
        if not self.__arguments:
            self.__arguments = self.__collect_argument_values()
        return deepcopy(self.__arguments)

    def export_state(self) -> NestedMutMap[str]:
        """Export the internal state of the model in a hierarchical structure,
        whereas all thermodynamic states are given in :math:`T, p, n`.

        As by the philosophy of the chosen approach, only the thermodynamic
        models know how to obtain their internal state from any :math:`T, p, n`
        specification.

        The returned structure is meant to be easy to store for instance in
        YAML or JSON format, and easy to edit. One can use
        :func:`~simu.parse_quantities_in_struct` to convert the values of the
        data structure into :class:`~simu.Quantity` objects for programmatic
        processing.

        """
        return self.state_handler.get_state()

    def set_property_filter(self, property_filter: PropertyFilter):
        """Set a property filter on the existing instance. This triggers a new
        collection of result symbols

        :param property_filter: The filter object to limit the set of calculated
          properties.
        """
        self._property_filter = property_filter
        self.__sym_res = self.__collect_results()

    def import_state(self, state: NestedMap[str],
                     allow_missing: bool=False, allow_extra: bool = False)\
            -> NestedMap[str]:
        """Imports the state data in terms of :math:`T, p, n` as exported by
        :meth:`export_state`.

        :param state: A nested mapping as returned by :meth:`export_state`,
          containing the two first-level keys ``thermo`` (for thermodynamic
          states) and ``non-canonical`` for non-canonical states.
        :param allow_missing: If true, throw a ``ValueError`` if there are model
          states in the model that are not defined in the given ``state``
          structure.
        :param allow_extra: If false, throw a ``ValueError`` if there are states
          in the given ``state`` structure that are not present in the model.
        :return: A nested mapping of same structure as ``state``, but containing
          states that are not present in the model (value = ``extra``) and
          states that were not given as part of ``state`` (value = ``missing``)
        """
        self.__arguments = {}  # force reread
        return self.state_handler.set_state(state, allow_missing, allow_extra)


    def retain_state(self, state: Sequence[float],
                     parameters: NestedMap[Quantity]):
        """Given a numeric ``state`` vector and the current set of
        ``parameters`` as a nested mapping of quantities, store the values for
        temperature, pressure and molar quantities back into the internal
        representations of the initial thermodynamic states.
        """
        self.__arguments = {}  # force reread
        state_struct = unflatten_dictionary(
            dict(zip(self.__vec_arg_names[NHKeys.STATES], state)))
        self.state_handler.retain_state(state_struct, parameters)


    # def extract_parameters(self, key: str,
    #                        definition: NestedMap[str]) -> Quantity:
    #     """Collect the parameter symbols addressed by the ``definition``
    #     argument, which defines the unit of measurement for each parameter -
    #     as the numerical parameter vector elements must be considered
    #     dimensionless.
    #
    #     .. note::
    #
    #         Unfortunately, we cannot easily allow unit conversion (even
    #         compatible units) at this point, as the parameters are already
    #         independent variables used to build up the symbolic graph.
    #         Well, it can be done by first building the original function,
    #         and then call the function as f(c(x)), where c(x) is the unit
    #         conversion.
    #
    #     These parameter symbols and values are then removed from the original
    #     argument structure and instead added to the vector entry as
    #     dimensionless entities.
    #
    #     :param key: The name to be used for the parameter set
    #     :param definition: The parameters to be extracted
    #     """
    #     def traverse(parameters: NestedMap[str] | str,
    #                  symbols: NestedMutMap[Quantity],
    #                  arguments: NestedMutMap[Quantity]) -> \
    #             tuple[Sequence[str] | None, Sequence[SX] | None, Sequence[float] | None]:
    #         """recursively go through struct, extract and remove both values
    #         and symbols."""
    #         # TODO: What does this method really do? Do I need it? Is it useful?
    #         #   If so, extract this into parameter handler; document better!
    #         #   define return type as type, then only test for None once.
    #         if not isinstance(parameters, Mapping):
    #             return None, None, None
    #
    #         nams, syms, args = [], [], []
    #         for k, value in parameters.items():
    #             n, s, v = traverse(value, symbols[k], arguments[k])
    #             if s is None:
    #                 if symbols[k].units != Unit(value):
    #                     err = "No unit conversion possible for parameter " \
    #                         f"{k}: from {symbols[k].units:~} to {value}."
    #                     raise ValueError(err)
    #                 nams.append(k)
    #                 syms.append(symbols[k].magnitude)
    #                 args.append(arguments[k].magnitude)
    #                 del symbols[k]
    #                 del arguments[k]
    #             else:
    #                 assert n is not None
    #                 assert v is not None
    #                 nams.extend([f"{k}/{n_i}" for n_i in n])
    #                 syms.extend(s)
    #                 args.extend(v)
    #         return nams, syms, args
    #
    #     if key in self.__sym_args[NHKeys.VECTORS]:
    #         msg = f"A parameter vector of name '{key}' is already used."
    #         raise KeyError(msg)
    #
    #     if not self.__arguments:
    #         self.__arguments = self.__collect_argument_values()
    #     nam, sym, arg = traverse(definition, self.__sym_args, self.__arguments)
    #
    #     result = Quantity(vertcat(*sym))
    #     self.__sym_args[NHKeys.VECTORS][key] = result
    #     values = Quantity(arg)
    #     self.__arguments[NHKeys.VECTORS][key] = values
    #     self.__vec_arg_names[key] = nam
    #     return result
    #
    # def collect_properties(self, key: str,
    #                        definition: NestedMap[str]) -> Quantity:
    #     """Collect the property symbols addressed by the ``definition``
    #     argument, which defines the unit of measurement for each property
    #     to be scaled with - as the numerical property vector elements must
    #     be dimensionless."""
    #     def traverse(properties: NestedMap[str],
    #                  symbols: NestedMap[Quantity]) -> \
    #             tuple[Sequence[str] | None, Sequence[SX] | None]:
    #         """Recursively go through property struct, collect symbols, and
    #         convert them into desired units."""
    #         try:
    #             items = properties.items()
    #         except AttributeError:
    #             return None, None
    #
    #         nams, syms = [], []
    #         for k, item in items:
    #             n, s = traverse(item, symbols[k])
    #             if n is None:
    #                 nams.append(k)
    #                 syms.append(symbols[k].to(item).magnitude)
    #             else:
    #                 nams.extend([f"{k}/{n_i}" for n_i in n])
    #                 syms.extend(s)
    #         return nams, syms
    #
    #     if key in self.__sym_res[NHKeys.VECTORS]:
    #         msg = f"A property vector of name '{key}' is already used."
    #         raise KeyError(msg)
    #
    #     nam, sym = traverse(definition, self.__sym_res)
    #
    #     result = Quantity(vertcat(*sym))
    #     self.__sym_res[NHKeys.VECTORS][key] = result
    #     self.__vec_res_names[key] = nam
    #     return result

    def __collect_arguments(self) -> NestedMutMap[Quantity]:
        """Create a structure that has the following arguments, each of them as
        a flat dictionary:

            - Material States
            - Model Parameters
            - Thermodynamic Parameters

        For child models, only the free parameters are collected.
        """
        mod = self.model

        def fetch_material_states(model: ModelProxy) -> NestedMutMap[Quantity]:
            """fetch material states from a specific model"""
            mat_proxy = model.materials
            return {k: m.sym_state for k, m in mat_proxy.handler.items()
                    if k not in mat_proxy}

        def fetch_parameters(model: ModelProxy) -> MutMap[Quantity]:
            """fetch model parameters from a specific model"""
            return dict(model.parameters.free)

        def fetch_store_param(model: ModelProxy) -> NestedMap[Quantity]:
            """fetch thermodynamic parameters from the stores"""
            stores = fetch_thermo_stores(model)
            names = {store.name for store in stores}
            if len(names) < len(stores):
                raise ValueError("When using multiple ThermoPropertyStores, "
                                 "they have to have unique names")
            return {store.name: store.get_all_symbols() for store in stores}

        states_struct = fetch_data(mod, fetch_material_states, "state")
        states = VectorMapper(states_struct)
        self.__vec_arg_names[NHKeys.STATES] = states.keys

        return {
            NHKeys.THERMO_PARAMS: fetch_store_param(mod),
            NHKeys.MODEL_PARAMS: fetch_data(mod, fetch_parameters, "parameter"),
            NHKeys.VECTORS: {
                NHKeys.STATES: states.sym_vector,
            }
        }

    def __collect_results(self) -> NestedMutMap[Quantity]:
        """The result of the function consists of

            - Model Properties
            - Thermodynamic (state) properties
            - Residuals
            - Bounds

        All the data is to be collected from the model and all child model
        proxies.
        """
        def fetch_thermo_properties(proxy: ModelProxy) -> NestedMutMap[Quantity]:
            """fetch properties of materials in a specific model"""
            ports = self.options["port_properties"]
            return fetch_thermo_props(proxy, ports, self._property_filter)

        model = self.model

        residual_structure = fetch_data(
            model,
            lambda x: fetch_residuals(x, True),
            "normalised residual"
        )
        bounds_structure = fetch_data(model, fetch_bounds, "bound")
        residuals = VectorMapper(residual_structure)
        bounds = VectorMapper(bounds_structure)
        self.__vec_res_names[NHKeys.RESIDUALS] = residuals.keys
        self.__vec_res_names[NHKeys.BOUNDS] = bounds.keys
        return {
            NHKeys.MODEL_PROPS:
                fetch_data(model, fetch_mod_props, "model property"),
            NHKeys.THERMO_PROPS:
                fetch_data(model, fetch_thermo_properties, "thermo property"),
            NHKeys.RESIDUALS:
                fetch_data(model, fetch_residuals, "residual"),
            NHKeys.VECTORS: {
                NHKeys.RESIDUALS: residuals.sym_vector,
                NHKeys.BOUNDS: bounds.sym_vector
            }
        }

    def __collect_argument_values(self) -> NestedMutMap[Quantity]:
        """Fetch initial states from materials, parameter values from
        thermo parameter stores, and parameter values from parameter handlers.
        """
        def fetch_parameters(model: ModelProxy) -> MutMap[Quantity]:
            return dict(model.parameters.values)

        states = VectorMapper(fetch_data(self.model, fetch_states, "state"))
        model_param = fetch_data(self.model, fetch_parameters, "parameter")
        thermo_parameters = fetch_store_parameters(self.model)

        return {
            NHKeys.VECTORS: {NHKeys.STATES: states.value_vector},
            NHKeys.MODEL_PARAMS: model_param,
            NHKeys.THERMO_PARAMS: thermo_parameters
        }


class VectorMapper:
    def __init__(self, struct: NestedMap[Quantity]):
        self.flat = flatten_dictionary(struct)
        self.raw = [v.magnitude for v in self.flat.values()]

    @property
    def sym_vector(self) -> Quantity:
        return Quantity(vertcat(*self.raw))

    @property
    def keys(self) -> list[str]:
        return list(self.flat.keys())

    @property
    def value_vector(self) -> Quantity:
        if not self.raw:
            return Quantity(array([]))
        values = hstack([squeeze(asarray(r)) for r in self.raw])
        return Quantity(values)
