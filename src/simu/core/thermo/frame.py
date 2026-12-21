# -*- coding: utf-8 -*-
"""
This module defines the :class:`~simu.ThermoFrame` and the
:class:`~simu.ThermoFactory` classes, of which the latter one is a factory for
the former.

:class:`~simu.ThermoFrame` objects represent thermodynamic models as state
function objects, calculating thermochemical properties as function of their
state and the model parameters.
"""
# stdlib modules
from typing import Type, Any
from collections.abc import Sequence, Mapping
from logging import getLogger

# external modules
import casadi as cas

# internal modules
from ..solver.thermostate import refine_initial_state
from ..utilities.quantity import (
    Quantity, SymbolQuantity, extract_units_dictionary
)
from ..utilities.qfunction import QFunction
from ..utilities.qstructures import ParameterDictionary
from ..utilities.types import NestedMap, Map, MutMap

from .contribution import ThermoContribution
from .state import StateDefinition, InitialState
from .species import SpeciesDefinition


ThermoContributionDict = Map[tuple[Type[ThermoContribution], Any]]
"""
A dictionary whose keys are the names of the contributions, and the values are
tuples of the belonging classes and the options belonging to the definition.
An example could be:

.. code-block::

    contributions = {
        "LinearHeatCapacity": (LinearHeatCapacity, {}),
        ...
        "MixingRule_A": (NonSymmetricMixingRule, {"target": "_ceos_a"}
    } 
    
This kind of structure is used to define the sequence of contributions in a 
:class:`~simu.ThermoFrame` object. Here, the class ``LinearHeatCapacity`` is
defined  straight forward with no options. For the mixing rule of the ``A`` 
contribution, called ``MixingRule_A``, it uses the ``NonSymmetricMixingRule``
class,  configured with ``ceos_a`` being the ``target``.

It is up to each individual :class:`~simu.ThermoContribution` implementation to
support and document their set of options.
"""

logger = getLogger(__name__)


class ThermoFrame:
    """This class represents the thermodynamic model, which defines a
    Function object :class:`~simu.QFunction` of the state vector and the
    parameter vector, and calculates a set of thermodynamic properties.

    The object should not be constructed via the class constructor by
    client code, but created by the :meth:`~simu.ThermoFactory.create_frame`
    method that handles the house-keeping of contribution classes.
    """

    def __init__(
            self, species: Map[SpeciesDefinition],
            state_definition: StateDefinition,
            contributions: ThermoContributionDict
    ):
        """This constructor establishes a thermo frame function object
        with given species and contributions.
        """
        # need to instantiate the contributions
        contribs: Map[ThermoContribution] = {
            name: cls_(species, options)
            for name, (cls_, options) in contributions.items()
        }
        self.__species: Map[SpeciesDefinition] = species
        self.__vectors: MutMap[Sequence[str]] = {}

        def create_function(flow: bool = False):
            """Build up the result dictionary and define function"""
            params: MutMap[ParameterDictionary] = {}
            # define thermodynamic state (th, mc, [ch])
            state = SymbolQuantity("x", "dimless", len(species) + 2)
            # call the contributions; build up result dictionary
            result = {"_state": state}
            bounds = {}
            residuals = {}
            normed_residuals = {}
            state_definition.prepare(result, flow)
            self.__vectors.update(state_definition.declare_vector_keys(species))
            for name, c in contribs.items():
                logger.debug(f"Defining contribution '{name}'")
                c.reset()
                c.define(result)
                if c.vectors:
                    self.__vectors.update(c.vectors)
                if c.bounds:
                    bounds[name] = c.bounds
                if c.parameters:
                    params[name] = c.parameters
                if c.residuals:
                    residuals[name] = {
                        k: v.value for k, v in c.residuals.items()}
                    normed_residuals[name] = {
                        k: (v.value / v.tolerance).to("")
                        for k, v in c.residuals.items()}
            # create function
            args = {"state": state, "parameters": params}
            res = {"props": result, "bounds": bounds,
                   "residuals": residuals, "normed_residuals": normed_residuals}
            return QFunction(args, res, "thermo_frame"), params

        self.__function, parameters = create_function(flow=False)
        function, _ = create_function(flow=True)

        self.__res_units = {
            False: self.__function.res_units,
            True: function.res_units
        }

        self.__contributions: Map[ThermoContribution] = contribs
        self.__state_definition: StateDefinition = state_definition
        units = extract_units_dictionary(parameters)
        assert isinstance(units, Mapping)
        self.__param_struct: NestedMap[str] = units

    def __call__(
            self, state: cas.SX | Sequence[float],
            parameters: NestedMap[Quantity],
            flow: bool = False
    ) -> NestedMap[Quantity]:
        """Shortcut operator to call to the underlying function object.

        Call operator for symbolic evaluation with `CasADi`_ ``SX`` based
        quantities to become part of a larger functional.

        :param state: A `CasADi`_ ``SX`` object,
          representing the thermodynamic state of the model.

        :param parameters: A nested dictionary with string keys and
          :class:`~simu.Quantity` leaves. Depending on the application, these
          quantities hold float or ``SX`` type magnitudes.

        :return: A list of property collections, representing the thermodynamic
          properties, in the structure as defined by :attr:`property_structure`.

        Depending on the ``flow`` parameter, extensive properties will be
        returned as flow quantities, such as ``W`` or ``mol/s`` or as stagnant
        state properties, such as ``J`` or ``mol``.
        """
        self.__function.res_units = self.__res_units[flow]
        return self.__function({
            "state": Quantity(state),
            "parameters": parameters
        })

    def evaluate(
            self, state: Sequence[float],
            parameters: NestedMap[Quantity],
            flow: bool = False
    ) -> NestedMap[Quantity]:
        """The function call can be a stand-alone evaluation of the
        thermodynamic model, given floating point quantities for the state and
        the parameters. Parameters are alike :meth:`__call__`, but must be
        numeric, as the result is converted into numpy arrays with squeezed
        dimensions (to avoid 2D arrays with one second dimension as returned by
        casadi (Matlab style).
        """
        self.__function.res_units = self.__res_units[flow]
        return self.__function.evaluate({
            "state": Quantity(state),
            "parameters": parameters
        })


    @property
    def species(self) -> Sequence[str]:
        """Returns a list of species names"""
        return list(self.__species.keys())

    @property
    def species_definitions(self) -> Map[SpeciesDefinition]:
        """Return the map of species definitions"""
        return self.__species

    @property
    def vector_keys(self) -> Map[Sequence[str]]:
        """Return the index keys for the registered vector properties.
        For a standard model, there should at least be entries for ``n`` and
        ``mu``."""
        return self.__vectors

    @property
    def property_structure(self) -> NestedMap[str]:
        """Returns a recursive structure properties, defining the calculated
        properties, bounds, and residuals as follows:

        .. code-block::

            {"props": ...,
             "bounds": ...,
             "residuals": ...,
             "normed_residuals": ...
             }

         The ``props`` sub-structure represents all calculated properties.
         The ``bounds`` sub-structure contains all bounds, represented as
           variables that need to be truly positive.
         The ``residuals`` structure contains the residuals in their given
           unit, while the ``normed_residuals`` structure contains the
           dimensionless ratios of residual values and tolerances.
         """
        return self.__function.result_structure

    @property
    def parameter_structure(self) -> NestedMap[str]:
        """This property is to aid the process of parametrizing a model.
        It returns the structure of all required model parameters. Initially,
        the returned object contains units of measurements that must be
        replaced with actual quantities (symbolic or not) before the
        function (:meth:`__call__`) or :meth:`initial_state` can be called .
        For the latter, float quantities have to be provided to the parameter
        object.
        """
        return self.__param_struct

    def create_symbol_state(self) -> cas.SX:
        """Create a symbol state that can be used to call the object functional
        symbolically."""
        return cas.SX.sym("x", len(self.__species) + 2)

    def initial_state(
            self, state: InitialState,
            parameters: NestedMap[Quantity]
    ) -> Sequence[float]:
        """Return the state for given temperature, pressure and molar
        quantities - at given parameter set.

        This method queries all contributions top-down for an implementation
        of the initialize method. If not overwritten by any (and thus returning
        a state), the model is expected to be in Gibbs coordinates already,
        and (T, p, n) is the initial state.

        For non-Gibbs coordinates, the method refines the initial state
        estimate by the contribution by iteration. The given initial state is
        supposed to be sufficiently accurate to allow finding the solution.
        """
        st_def = self.__state_definition
        state_flat: Sequence[float | None] = st_def.reverse(state)
        if None not in state_flat:  # trivial case, Gibbs coordinates
            return state_flat

        # define the state, replacing non-explicitly given values with nan
        new_state = [float("NaN") if x is None else float(x) for x in state_flat]
        # calculate all properties ... accept NaNs, by calling own function
        properties = self.evaluate(new_state, parameters)["props"]

        def find_initial_state_from_contributions():
            """start from top and call contributions to try to initialize,
            based on results that might contain NaNs
            (if they depend on non-given state parts)."""
            for cont in reversed(list(self.__contributions.values())):
                result = cont.initial_state(state, properties)
                if result:
                    return list(map(float, result))
            msg = "No initialisation found for non-Gibbs surface"
            raise NotImplementedError(msg)

        state_estimate = find_initial_state_from_contributions()
        return refine_initial_state(self, parameters, state, state_estimate)
