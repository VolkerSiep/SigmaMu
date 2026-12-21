from typing import Any
from collections.abc import Mapping

import numpy as np
from pydantic import BaseModel, ConfigDict, Field, field_validator

from simu.core.model.base import ModelProxy
from simu.core.thermo.state import InitialState
from simu.core.numeric.modelvisitor import fetch_data
from simu.core.utilities.pydantic_types import PTemperature, PPressure, PAmount
from simu.core.utilities.types import Map, NestedMap, NestedMutMap
from simu.core.utilities.quantity import Quantity
from simu.core.utilities.qstructures import quantity_dict_to_strings
from simu.core.utilities.structures import (
    unflatten_dictionary, FLATTEN_SEPARATOR)


class SingleStateDump(BaseModel):
    T: PTemperature
    p: PPressure
    n: Map[PAmount]

    model_config = ConfigDict(arbitrary_types_allowed=True, extra='forbid')


class StateDump(BaseModel):
    thermo: Map[Any]
    non_canonical: Map[Any] | None = Field(default=None)

    @field_validator("thermo", mode="before")
    def validate_thermo(cls, value: Map[Any]) -> Map[Any]:
        def traverse(val) -> Map[Any] | SingleStateDump:
            if set(val.keys()) == {"T", "p", "n"}:
                return SingleStateDump.model_validate(val)
            return {k: traverse(v) for k, v in val.items()}

        result = traverse(value)
        assert not isinstance(result, SingleStateDump)
        return result

    @field_validator("non_canonical", mode="before")
    def validate_non_canonical(cls, value: Map[Any] | None) -> Map[Any]:
        return {} if value is None else value


class StateHandler:
    def __init__(self, model: ModelProxy):
        self.model = model

    def get_state(self):
        def fetch_initial_states(model: ModelProxy) -> NestedMutMap[Quantity]:
            """fetch material states from a specific model"""
            mat_proxy = model.materials
            return {k: m.initial_state.to_dict(m.species)
                    for k, m in mat_proxy.handler.items()
                    if k not in mat_proxy}

        thermo = fetch_data(self.model, fetch_initial_states, "state")
        # TODO: when non-canonical states are implemented, collect them here.

        result = quantity_dict_to_strings(
            {
                "thermo": thermo,
                "non-canonical": {}
            }
        )
        assert not isinstance(result, str)
        return result

    def set_state(
            self, state: NestedMap[str],
            allow_missing: bool=False,
            allow_extra: bool = False
    ) -> NestedMap[str]:

        def traverse(
                model: ModelProxy,
                state_part: NestedMap[SingleStateDump] | SingleStateDump,
                path: str
        ):
            # process local material objects
            all_names = set()
            for name, material in model.materials.handler.items():
                if name in model.materials:
                    continue
                new_path = _make_new_path(path, name)
                all_names.add(name)
                try:
                    new_part = state_part[name]
                except KeyError:
                    if not allow_missing:
                        raise
                    result[new_path] = "missing"
                else:
                    material.initial_state = \
                        InitialState.from_dict(new_part.model_dump(),
                                               material.species)

            # traverse down into model hierarchy
            assert isinstance(state_part, Mapping)
            for name, proxy in model.hierarchy.handler.items():
                all_names.add(name)
                new_path = _make_new_path(path, name)
                new_part = state_part.get(name, {})
                traverse(proxy, new_part, new_path)

            # detect states that are not defined in model
            for name in state_part.keys():
                new_path = _make_new_path(path, name)
                if not name in all_names:
                    if not allow_extra:
                        msg = f"{new_path} not found in model structure"
                        raise KeyError(msg)
                    result[new_path] = "extra"

        result = {}
        state_valid = StateDump.model_validate(state)
        traverse(self.model, state_valid.thermo, "")
        return unflatten_dictionary(result)

    def retain_state(
            self, state_struct: NestedMap[float],
            parameters: NestedMap[Quantity]
    ):

        def fetch_retain_initial_state(
                model: ModelProxy,
                states: NestedMap[float] | float
        ):
            """retain initial states for a specific model"""
            mat_proxy = model.materials
            for k, m in mat_proxy.handler.items():
                if k in mat_proxy:
                    continue
                assert isinstance(states, Mapping)
                states_k = states[k]
                assert isinstance(states_k, Mapping)
                state_part = np.hstack(list(states_k.values()))
                m.retain_initial_state(state_part, parameters)

        def traverse(model: ModelProxy, states: NestedMap[float] | float):
            fetch_retain_initial_state(model, states)
            for name, proxy in model.hierarchy.handler.items():
                assert isinstance(states, Mapping)
                if name in states:
                    traverse(proxy, states[name])

        traverse(self.model, state_struct)
        # todo: if there are non-canonical states, treat them now.



def _make_new_path(path: str, name: str) -> str:
    name = name.replace(FLATTEN_SEPARATOR, rf"\{FLATTEN_SEPARATOR}")
    return name if not path else f"{path}{FLATTEN_SEPARATOR}{name}"
