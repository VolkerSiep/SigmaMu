from simu.core.thermo.state import StateDefinition, registered_state
from simu.core.utilities.quantity import Quantity, base_magnitude, base_unit
from simu.core.utilities.types import MutMap


@registered_state
class HelmholtzState(StateDefinition):
    """This definition interprets the state as being temperature, volume,
    and mole numbers. Accordingly, it defines:

    ======== ============================
    Property Description
    ======== ============================
    ``T``    Temperature
    ``V``    Volume
    ``n``    Mole vector
    ======== ============================
    """
    def prepare(self, result: MutMap[Quantity], flow: bool = False):
        state = result["_state"].magnitude
        magnitudes = {
            "T": state[0],
            "V": state[1],
            "n": state[2:]
        }
        s = "/s" if flow else ""
        for name, unit in [("T", "K"), ("V", f"m**3{s}"), ("n", f"mol{s}")]:
            result[name] = Quantity(magnitudes[name], base_unit(unit))

    def reverse(self, state):
        return [base_magnitude(state.temperature), None] + \
            list(base_magnitude(state.mol_vector))

    def declare_vector_keys(self, species):
        return {"n": list(species.keys())}


@registered_state
class GibbsState(StateDefinition):
    """This definition interprets the state as being temperature, pressure,
    and mole numbers. Accordingly, it defines:

    ======== ============================
    Property Description
    ======== ============================
    ``T``    Temperature
    ``p``    Pressure
    ``n``    Mole vector
    ======== ============================
    """
    def prepare(self, result: MutMap[Quantity], flow: bool = False):
        state = result["_state"].magnitude
        magnitudes = {
            "T": state[0],
            "p": state[1],
            "n": state[2:]
        }
        q_unit = "mol/s" if flow else "mol"
        for name, unit in [("T", "K"), ("p", "Pa"), ("n", q_unit)]:
            result[name] = Quantity(magnitudes[name], base_unit(unit))

    def reverse(self, state):
        return [
            base_magnitude(state.temperature),
            base_magnitude(state.pressure)
        ] + list(base_magnitude(state.mol_vector))

    def declare_vector_keys(self, species):
        return {"n": list(species.keys())}
