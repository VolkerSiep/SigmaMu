# internal modules
from simu import SymbolQuantity, base_unit, qvertcat, qsum
from simu.core.utilities.testing import assert_reproduction
from simu.app.thermo.contributions.special import Derivative
from simu.app.thermo.contributions.shift import StandardStateShift

# auxiliary functions
def sym(name: str, units: str) -> SymbolQuantity:
    """Define a scalar symbolic quantity"""
    return SymbolQuantity(name, base_unit(units))


def vec(name: str, size: int, units: str) -> SymbolQuantity:
    """define a vector symbolic quantity"""
    return SymbolQuantity(name, base_unit(units), size)


def test_derivative(species_definitions_ab):
    """Test definition of Derivative contribution"""
    tau = sym("tau", "dimless")
    c = vec("C", 3, "dimless")
    poly = c[0] + (c[1] + c[2] * tau) * tau
    res = {"T": tau, "poly": poly}
    opt = {"y": "poly", "x": "T"}
    deri = Derivative(species_definitions_ab, opt)
    deri.define(res)
    assert_reproduction(str(res["dpoly_dT"]))


def test_shift_standard_state(species_definitions_ab):
    """Test shift of standard state"""
    temp, n, entropy = sym("T", "K"), vec("n", 2, "mol"), sym("S", "J/K")
    mu_ideal = vec("mu_std", 2, "J/mol")
    a = SymbolQuantity("a", "J/mol/K") * temp
    x = n / qsum(n)
    dmu = qvertcat(x[1] * x[1], x[0] * x[0]) * a
    res = {
        "T": temp, "n": n, "mu_ideal": mu_ideal,
        "mu": mu_ideal + dmu, "S": entropy
    }

    options = {"target": ["B"], "std_species": ["A"]}
    shift = StandardStateShift(species_definitions_ab, options)
    shift.define(res)
    result = {n: str(res[n].m) for n in ["S", "mu"]}
    assert_reproduction(result)
