from simu import NumericHandler, SimulationSolver, Quantity, NHKeys, print_nested_mapping
from simu.app.numeric import ExclusionFilter
from process import SteamGeneration


def main():
    excluded_properties = "A G Mw S U m mu mw n w x".split()
    filter_ = ExclusionFilter(excluded_properties)
    numeric = NumericHandler(SteamGeneration.top(), property_filter=filter_)
    solver = SimulationSolver(numeric)
    result = solver.solve()
    print_result(result)
    print()

    temp = Quantity(35, "degC")
    path = [NHKeys.MODEL_PARAMS, "condenser", "temperature"]
    solver.model_parameters.set_by_path(path, temp)
    result = solver.solve()
    print_result(result)


def print_result(result):
    props = result.properties  # this line evaluates the non-filtered properties
    print("Stream properties:")
    print_nested_mapping(props[NHKeys.THERMO_PROPS], fmt=".5g~P")
    print()
    print("Model properties:")
    print_nested_mapping(props[NHKeys.MODEL_PROPS], fmt=".5g~P")


if __name__ == '__main__':
    main()

