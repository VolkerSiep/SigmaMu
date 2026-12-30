from simu import NumericHandler, analyse_system
from simu.examples.steam_system.process import SteamGeneration

class FaultySteamGeneration(SteamGeneration):
    def interface(self):
        super().interface()
        self.pad("T_boiler", 310, "degC")

    def define(self):
        super().define()
        s5 = self.materials["s5"]
        self.ra("T_s5", self.pa["T_boiler"] - s5["T"], "K")


def main():
    numeric = NumericHandler(SteamGeneration.top())
    analysis = analyse_system(numeric)
    print(f"Nullity of Residuals for original model: {analysis.residual_nullity}")

    numeric = NumericHandler(FaultySteamGeneration.top())
    analysis = analyse_system(numeric)
    print(f"Nullity of Residuals for faulty model: {analysis.residual_nullity}")
    print("Dependent residuals")


if __name__ == "__main__":
    main()