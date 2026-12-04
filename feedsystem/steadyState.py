
from turbojet.utils.state import TurboState
from scipy.optimize import brentq
import pandas as pd



class SteadyStateIncompressible:



    def __init__(self, inlet_state: TurboState, line, debug=False):
        self.line = line
        self.inlet_state = inlet_state
        self.states = None



    def _outlet_P(self, mdot) -> float:
        """get outlet P with inlet state and mdot"""


        inlet_state = self.inlet_state
        inlet_state.name = "inlet"

        self.states= []
        self.states.append(inlet_state)


        for _, component in enumerate(self.line):
        


            component.set_inlet(inlet_state, mdot)
            outlet_state = component.get_outlet()

            outlet_state.name = component.name

            self.states.append(outlet_state)

            if outlet_state.P <= 0 :

                return 0

                #raise ValueError("Outlet pressure below 0")

            #print(f"-- Inlet {(inlet_state.P/1e5):2f} bar, Outlet {(outlet_state.P/1e5):2f} bar --")

            inlet_state = outlet_state



        return outlet_state.P


    def solve_mdot(self, req_outlet : float):


        func = lambda mdot: self._outlet_P(mdot) - req_outlet

        # find maximum mdot
        result = brentq(func, 0.0001, 5)

        return result


    def print_result(self):

        if len(self.states) != None :
            rows = []

            for state in self.states:
                rows.append(
                    {
                        "Station":state.name,
                        "Pressure [bar]":state.P/1e5,
                        "Velocity [m/s]":state.c
                    }
                )
            results = pd.DataFrame(rows).set_index("Station")

            print(results.to_string(float_format=lambda value: f"{value:.3f}"))

        
        else:

            raise ValueError("No data to output")



