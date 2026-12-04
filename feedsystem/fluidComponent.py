from turbojet.utils.state import TurboState
import numpy as np







class SystemComponent:
    def __init__(self,name):
        self.name = name

    def set_inlet(self, state:TurboState, mdot):
        self.inlet_state = state
        self.mdot = mdot # account for velocity change using incomp dynamic pressure 

    def get_outlet(self): # leave implementation up to sub-classes
        pass 


    def get_dP(self,mdot):
        return 0



class Pipe(SystemComponent):
    def __init__(self,Ra,length,diameter):
        super().__init__("pipe")

        self.d = diameter
        self.l = length
        self.relative_roughness= Ra/diameter # e/d



    def get_Re(self):
        return (self.inlet_state.get_rho()*self.d * self.get_c())/self.inlet_state.get_mu() 
    

    def get_f(self):
        """Friction factor"""
        Re = self.get_Re()

        if Re < 2300:
            return 64/Re

        else:
            # Haaland eq
            x = -1.8 * np.log10(((self.relative_roughness)/3.7)**1.11 + 6.9/Re)
            f = (1/x)**2
            return f

    def get_c(self):

       c_out = self.mdot / (
             self.inlet_state.get_rho() * (np.pi*(self.d**2)/4)
             )

       return c_out


    def get_dP(self):
        #print(f"PIPE - C: {self.get_c():.2f}, F: {self.get_f():.2f}")
        # loss
        q = 0.5 * self.inlet_state.get_rho() * self.get_c()**2 # dynamic pressure inside pipe
        dP = -(self.get_f()*self.l*q) / (self.d)


        # bernoulli head
        dP += (0.5 * self.inlet_state.get_rho()* (self.inlet_state.c**2 - self.get_c()**2))

        return  dP


    def get_outlet(self) -> TurboState:
        """incompressible"""

        outlet_state = TurboState(fluid=self.inlet_state.fluid)

        T_outlet = self.inlet_state.T ## this is wrong but ill fix later, shouldn't affect dP calc


        outlet_state.set_static_state(self.inlet_state.P + self.get_dP(), T_outlet, self.get_c(), 0)

        return outlet_state

        


    


class MinorLoss(SystemComponent):
    """Incompressible"""
    def __init__(self,Kl):

        super().__init__('minorloss')
        self.Kl = Kl


    def get_dP(self):
        return - self.inlet_state.get_rho() * self.Kl * (self.inlet_state.c**2)/2

    def get_outlet(self):

        outlet_state = TurboState(fluid=self.inlet_state.fluid)

        T_outlet = self.inlet_state.T ## this is wrong but ill fix in a bit

        outlet_state.set_static_state(self.inlet_state.P+self.get_dP(), T_outlet, self.inlet_state.c, 0)

        return outlet_state

        

class FluidComponent(SystemComponent):
    """Generic components (eg check valves, swagelok elbows etc)"""

    pass


class Valve(SystemComponent):
    """component defined using Cv"""


    def __init__(self,Cv):

        super().__init__('valve')

        self.Kv = Cv / 1.156 # convert to metric units


    def dP(self):
        """implied negative sign"""

        RD = self.inlet_state.get_rho() / 1000 # 1000 is density of water

        Q = 3600 * self.mdot / self.inlet_state.get_rho() # m^3 / hour

        dP_bar = (Q**2 * RD) / self.Kv**2

        return - dP_bar * 1e5 # Pascalsl


    def get_outlet(self):

        outlet_state = TurboState(fluid=self.inlet_state.fluid)
        outlet_state.set_static_state(self.inlet_state.P + self.dP(), self.inlet_state.T, self.inlet_state.c, 0)

        return outlet_state

    

class Orifice(SystemComponent):
    pass




    




