import CoolProp.CoolProp as cp
import numpy as np
from .logging import log


class TurboState:
    """
    Turbomachinery state object to make function arg passing easy
    """

    def __init__(self, name='GenericState', fluid='air'):
        self.name = name
        self.fluid = fluid
        self.P = None
        self.T = None
        self.c = None
        self.alpha = None


    def set_static_state(self,P, T, c, alpha):
        """
        Parameters
        ----------
        P : float
            Pressure [Pa].
        T : float
            Temperature [K].
        c : float
            Absolute velocity
        alpha : float
            Angle to meridional flow direction [rad].
        """

        self.P = P
        self.T = T
        self.c = c
        self.alpha = alpha

    # probably add some checks here to make sure that the state is good


    def set_stagnation_state(self,P0,T0, c, alpha):


        S0 = cp.PropsSI('S','P',P0,'T',T0,self.fluid)
        H0 = cp.PropsSI('H','P',P0,'T',T0,self.fluid)

        h = H0 - 0.5*(c**2)
        self.P = cp.PropsSI('P','S',S0,'h',h,self.fluid)
        self.c = c
        self.alpha = alpha

    def log(self):
        print(f"TurboState -- {self.name}")

    def get_M(self):
        return self.c / cp.PropsSI('A','P',self.P,'T',self.T, self.fluid)

    def get_h(self):
        return cp.PropsSI('H','P',self.P,'T',self.T, self.fluid)

    def get_h0(self):
        return self.get_h() + 0.5 * self.c**2

    def get_s(self):
        return cp.PropsSI('S','P',self.P,'T',self.T, self.fluid)
    
    def get_Cp(self):
        return cp.PropsSI('CP0MASS','P',self.P,'T',self.T,self.fluid)

    def get_R(self):
        return (
            cp.PropsSI('GAS_CONSTANT',self.fluid) 
            / cp.PropsSI('MOLAR_MASS',self.fluid)
        )

    def get_Cv(self):
        return self.get_Cp() - self.get_R()

    def get_gamma(self):
        return self.get_Cp()/self.get_Cv()

    def get_P0(self):
        return cp.PropsSI('P','H',self.get_h0(),'S',self.get_s(),self.fluid)

  
    def get_T0(self):
        return cp.PropsSI('T','H',self.get_h0(), 'S', self.get_s(), self.fluid)



    def get_rho(self):
        return cp.PropsSI('D','P',self.P,'T',self.T, self.fluid)

    def get_rho0(self):
        return cp.PropsSI('D','H',self.get_h0(), 'S',self.get_s(), self.fluid)
    
    def get_a0(self):
        """stagnation speed of sound"""

        return cp.PropsSI('A','H',self.get_h0(),'S',self.get_s(),self.fluid)

    def get_mu(self):
        """dynamic viscosity"""

        return cp.PropsSI('V','P',self.P,'T',self.T, self.fluid)
    
    
def solve_inlet_state(P0,T0,mdot,A,alpha=0,fluid='air',tol=1e-6,max_iter=100):
    
    h0 = cp.PropsSI('H','P',P0,'T',T0,fluid)
    s0 = cp.PropsSI('S','P',P0,'T',T0,fluid)

    initial_c = 50

    c = initial_c

    converged = False
    for _ in range(max_iter):
        h = h0- (c**2)/2
        rho = cp.PropsSI('D','H',h,'S',s0,fluid)
        cm = mdot/(rho*A)
        new_c = cm/(np.sin(alpha))

        if (abs(new_c-c) < tol):
            converged = True
            break

        c = new_c

    if converged == False:
        raise ValueError(f"Velocity calculation did not converge")


    # define state

    P = cp.PropsSI('P','H',h,'S',s0, fluid)
    T = cp.PropsSI('T','H',h,'S',s0, fluid)
    

    state = TurboState(fluid=fluid)
    state.set_static_state(P,T,c,alpha)

    return state









    

# define a standard atmosphere state
standard_atmosphere = TurboState('Standard Atm')
standard_atmosphere.set_static_state(P=1e5, T=293, c=0, alpha = 0)
