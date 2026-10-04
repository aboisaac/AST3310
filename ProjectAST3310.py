# 2 energy output from everything

import numpy as np
import matplotlib.pyplot as plt



class Stellar:
    def __init__(self):
        #I define the mass of the elements in atomic units
        self.e = 5.48579909065e-4
        self.nu = 7.518e-11
        self.D2 = 2.0141017926

        self.He3 = 3.016029
        self.He4 = 4.002603
        self.H1 = 1.007825
        self.Be7 = 7.01692871
        self.Be8 = 8.00530510
        self.Li7 = 7.0160034366
        self.B8 = 8.0246073

        self.C12 = 12.000000
        self.C13 = 13.003355
        self.N13 = 13.00573861
        self.N14 = 14.003074
        self.N15 = 15.000109
        self.O15 = 15.003065
        
        #I define the important temperatures we will use
        self.T9 = 1.57e7/10**9  # K
        self.T9prime = 10**8/10**9
        self.T9_m = self.T9/(1 + 4.95 * 10**(-2) * self.T9)
        self.T9_mm = self.T9/(1+0.759*self.T9)
        
        
        self.c = 299792458  # speed of light m/s
        self.convert_kg = 1.6605402*10**-27  # converts from atomic mass to kg,  kg/u 
        
        self.J_and_MeV_converter = (1.60217*10**-13)
        
        self.rho = 1.62e5  # kg*m**-3
        self.kb = 1.380649 * 10**(-23)  # m2 kg s-2 K-1
        self.mp = 1.6726e-27  # kg
        self.mu = 1.6605e-27  # kg
        
        #The mass fractions of elements
        self.X = 0.7
        self.Y = 0.29
        self.Y_He_3 = 10**-10
        self.Z_Li = 10**-7
        self.Z_Be = 10**-7
        self.Z_N = 10**-11
        
        #electron-charge, Plancks constant, and permittivity
        self.e_c = 1.60217663e-19
        self.h = 6.626e-34
        self.epsilon_0 = 8.854187817e-12

    # We make a function for the equation of mass and energy
    def delta_E(self, m_inn, m_out):
        delta_m = (m_inn-m_out)*self.convert_kg 
        E = delta_m*self.c**2
        return E/self.J_and_MeV_converter

    def percentage(self, E_r, E_v):
        return ((E_r+E_v) - E_v)/(E_r+E_v)

   

    def Nalambda_convert_to_rate(self, T9):
        T9_m = T9/(1 + 4.95 * 10**(-2) * T9)
        T9_mm = T9/(1+0.759*T9)
        #Nuclear reaction rates
        NAλpp = 4.01e-15 * T9**(-2/3)*np.exp(-3.380*T9**(-1/3)) * \
            (1+0.123*T9**(1/3) + 1.09*T9**(2/3) + 0.938*T9)
        NAλ33 = 6.04*10**10 * T9**(-2/3)*np.exp(-12.276*T9**(-1/3))*(
            1+0.034*T9**(1/3)-0.522*T9**(2/3)-0.124*T9+0.353*T9**(4/3)+0.213*T9**(5/3))
        NAλ34 = 5.61*10**6*T9_m**(5/6) * T9**(-3/2) * \
            np.exp(-12.826*T9_m**(-1/3))
        NAλe7 = 1.34*10**-10 * T9**(-1/2) * (1-0.537*T9**(1/3)+3.86 *
                                             T9**(2/3) + 0.0027*T9**-1 * np.exp(2.515*10**(-3) * T9**-1))
        NAλ_17 = 1.096 * 10**9 * T9**(-2/3)*np.exp(-8.472*T9**(-1/3)) - 4.830*10**(8) * T9_mm**(
            5/6)*T9**(-3/2)*np.exp(-8.472*ix.T9_mm**(-1/3)) + 1.06*10**(10) * T9**(-3/2) * np.exp(-30.442*T9**(-1))
        NAλ17 = 3.11*10**(5) * T9**(-2/3)*np.exp(-10.262*T9**(-1/3)) + \
            2.53*10**3 * T9**(-3/2)*np.exp(-7.306*T9**(-1))
        NAλp14 = 4.90 * 10**(7) * T9**(-2/3) * np.exp(-15.228*T9**(-1/3)-0.092*T9**2)*(1+0.027*T9**(1/3)-0.778*T9**(2/3) - 0.149 *
                                                                                       T9+0.261*T9**(4/3) + 0.127*T9**(5/3)) + 2.37*10**3 * T9**(-3/2)*np.exp(-3.011*T9**-1) + 2.19*10**4*np.exp(-12.53*T9**-1)
        Nalambda_list = [NAλpp, NAλ33, NAλ34, NAλe7, NAλ_17, NAλ17, NAλp14]
        lambda_list = []
        
        #The nuclear reaction rates are converted to rates
        #Divide by Avogadro's constant and convert cm**3 to m**3
        for Nalam in Nalambda_list:
            lambdas = float(Nalam*10**-6/6.0221408e23)
            lambda_list.append(lambdas)
        return lambda_list
    
    #I define the reaction rate per unit mass
    def rate(self, mass_fraction, nuclei, lam):
        r = lam*ix.rho**2 * mass_fraction / (nuclei*ix.mu**2)
        return r

    def relative_energy(self, inp, tot):
        return (inp/tot) 

    def gamow_peak(self, E, Z_i, Z_k, T, m1, m2):
        m = m1*m2 / (m1+m2)
        E_G = 0.5*m*(Z_i*Z_k*np.pi*self.e_c**2 / (self.epsilon_0*self.h))**2
        f = np.exp(-E/(self.kb*T)-np.sqrt(E_G/E))
        return f


# We use the function above
# All PP
ix = Stellar() 
p1 = ix.delta_E(ix.H1+ix.H1, ix.D2+2*ix.e) + 1.022 - 0.265
p2 = ix.delta_E(ix.D2+ix.H1, ix.He3)
# PP1
p3 = ix.delta_E(2*ix.He3, ix.He4 + 2*ix.H1)
# PP2 and 3
p4 = ix.delta_E(ix.He3 + ix.He4, ix.Be7)
# PP2
p5 = ix.delta_E(ix.Be7, ix.Li7) - 0.815
p6 = ix.delta_E(ix.Li7 + ix.H1, 2 * ix.He4)
# PP3
p7 = ix.delta_E(ix.Be7 + ix.H1, ix.B8)
p8 = ix.delta_E(ix.B8, ix.Be8+2*ix.e+ix.nu) + 1.022-6.711  # MeV
p9 = ix.delta_E(ix.Be8, 2*ix.He4)


print(
    f" Energy released Q'[MeV] PP-reactions {p1:.2},{p2:.2},{p3:.2f},{p4:.2f},{p5:.2f},{p6:.2f},{p7:.2f},{p8:.2f}")


# CNO-cycle

c1 = ix.delta_E(ix.C12+ix.H1, ix.N13)
c2 = ix.delta_E(ix.N13, ix.C13+2*ix.e+ix.nu) + 1.022-0.707  # MeV
c3 = ix.delta_E(ix.C13+ix.H1, ix.N14)
c4 = ix.delta_E(ix.N14+ix.H1, ix.O15)
c5 = ix.delta_E(ix.O15, ix.N15 + 2*ix.e+ix.nu) + 1.022-0.997  # MeV
c6 = ix.delta_E(ix.N15+ix.H1, ix.C12+ix.He4)
print(
    f"Energy released Q'[MeV] CNO-reactions {c1:.2f},{c2:.2f},{c3:.2f},{c4:.2f},{c5:.2f},{c6:.2f}")


#Finding percentage of energy lost due to neutrinos
# All PP

neu1 = ix.percentage(1.177, 0.265) * 100
neu2 = ix.percentage(0.049, 0.815) * 100
neu3 = ix.percentage(11.270, 6.711) * 100

# CNO
neu4 = ix.percentage(1.513, 0.707) * 100
neu5 = ix.percentage(1.757, 0.997) * 100

print(
    f"Percentage of energy lost to neutrinos per produced deutrium {neu1:.2f},{neu2:.2f},{neu3:.2f},{neu4:.2f},{neu5:.2f}")


# Finding the reaction rates
rpp = ix.rate(ix.X**2, 2, ix.Nalambda_convert_to_rate(ix.T9)[0])
r33 = ix.rate(ix.Y_He_3**2, 18, ix.Nalambda_convert_to_rate(ix.T9)[1])
r34 = ix.rate(ix.Y*ix.Y_He_3, 12, ix.Nalambda_convert_to_rate(ix.T9)[2])
re7 = ix.rate(ix.Z_Be*(1+ix.X), 14, ix.Nalambda_convert_to_rate(ix.T9)[3])
r17_ = ix.rate(ix.X*ix.Z_Li, 7, ix.Nalambda_convert_to_rate(ix.T9)[4])
r17 = ix.rate(ix.X*ix.Z_Be, 7, ix.Nalambda_convert_to_rate(ix.T9)[5])
rp14 = ix.rate(ix.X*ix.Z_N, 14, ix.Nalambda_convert_to_rate(ix.T9)[6])

#if-tests to see where we need rate-balancing
if rpp > (r33 + r34):
    print(" rpp > ( r33 + r34) is true")
else:
    print("rpp > ( r33 + r34) is false")

if r34 > (re7 + r17):
    print("r34 > (re7 + r17) is true")
else:
    print("r34 > (re7 + r17) is false")

if r34 > (r17_+re7):
    print("r34 > (r17_+re7) is true")
else:
    print("r34 > (r17_+re7)is false")


Re7 = (r34)/(re7+r17)
new_re7 = Re7 * re7
new_r17 = Re7 * r17
R_17_ = r34/(re7+r17_)
new_r17_ = r17_*R_17_

sanity_test1 = rpp*(p1+p2) * ix.J_and_MeV_converter
sanity_test2 = r33 * p3 * ix.J_and_MeV_converter
sanity_test3 = r34*p4*ix.J_and_MeV_converter
# we put in value from the table 3.3 to get a close value
sanity_test4 = new_re7 * 0.049*ix.J_and_MeV_converter
sanity_test5 = new_r17_*p6 * ix.J_and_MeV_converter
sanity_test6 = new_r17*((0.137+11.270+0.092) *
                        ix.J_and_MeV_converter + 2.14e-37*ix.c**2)
sanity_test7 = rp14 * (c1+c2+c3+c4+c5+c6)*ix.J_and_MeV_converter
sanity_values = [sanity_test1, sanity_test2, sanity_test3,
                 sanity_test4, sanity_test5, sanity_test6, sanity_test7]


# We make sure that the relative error is below 0.01
target_values = [4.05e2, 8.69e-9, 4.87e-5, 1.50e-6, 5.3e-4, 1.64e-6, 9.18e-8]

switch_button = True #Change to False to turn off the sanity check
if switch_button:
    for targ, san in zip(target_values, sanity_values):
        rel = abs(targ-san)/targ
        if rel < 0.01:  
            print(
            f"expected values {targ:.4e}, calculated values {san:.4e}, relative error {rel:.5f} PASSED")
        else:
            print("FAILED")

""" We repeat same proceedure for the second sanity check"""

rppprime = ix.rate(ix.X**2, 2, ix.Nalambda_convert_to_rate(ix.T9prime)[0])
r33prime = ix.rate(
    ix.Y_He_3**2, 18, ix.Nalambda_convert_to_rate(ix.T9prime)[1])
r34prime = ix.rate(ix.Y*ix.Y_He_3, 12,
                   ix.Nalambda_convert_to_rate(ix.T9prime)[2])
re7prime = ix.rate(ix.Z_Be*(1+ix.X), 14,
                   ix.Nalambda_convert_to_rate(ix.T9prime)[3])
r17_prime = ix.rate(
    ix.X*ix.Z_Li, 7, ix.Nalambda_convert_to_rate(ix.T9prime)[4])
r17prime = ix.rate(ix.X*ix.Z_Be, 7, ix.Nalambda_convert_to_rate(ix.T9prime)[5])
rp14prime = ix.rate(
    ix.X*ix.Z_N, 14, ix.Nalambda_convert_to_rate(ix.T9prime)[6])

if rppprime > (r33prime + r34prime):
    print(" rppprime > ( r33prime + r34prime) is true")
else:
    print("rppprime > ( r33prime + r34prime) is false")

if r34prime > (re7prime + r17prime):
    print("r34prime > (re7prime + r17prime) is true")

else:
    Re7 = (r34prime)/(re7prime+r17prime)
    R_17_ = r34prime/(re7prime+r17_prime)
    Rpp = rppprime / (r33prime + r34prime)
    new_r33prime = Rpp*r33prime
    new_r34prime = Rpp*r34prime

if r34prime > (r17_prime+re7prime):
    print("r34prime > (r17_prime+re7prime) is true")
else:
    R34 = new_r34prime/(re7prime+r17prime)
    new_re7prime = R34*re7prime
    new_r17prime = R34*r17prime

    R34prime = new_re7prime/(new_re7prime+r17_prime)
    new_r17_prime = R34prime*r17_prime


sanity_test1 = rppprime*(p1+p2) * ix.J_and_MeV_converter
sanity_test2 = new_r33prime * p3 * ix.J_and_MeV_converter
sanity_test3 = new_r34prime*p4*ix.J_and_MeV_converter
# we put in value from the table 3.3 to get a close value
sanity_test4 = new_re7prime * 0.049*ix.J_and_MeV_converter
sanity_test5 = new_r17_prime*p6 * ix.J_and_MeV_converter
sanity_test6 = new_r17prime * ((0.137+11.270+0.092)*ix.J_and_MeV_converter + 2.14e-37*ix.c**2)
sanity_test7 = rp14prime * (c1+c2+c3+c4+c5+c6)*ix.J_and_MeV_converter

sanity_values = [sanity_test1, sanity_test2, sanity_test3,
                 sanity_test4, sanity_test5, sanity_test6, sanity_test7]



target_values = [7.34e4, 1.10,  1.75e4, 1.23e-3, 4.35e-1, 1.27e5, 3.45e4]

switch_button = True #Change to False to turn off the sanity check
if switch_button:
    for targ, san in zip(target_values, sanity_values):
        rel = abs(targ-san)/targ
        if rel < 0.01:
            print( f"expected values {targ:.4e}, calculated values {san:.4e}, relative error {rel:.5f} PASSED")
        else:
            print("FAILED")


# These lists are to be filled for energy production
rpp_list = []
rpp_list = []
r33_list = []
r34_list = []
re7_list = []
r17__list = []
r17_list = []
rp14_list = []


T_vals = np.logspace(4, 9, 1000)

for T in T_vals:
    rpp = ix.rate(ix.X**2, 2, ix.Nalambda_convert_to_rate(T/10**9)[0])
    r33 = ix.rate(ix.Y_He_3**2, 18, ix.Nalambda_convert_to_rate(T/10**9)[1])
    r34 = ix.rate(ix.Y*ix.Y_He_3, 12, ix.Nalambda_convert_to_rate(T/10**9)[2])
    re7 = ix.rate(ix.Z_Be*(1+ix.X), 14, ix.Nalambda_convert_to_rate(T/10**9)[3])
    r17_ = ix.rate(ix.X*ix.Z_Li, 7, ix.Nalambda_convert_to_rate(T/10**9)[4])
    r17 = ix.rate(ix.X*ix.Z_Be, 7, ix.Nalambda_convert_to_rate(T/10**9)[5])
    rp14 = ix.rate(ix.X*ix.Z_N, 14, ix.Nalambda_convert_to_rate(T/10**9)[6])
    
    # Defining new rates
    Rpp = rpp/(r33+r34)
    new_r33 = Rpp*r33
    new_r34 = Rpp*r34
    
    Re7 = r34 / (re7+r17)
    new_re7 = Re7*re7
    new_r17 = Re7*r17
    
    R34_2 = r34 / (re7+r17_)
    new_r17_ = R34_2*r17_

    
    if rpp > (r33+r34):
        new_r33 = Rpp*r33
        new_r34 = Rpp*r34
    if r34 > (re7+r17):
        new_re7 = Re7*re7
        new_r17 = Re7*r17
    if r34 > (r17_+re7):
        new_r17_ = R34_2*r17_

        
        
        

    rpp_list.append(rpp)
    r33_list.append(new_r33)
    r34_list.append(new_r34)
    re7_list.append(new_re7)
    r17__list.append(new_r17_)
    r17_list.append(new_r17)
    rp14_list.append(rp14)

# print(rpp_list)


#Conversions to arrays to do element-wise mathematical operations
rpp_array = np.array(rpp_list)
r33_array = np.array(r33_list)
r34_array = np.array(r34_list)
re7_array = np.array(re7_list)
r17__array = np.array(r17__list)
r17_array = np.array(r17_list)
rp14_array = np.array(rp14_list)


#Energy production
e_PP1_pp = p1*rpp_array
e_PP1_33 = p2*r33_array
e_PP2and3_34 = p3*r34_array
e_PP2_e7 = p4*re7_array
e_PP2_17_ = p5*r17__array
e_PP3_17 = p6*r17_array
e_CNO = c4*rp14_array


total_generation = e_PP1_pp+e_PP1_33+e_PP2_e7 + e_PP3_17+ e_CNO + e_PP2and3_34 + e_PP2_17_

#I send input to the function defined in the class
epp1 = ix.relative_energy(e_PP1_pp+e_PP1_33, total_generation)
epp2 = ix.relative_energy(e_PP1_pp+e_PP2and3_34+e_PP2_e7 +
                         e_PP2_17_, total_generation)
epp3 = ix.relative_energy( e_PP1_pp+e_PP2and3_34 + e_PP3_17, total_generation)
ecn = ix.relative_energy(e_CNO,  total_generation)


eps_max = np.max(total_generation)
eptot = ix.relative_energy(total_generation, eps_max)

ep1_norm = epp1/np.max(epp1)
ep2_norm = epp2/np.max(epp2)
ep3_norm = epp3/np.max(epp3)
cn_norm = ecn/np.max(ecn)
eptot_norm = eptot/np.max(eptot)



plt.semilogx(T_vals, ep1_norm, label="PP1")
plt.semilogx(T_vals, ep2_norm, label="PP2")
plt.semilogx(T_vals, ep3_norm, label="PP3")
plt.semilogx(T_vals, cn_norm, label="CNO_4")
plt.semilogx(T_vals, eptot_norm, label="tot")
plt.title("Relative energy generation")
plt.xlabel("T [K]")
plt.ylabel("Probability")
plt.grid()
plt.legend()
plt.show()



# Now we calculate the Gamow peak for the relevant reactions
E_vals = np.logspace(-17, -13, 1000)
print(f"Gamow_values")
gam_PP1_1 = ix.gamow_peak(E_vals, 2, 2, 1.5e7, ix.He3 *
                          ix.convert_kg, ix.He3*ix.convert_kg)
gam_PP2and3_1 = ix.gamow_peak(
    E_vals, 2, 2, 1.5e7, ix.He3*ix.convert_kg, ix.He4*ix.convert_kg)
gam_PP2_3 = ix.gamow_peak(E_vals, 3, 1, 1.5e7, ix.Li7 *
                          ix.convert_kg, ix.H1*ix.convert_kg)

gam_PP3_2 = ix.gamow_peak(E_vals, 4, 1, 1.5e7, ix.Be7 *
                          ix.convert_kg, ix.H1*ix.convert_kg)

gam_CNO_1 = ix.gamow_peak(E_vals, 6, 2, 1.5e7, ix.C12 *
                          ix.convert_kg, ix.H1*ix.convert_kg)
gam_CNO_3 = ix.gamow_peak(E_vals, 6, 1, 1.5e7, ix.C13 *
                          ix.convert_kg, ix.H1*ix.convert_kg)
gam_CNO_4 = ix.gamow_peak(E_vals, 7, 1, 1.5e7, ix.N14 *
                          ix.convert_kg, ix.H1*ix.convert_kg)
gam_CNO_6 = ix.gamow_peak(E_vals, 7, 1, 1.5e7, ix.N15 **
                          ix.convert_kg, ix.H1*ix.convert_kg)

PP1_1 = gam_PP1_1 / np.max(gam_PP1_1)
PP2and3_1 = gam_PP2and3_1 / np.max(gam_PP2and3_1)
PP2_3 = gam_PP2_3 / np.max(gam_PP2_3)
PP3_2 = gam_PP3_2 / np.max(gam_PP3_2)

CNO_1 = gam_CNO_1/np.max(gam_CNO_1)
CNO_3 = gam_CNO_3/np.max(gam_CNO_3)

CNO_4 = gam_CNO_4 / np.max(gam_CNO_4)
CNO_6 = gam_CNO_6 / np.max(gam_CNO_6)

print(np.max(gam_PP1_1),  np.max(gam_PP2and3_1), np.max(
    gam_PP2_3), np.max(gam_PP3_2),np.max(gam_CNO_1),np.max(gam_CNO_3), np.max(gam_CNO_4), np.max(gam_CNO_6))


plt.semilogx(E_vals, PP1_1, label="PP1_1")
plt.semilogx(E_vals, PP2and3_1, label="PP2and3_1")
plt.semilogx(E_vals, PP2_3, label="PP2_3")
plt.semilogx(E_vals, PP3_2, label="PP3_2")
plt.semilogx(E_vals, CNO_1, label="CNO_1")
plt.semilogx(E_vals, CNO_3, label="CNO_3")
plt.semilogx(E_vals, CNO_4, label="CNO_4")
plt.semilogx(E_vals, CNO_6, label="CNO_6")
plt.title("Gamow peaks")
plt.xlabel("Energy [J]")
plt.ylabel("Probability")
plt.xlim(10**-15, 10**-14)
plt.legend()
plt.grid()
plt.show()
