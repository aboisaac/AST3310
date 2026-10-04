import numpy as np 
import csv
from scipy.interpolate import RectBivariateSpline
import matplotlib.pyplot as plt

class Star:
    def __init__(self):
        #we define the general parametres
        self.L_solar = 3.846e26 #W
        self.M_solar = 1.989e33 # kg
        self.R_solar = 6.96e10  #cm
        self.rho_solar = 1.62e5 # kgm**-3
        self.sigma = 5.6704e-8 #Wm**-2K**-4
        self.L0 = 1*self.L_solar 
        self.R0 = 1*self.R_solar 
        self.M0 = 1*self.M_solar
        self.rho0 = 1*self.rho_solar
        self.kappa = 1 
        self.G = 6.6743e-11 # m3 kg-1 s-2
        self.g = 9.81 #m/s**2
        self.k_b = 1.380649e-23 #J/K
        self.mass_proton = 1.6726219e-27 #kg
        self.T0 = 5770 #K
        self.X = 0.7
        self.Y_He = 10**-10
        self.Y = 0.29
        self.Z_Li = 10**-7
        self.Z_Be = 10**-7
        self.Z_N = 10**-11
    
        
        self.mu = 0.6
        self.a = 7.5657e-15
        self.T = 0.9e6
        self.rho = 55.9
        self.R  = 0.84*self.R_solar
        self.M_R = 0.99*self.M_solar 
        self.L = self.L_solar
        self.kappa = 3.98
        self.alpha = 1
        self.Hp = 32.4 
        self.Nabla_ = 0.4
        self.G =  6.674e-8
        

ic = Star()



"""reading file for opacity"""
logT = np.loadtxt(r"C:\Users\salma\Downloads\opacity.txt",usecols = (0), unpack = True,skiprows =1)
logk = np.loadtxt(r"C:\Users\salma\Downloads\opacity.txt",usecols = (1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19), unpack = True, skiprows =1)

#print(logk)
#print(all_)


desired=[0]
with open(r"C:\Users\salma\Downloads\opacity.txt", "r") as fin:
    reader=csv.reader(fin)
    logR =[[(s) for s in row] for i,row in enumerate(reader) if i in desired]

logk = np.array(logk).astype(float)
logR = np.array(logR[0][0].split()[1:]).astype(float)
logT = np.array(logT).astype(float)

#print(len(logT),len(logR),logk.shape)


sanity_logT = [3.75,3.755,3.755,3.755,3.755,3.770,3.780,3.795,3.770,3.775,3.780,3.795,3.8]
sanity_logR = [-6,-5.95,-5.80,-5.70,-5.55,-5.95,-5.95,-5.95,-5.80,-5.75,-5.70,-5.55,-5.50]
sanity_logK = [-1.55,-1.51,-1.57,-1.61,-1.67,-1.33,-1.2,-1.02,-1.39,-1.35,-1.31,-1.16,-1.11]

opacity_spline = RectBivariateSpline(logR, logT, logk)
for i,n,x in zip(sanity_logR,sanity_logT,sanity_logK):
        inter = opacity_spline(i,n)
        percentage = (1-(inter/x))*100
        if percentage < 5:
              print(f" expected value {x} ,calulated value {inter}, percentage difference{percentage}")
        else: 
              print(percentage,"warning")
              
             

""" reading file for epsilon"""   
logT_ep = np.loadtxt(r"C:\Users\salma\Downloads\epsilon.txt",usecols = (0), unpack = True,skiprows =1)
log_ep = np.loadtxt(r"C:\Users\salma\Downloads\epsilon.txt",usecols = (1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27), unpack = True, skiprows =1)           

desired=[0]
with open(r"C:\Users\salma\Downloads\epsilon.txt", "r") as fin:
    reader=csv.reader(fin)
    logR_ep =[[(s) for s in row] for i,row in enumerate(reader) if i in desired]

log_ep = np.array(log_ep).astype(float)
logR_ep = np.array(logR_ep[0][0].split()[1:]).astype(float)
logT_ep = np.array(logT_ep).astype(float)


epsilon_spline = RectBivariateSpline(logR_ep,logT_ep,log_ep)

sanity_logT_ep = [3.750,3.755]
sanity_logR_ep = [-6,-5.95]
sanity_log_ep = [-87.995,-87.623]

for i,n,x in zip(sanity_logR_ep,sanity_logT_ep,sanity_log_ep):
        inter_ep = epsilon_spline(i,n)
        percentage = (1-(inter_ep/x))*100
        if percentage < 5:
              print(f" expected value{x},calculated value {inter_ep}, percentage difference{percentage}f")
        else: 
              print(percentage,"warning")


#sanity check 5.1 example

F_rad = 16*ic.sigma*ic.T**4*ic.Nabla_ / (3*ic.kappa*ic.rho*ic.Hp)
F_con = F_rad/0.12 -F_rad

F1 = F_con/(F_rad+F_con)
F2 = F_rad/(F_rad+F_con)
Nabla_stable = (F_rad+ F_con) *(3*ic.kappa*ic.rho*ic.Hp) / (16*ic.sigma*ic.T**4)

calculated_values = [Nabla_stable,F1,F2]
values = [3.26,0.88,0.12]

for i,c in zip(calculated_values,values):
    if abs((i-c)/c) < 0.05:
        print("passed")
    
    
    
print(F_rad)
print(Nabla_stable)
print(F1,F2)



#We solve the four differential equations

M = ic.M_solar
m_grid = np.linspace(0,M,100000)
dm = m_grid[1] - m_grid[0]

r = np.zeros_like(m_grid)
P = np.zeros_like(m_grid)
L = np.zeros_like(m_grid)
T = np.zeros_like(m_grid)

print(P,T)



epsilon_spline = RectBivariateSpline(logR_ep, logT_ep, log_ep)

def solve_density(P,T,mu = 0.6):

    R_gas = 8.31e7

    P_rad = 1/3 *ic.a*T**4
    P_gas = P-P_rad
    
    
    if P_gas <= 0:
        return 1e-15
    
    rho = (P_gas*mu)/(R_gas*T)
    
    return rho




def get_opacity(rho, T, interp_spline):
    #These are requirements given from the problemset
    T6 = T / 1e6
    logR_value = np.log10(rho / T6**3)
    logT_value = np.log10(T)  # Use T in Kelvin, since sanity_logT ~3.75 = log10(5600K)
    log_kappa = interp_spline(logR_value, logT_value)[0][0]
    return 10**log_kappa






def energy_gen(rho, T):  # New version - expects rho and T
    T6 = T / 1e6
    logR_val = np.log10(rho / T6**3)
    logT_val = np.log10(T)
    log_eps = epsilon_spline(logR_val, logT_val)[0][0]
    return 10**log_eps


 


p = 0.01 # Maximum fractional change per step

# Initialize lists
m_list = [1e-15 * ic.M_solar]
r_list = [1e-8 * ic.R_solar]
P_list = [2.4e17]
L_list = [0]
T_list = [1.57e7]

#Making lists to store the calculated values

nabla_star_values = [0] # I add an element to get the same shape as the what it is plotted against
nabla_stable_values = [0] # The same here
r_norm_values = []
physical_roots_values =[]
H_P_values = []
physical_array = np.array(physical_roots_values)
nabla_star_array = np.array(nabla_star_values)



print("Starting integration...")

i = 0
while m_list[-1] < ic.M_solar and i < 100000:
    # Get current values as floats
    m_curr = m_list[-1]
    r_curr = r_list[-1]
    P_curr = P_list[-1]
    L_curr = L_list[-1]
    T_curr = T_list[-1]
    
    # Calculate derivatives
    rho = solve_density(P_curr, T_curr)
    kappa = get_opacity(rho, T_curr,opacity_spline)
    epsilon = energy_gen(rho, T_curr)
    
    dr_dm = 1 / (4 * np.pi * r_curr**2 * rho)
    dP_dm = -ic.G * m_curr / (4 * np.pi * r_curr**4)
    dL_dm = epsilon
    
    # Calculate nabla_stable
    nabla_stable = (3 * kappa * L_curr * P_curr) / (64 * np.pi * ic.sigma * ic.G * T_curr**4 * m_curr*rho)
    nabla_stable_values.append(nabla_stable)
    # Choose temperature gradient
    if nabla_stable > 0.4:
        # Convective - solve MLT
        H_P = P_curr * r_curr**2 / (ic.G * m_curr * rho)
        H_P_values.append(H_P)
        cp = ic.k_b / (0.6 * ic.mass_proton) + 1.5 * rho / ic.mass_proton * ic.k_b
        delta = rho**2 * ic.k_b * T_curr / (ic.mass_proton * P_curr)
        
        U = 64 * ic.sigma * T_curr**3 / (3 * kappa * rho**2 * cp) * np.sqrt(H_P / (ic.g * delta))
        lm = 1.0 * H_P
        
        coefficients = [1, U/lm**2, 4*(U/lm**2)**2, - (U/lm**2) * (nabla_stable - 0.4)]
        roots = np.roots(coefficients)
        
        # Find positive real root
        physical_roots = roots[np.isreal(roots) & (roots > 0)]
        physical_roots_values.append(physical_roots)
        if len(physical_roots) > 0:
            xi = np.real(physical_roots[0])
            nabla_star = 0.4 + xi**2 + (U/lm) * 2/r_curr * xi
            nabla_star_values.append(nabla_star)
           
        else:
            nabla_star = 0.4
   
        #nabla_star_values.append(nabla_star)
        r_norm_values.append(r_curr / r_list[-1] if len(r_list) > 1 else 1.0)
        dT_dm = nabla_star * (T_curr / P_curr) * dP_dm
       
        
    else:
        # Radiative
        dT_dm = - (3 * kappa * L_curr) / (256 * np.pi**2 * ic.sigma * r_curr**4 * T_curr**3)
        nabla_star = nabla_stable
        nabla_star_values.append(nabla_star)
        r_norm_values.append(r_curr)  # Not the ratio
                
        # Calculate adaptive step size
        
    if T_curr < 1e3:
        T_curr = 1e3
    
    dm_r = p * r_curr / abs(dr_dm) if dr_dm != 0 else 1e30
    dm_P = p * P_curr / abs(dP_dm) if dP_dm != 0 else 1e30
    dm_L = p * L_curr / abs(dL_dm) if dL_dm != 0 and L_curr > 0 else 1e30
    dm_T = p * T_curr / abs(dT_dm) if dT_dm != 0 else 1e30
    
    dm = min(dm_r, dm_P, dm_L, dm_T)
    dm = min(dm, 0.01 * m_curr)  # Cap mass growth
    dm = max(dm, 1e-18 * ic.M_solar)  # Minimum step
    
    # Euler step
    r_next = r_curr + dm * dr_dm
    P_next = P_curr + dm * dP_dm
    L_next = L_curr + dm * dL_dm
    T_next = T_curr + dm * dT_dm
    if T_next < 1e3:
        T_next = 1e3
    # Append
    r_list.append(r_next)
    P_list.append(P_next)
    L_list.append(L_next)
    T_list.append(T_next)
    m_list.append(m_curr + dm)
    
    # Progress print
    if i % 1000 == 0:
        print(f"Step {i}: m={m_list[-1]/ic.M_solar:.5f}, r={r_list[-1]/ic.R_solar:.5f}, T={T_list[-1]:.2e}")
    
    # Stop if unphysical
    if P_next <= 0 or T_next <= 0 or r_next <= 0:
        print(f"Stopped at step {i}: unphysical values")
        break
    
    i += 1

# Convert to numpy arrays
m = np.array(m_list)
r = np.array(r_list)
P = np.array(P_list)
L = np.array(L_list)
T = np.array(T_list)

# Put this AFTER your integration (where you have r, L, m arrays)








# Calculate density profile from P and T
rho_profile = np.zeros_like(m)
rho_profile = np.zeros_like(m)
kappa_profile = np.zeros_like(m)
nabla_stable_array = np.zeros_like(m)

for i in range(len(m)):
    rho_profile[i] = solve_density(P[i], T[i])
    kappa_profile[i] = get_opacity(rho_profile[i], T[i], opacity_spline)
    if m[i] > 0:
       nabla_stable_array[i] = (3 * kappa_profile[i] * L[i] * P[i]) / (64 * np.pi * ic.sigma * ic.G * T[i]**4 * m[i])



# Now loop over all points
for i in range(len(m)):
    kappa = get_opacity(rho_profile[i], T[i],opacity_spline)  # Use rho_profile[i]
    rho_local = rho_profile[i]
    P_local = P[i]
    T_local = T[i]
    m_local = m[i]
    L_local = L[i]
    
    # Radiative gradient
    nabla_stable = (3 * kappa * L_local * P_local) / (64* np.pi * ic.sigma* ic.G * T_local**4 * m_local)
    # Adiabatic 
    nabla_ad = 0.4
    
    #if i % 100 == 0:  # Print every 100th point
        #print(f"m={m_local/ic.M_solar:.3f}, ∇_stable={nabla_stable:.4f}, ∇_ad={nabla_ad:.1f}")

r_norm_array = np.array(r_norm_values)
r_norm_array = r_norm_array / r_norm_array[-1]  

H_P_array = np.array(H_P_values)





# Normalize radius for plotting
r_norm = r / r[-1]

# Plotting the various profiles
fig, axs = plt.subplots(4,1, figsize = (8,12))
axs[0].plot(r_norm, m)
axs[0].set_xlabel(" radius [cm]")
axs[0].set_ylabel("mass [g]")
axs[0].set_title("Mass Profile")
axs[0].grid()


axs[1].plot(r_norm, T, color = "red")
axs[1].set_xlabel(" radius [cm]")
axs[1].set_ylabel("T [K]")
axs[1].set_title("Temperature Profile")

axs[1].grid()


axs[2].plot(r_norm, P, color = "orange")
axs[2].set_yscale("log")
axs[2].set_xlabel("radius [cm] ")
axs[2].set_ylabel("P [dyne/cm^2]")
axs[2].set_title("Pressure profile")
axs[2].grid()


axs[3].plot(r_norm, L, color = "green")
axs[3].set_xlabel("radius [cm]")
axs[3].set_ylabel("L [ergs/s]")
axs[3].set_title("Luminosity  profile")
axs[3].grid()

plt.tight_layout()
plt.show()


#Plotting the main parameters

fig, axes = plt.subplots(3,2,figsize=(12,10))

axes[0,0].plot(r_norm,m/ic.M_solar)
axes[0,0].set_xlabel(" radius [cm]")
axes[0,0].set_ylabel(" M/M☉ [g]")
axes[0,0].set_title("Mass and radius")
axes[0,0].grid(True) 

axes[0,1].plot(r_norm,T)
axes[0,1].set_xlabel(" radius [cm]")
axes[0,1].set_ylabel("  T [K]")
axes[0,1].set_title("Temperature and radius")
axes[0,1].grid(True) 

axes[1,0].plot(r_norm,L/ic.L_solar)
axes[1,0].set_xlabel(" radius [cm]")
axes[1,0].set_ylabel(" L/L☉ [ergs/s]")
axes[1,0].set_title("Luminosity and radius")
axes[1,0].grid(True) 

axes[1,1].semilogy(r_norm,rho_profile/ic.rho_solar)
axes[1,1].set_xlabel(" radius [cm]")
axes[1,1].set_ylabel("  rho/rho☉ [g/cm^3]")
axes[1,1].set_title("rho and radius")
axes[1,1].grid(True) 

axes[2,0].semilogy(r_norm,P)
axes[2,0].set_xlabel("radius [cm]")
axes[2,0].set_ylabel("  P [dyne/cm^2]")
axes[2,0].set_title("Pressure and radius")
axes[2,0].grid(True) 

axes[2,1].axis("off")

plt.tight_layout()
plt.show()


plt.semilogy(r_norm,nabla_star_values, label = "Gradient star" )
plt.semilogy(r_norm,nabla_stable_values, label = "Gradient stable " )
plt.axhline(y = 0.4, color = "purple", label = "Gradient ad")
plt.xlabel("radius [cm]")
plt.ylabel(" Gradient")
plt.title("Temperature gradients (for p = 0.01)")
plt.legend()
plt.grid()
plt.show()


#plotting the F_rad and F_con
F_rad = 16 * ic.sigma * T**4 * nabla_star_values/ (3 * kappa * rho * H_P)
F_con = 16 * ic.sigma * T**4 * (nabla_stable_array-nabla_star_array) / (3* kappa* rho* H_P)

plt.semilogy(r_norm, F_rad, label='F_rad')
plt.semilogy(r_norm, F_con, label='F_con')
plt.xlabel("radius [cm]")
plt.ylabel("F_rad/con [erg/cm²/s]")
plt.title("F_rad and F_con against radius")
plt.legend()
plt.grid()
plt.show()




#Finally plotting the energies against the radius
eps_spline = RectBivariateSpline(logR_ep, logT_ep, log_ep)

eps_profile = np.zeros_like(r)
for i in range(len(r)):
    T6 = T[i]/1e6
    logR_val = np.log10(rho_profile[i] / T6**3)
    logT_val = np.log10(T[i])
    log_eps = eps_spline(logR_val, logT_val)[0][0]
    eps_profile[i] = 10**log_eps

eps_max = np.max(eps_profile)
r_norm = r / r[-1]

plt.plot(r_norm, eps_profile/eps_max)
plt.xlabel('radius [cm]')
plt.ylabel('ε/ε_max [J]')
plt.title('Relative nuclear energy generation')
plt.grid()
plt.show()




