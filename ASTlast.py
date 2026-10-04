
import FVis3 as FVis
import numpy as np 

class twoDconvection: 

    def __init__(self):
        self.Nx = 300
        self.Ny = 100
        self.height = 4e6 

        #I define the x and y
        y_1d = np.linspace(0,self.height,self.Ny)
        self.y = np.zeros((self.Nx,self.Ny))
        for j in range(self.Ny):
            self.y[:,j] = y_1d[j]

        x_1d = np.linspace(0,12e6,self.Nx)
        self.x = np.zeros((self.Nx,self.Ny))
        for i in range(self.Nx):
            self.x[i,:] = x_1d[i]

        
        self.shape = np.zeros((self.Nx,self.Ny))
        self.my = 0.61
        self.m_u = 1.6605e-27  #kg
        self.T_0 = 5778 #K
        self.u = np.zeros_like(self.shape)
        self.w = np.zeros_like(self.shape)
        self.rho = np.zeros((self.Nx,self.Ny))
        self.energy = np.zeros((self.Nx,self.Ny))
        self.P = np.zeros((self.Nx,self.Ny))
        self.rho_u = self.rho*self.u 
        self.rho_w = self.rho*self.w 
        self.P_0 = 1.8e4 #Pa
        self.nabla = 0.4
        self.k_b = 1.3806e-23 #10^-23 m^2 kg s^-2 K^-1
        self.G = 6.6742e-11 #Nm^2kg^-2
        self.M_solar = 1.989e30 #kg
        self.R_solar = 6.96e8 #m
        self.g = (self.G*self.M_solar)/self.R_solar**2
        self.alpha = self.nabla*self.m_u*self.g/(self.k_b*self.T_0)
        self.gamma = 5/3 
        self.delta_x = 12e6/ self.Nx
        self.delta_y =  self.height / self.Ny
        self.P_top  = 1.8e4  #Pa
        self.T_top = 5778 #K
        self.T = np.zeros((self.Nx,self.Ny))
        self.P = np.zeros((self.Nx,self.Ny))
        self.rho = np.zeros((self.Nx,self.Ny))
        self.energy = np.zeros((self.Nx,self.Ny))

      #defining the theoretical equations  
     def initialise(self):
        self.T = (self.m_u*self.g*self.nabla)*self.y/self.k_b + self.T_0
        """I comment out the perturbation as I did not come so far"""
        #Adding the perturbation
        #x0 = 6e6
        #y0 = 3e6
        #simga_x= 1e6
        #sigma_y = 0.5e6
        #amplitude = 2000
        #perturbation = amplitude*np.exp(-((self.x-x0)**2 /(2*simga_x**2) + (self.y-y0)**2/(2*sigma_y**2)))
        #self.T += perturbation 
 
        self.P =self.P_0*(self.T/self.T_top)**(1/self.nabla)
        self.rho = self.P*self.my*self.m_u / (self.k_b*self.T)
        self.energy = self.P/(self.gamma-1)
        

    #making timesteps to solve the equations
    def timestep(self):
        
        max_rel_rho = np.max(np.abs(self.rho1/(self.rho +1e-10)))
        max_rel_u = np.max(np.abs(self.rho_ut/(self.rho_u+ 1e-10)))
        max_rel_w = np.max(np.abs(self.rho_wt/(self.rho_w + 1e-10)))
        max_rel_energy = np.max(np.abs(self.dedt/(self.energy +1e-10)))
        max_rel_x = np.max(np.abs(self.u / (self.delta_x)))
        max_rel_y = np.max(np.abs(self.w/ (self.delta_y)))
        
        delta =  max(max_rel_rho,max_rel_u,max_rel_w,max_rel_energy,max_rel_x,max_rel_y)
      
        dt = 0.1 / delta

        #print(f"dt = {dt:.4f} seconds")
        
         
        return dt
        
         
    
        
    #making boundaries for the grid
    def boundary_conditions(self):

        #top boundaries j = 0  forward difference

        
        (-self.P[i,2] + 4*self.P[i,1] - 3*self.P[i,0]) / (2*self.dy) = -self.rho[i,0]*self.g
        self.P[0,:] =  (-self.P[0,2]+4*self.P[0,1]+2*self.delta_y*self.rho[0,0]*self.g) / 3
            
        self.energy[0,:] = self.k_b*self.T[0,0]*(-self.energy[0,-2]-4*self.energy[0,-1])/(-2*self.delta_y*self.my*self.m_u*self.g -3*self.k_b*self.T[0,0]) 
 

        self.rho[0,:] = self.P[0,0]*self.my*self.m_u /(self.k_b*self.T[0,0])
        self.w[0,:] = 0
        self.u[0,:] = ( -self.u[0,:] + 4*self.u[0,:]) / 3

            

            # horizontal velocity
        self.u[0,0] = ( -self.u[0,2] + 4*self.u[0,2]) / 3
        self.rho = np.roll(self.rho,shift=1,axis=0)
        self.rho[0,:] = self.rho[1,:]

    


        #bottom boundaries j = Ny-1
        
            
        self.energy[0,self.Ny-1] = self.k_b*self.T[0,self.Ny-1]*(-self.energy[0,self.Ny-1-2]-4*self.energy[0,self.Ny-1-1])/(-2*self.delta_y*self.my*self.m_u*self.g -3*self.k_b*self.T[0,self.Ny-1])
        
        self.rho[0,self.Ny-1] = self.P[0,self.Ny-1]*self.my*self.m_u /(self.k_b*self.T[0,self.Ny-1])
         # horizontal velocity
        self.u[self.Ny,:] = ( -self.u[self.Ny-3,:] + 4*self.u[self.Ny-2,:]) / 3


   
    #defining central spacing for x and y

    def central_x(self,var ,i,j):
        return (var[i+1,j]-var[i-1,j]) / (2*self.delta_x)

    
        

    def central_y(self,var,i,j):
        return (var[i,j+1]-var[i,j-1]) / (2*self.delta_y)
        
        
        
    
    #defining upwind differencing for x and y

    def upwind_x(self,var_x,i,j):
        if self.u[i,j] >=  0:
            return  (var_x[i,j] -var_x[i-1,j]) / self.delta_x
        else:
            return (var_x[i+1,j] -var_x[i,j] ) /  self.delta_x

        


        
        

    def upwind_y(self,var_y,i,j):
        if self.w[i,j] >=  0:
            return  (var_y[i,j] -var_y[i,j-1] ) / self.delta_y
        else:
            return (var_y[i,j+1] -var_y[i,j] )/ self.delta_y

        


        
         
    #defining the method which solves the governing equations
    def hydro_solver(self):
        #giving the variables shapes
        self.rho1 = np.zeros_like(self.shape)
        self.rho_ut = np.zeros_like(self.shape)
        self.rho_wt = np.zeros_like(self.shape)
        self.dedt =  np.zeros_like(self.shape)

        
         

        for i in range(1,self.Nx-1):
            for j in range(1,self.Ny-1):
              
                 

                #continuity equation
                self.rho1[i,j] =  -self.rho[i,j]*self.central_x(self.u,i,j)  -self.rho[i,j]*self.central_y(self.w,i,j) -self.u[i,j]*self.upwind_x(self.rho,i,j) -self.w[i,j]*self.upwind_y(self.rho,i,j)
                

                #momentum equations
                self.rho_ut[i,j] = -self.rho_u[i,j]*self.upwind_x(self.u,i,j)-self.rho_u[i,j]*self.central_y(self.w,i,j) - self.u[i,j]*self.upwind_x(self.rho_u,i,j) -  self.w[i,j]*self.upwind_y(self.rho_u,i,j)- self.central_x(self.P,i,j) 
                                    
                                                                                                       
                self.rho_wt[i,j] = -self.w[i,j]*self.upwind_y(self.rho_w,i,j) -self.rho_w[i,j]*self.upwind_y(self.w,i,j) - self.u[i,j]*self.upwind_x(self.rho_w,i,j) - self.rho_w[i,j]*self.central_x(self.u,i,j)-self.central_y(self.P,i,j)  + self.rho[i,j]*self.g
               
               #energy equation
                self.dedt[i,j] = -self.u[i,j]*self.upwind_x(self.energy,i,j)-self.energy[i,j]*self.central_x(self.u,i,j) -self.w[i,j]*self.upwind_y(self.energy,i,j)-self.energy[i,j]*self.central_y(self.w,i,j)-self.P[i,j]*(self.central_x(self.u,i,j)+ self.central_y(self.w,i,j))       
                
                 
        
      
        

        #calling the timesteps
        dt = self.timestep()
        #using the Euler-method
        self.rho[:,:] = self.rho[:,:] + self.rho1[:,:]*dt 
        self.rho_u[:,:] = self.rho_u[:,:] + self.rho_ut[:,:]*dt 
        self.rho_w[:,:] = self.rho_w[:,:]+ self.rho_wt[:,:]*dt
        self.energy[:,:] = self.energy[:,:] + self.dedt[:,:]*dt

       
        
        self.u[:,:] = self.rho_u[:,:]/(self.rho[:,:]+1e-10)
        self.w[:,:] = self.rho_w[:,:]/(self.rho[:,:]+1e-10)

        
        self.P[:,:] = (self.gamma-1)*self.energy[:,:]
        self.T[:,:]= self.P[:,:]*self.my*self.m_u / (self.k_b*self.rho[:,:])
        
        #calling the important boundary conditions
        self.boundary_conditions()
        

        return  dt
        
       
        


#making the movies
if __name__ == "__main__":
    sanity = "yes" 
    vis = FVis.FluidVisualiser(fontsize = 13)
    solver = twoDconvection()
    solver.initialise()

    
        #saving the data
    if sanity == "yes":
        vis.save_data(60,solver.hydro_solver, 
                      u=solver.u.T, 
                      w=solver.w.T, 
                      e=solver.energy.T, 
                      rho=solver.rho.T,
                      P = solver.P.T, 
                      T = solver.T.T, sim_fps = 1.0)

        vis.animate_2D("T")

    