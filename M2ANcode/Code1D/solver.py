import numpy as np
from scipy.linalg import solve

class ManufacturedSolution:
    def __init__(self, v=0.5, D=1.0, L=2.0):
        self.v = v
        self.D = D
        self.L = L
    
    def gamma(self, t):
        return 1.0 + 0.2 * np.sin(t)
    
    def gamma_dot(self, t):
        return 0.2 * np.cos(t)
    
    def alpha(self, t):
        return self.gamma_dot(t) - self.v

    def u_exact(self, x, t):
        return np.sin(np.pi * x / self.L) * np.exp(-t)

    def f_source(self, x, t):
        phi = np.pi * x / self.L
        u = np.sin(phi) * np.exp(-t)
        ux = (np.pi / self.L) * np.cos(phi) * np.exp(-t)
        # u_t + v*u_x - D*u_xx = f
        # u_t = -u
        # u_xx = -(pi/L)^2 * u
        return -u + self.v * ux + self.D * (np.pi / self.L)**2 * u

    def g_flux(self, t):
        g_val = self.gamma(t)
        phi = np.pi * g_val / self.L
        ux = (np.pi / self.L) * np.cos(phi) * np.exp(-t)
        return ux + self.alpha(t) * self.u_exact(g_val, t)

def solve_1d(N, dt, T=1.0, v=0.5, D=1.0, L=2.0):
    prob = ManufacturedSolution(v, D, L)
    h = L / N
    x = np.linspace(0, L, N+1)
    x_int = x[1:N]
    un = prob.u_exact(x_int, 0.0)
    
    rho = dt / h**2
    v_rho = v * dt / (2.0 * h)
    
    A_base = np.eye(N-1) + rho * (np.diag(2.0 * np.ones(N-1)) + np.diag(-1.0 * np.ones(N-2), 1) + np.diag(-1.0 * np.ones(N-2), -1))
    B_base = v_rho * (np.diag(np.ones(N-2), 1) + np.diag(-np.ones(N-2), -1))
    M_const = A_base + B_base
    
    t = 0.0
    psi_n = 0.0 # u is smooth, so jump in derivative is zero
    
    nt = int(T / dt)
    max_err = 0.0
    for n in range(nt):
        t_next = (n+1) * dt
        
        gnp = prob.gamma(t_next)
        alpha_np = prob.alpha(t_next)
        sigma_np = gnp/h - np.floor(gnp/h)
        jnp = int(np.floor(gnp/h))
        
        gn = prob.gamma(t)
        sigma_n = gn/h - np.floor(gn/h)
        jn = int(np.floor(gn/h))
        alpha_n = prob.alpha(t)
        
        a1_np = -sigma_np * (1.0 + 0.5 * alpha_np * sigma_np * h)
        b1_np = -0.5 * sigma_np**2
        a2_np = (1.0 - sigma_np) * (1.0 - 0.5 * alpha_np * (1.0 - sigma_np) * h)
        b2_np = -0.5 * (1.0 - sigma_np)**2
        
        E = np.zeros(N-1)
        # Interface problem nodes are j and j+1 (indices j-1 and j)
        E[jnp-1] = a2_np * (1.0 - v * h / 2.0)
        E[jnp] = -a1_np * (1.0 + v * h / 2.0)
        
        D_vec = np.zeros(N-1)
        D_vec[jnp-2] = sigma_np - 0.5
        D_vec[jnp-1] = -2.0 * sigma_np + (1.0 - sigma_np) * alpha_np * h
        D_vec[jnp] = sigma_np + 0.5 + sigma_np * alpha_np * h
        
        Q = (sigma_np + 0.5 + sigma_np * alpha_np * h) * a2_np
        
        Z = np.zeros(N-1)
        a2_n = (1.0 - sigma_n) * (1.0 - 0.5 * alpha_n * (1.0 - sigma_n) * h)
        a1_n = -sigma_n * (1.0 + 0.5 * alpha_n * sigma_n * h)
        if jn == jnp - 1:
            Z[jnp-1] = a2_n
        elif jn == jnp + 1:
            Z[jnp] = -a1_n

        f_gnp = prob.f_source(gnp, t_next)
        f_gn = prob.f_source(gn, t)
        
        wt_f = prob.f_source(x_int, t_next)
        wt_f[jnp-1] += (1.0 - v * h / 2.0) * b2_np * f_gnp
        wt_f[jnp] -= (1.0 + v * h / 2.0) * b1_np * f_gnp
        
        if jn == jnp - 1:
            b2_n = -0.5 * (1.0 - sigma_n)**2
            wt_f[jnp-1] += b2_n * (h**2 / dt) * f_gn
        elif jn == jnp + 1:
            b1_n = -0.5 * sigma_n**2
            wt_f[jnp] -= b1_n * (h**2 / dt) * f_gn
            
        wt_g = prob.g_flux(t_next) - (sigma_np + 0.5 + sigma_np * alpha_np * h) * b2_np * h * f_gnp
        
        rhs_u = un + h * Z * psi_n + dt * wt_f # u(0)=u(L)=0, so bc_term=0
        
        top_mat = np.hstack([M_const, - (dt / h) * E.reshape(-1, 1)])
        bot_mat = np.hstack([(1.0 / h) * D_vec.reshape(1, -1), [[Q]]])
        LHS = np.vstack([top_mat, bot_mat])
        RHS = np.concatenate([rhs_u, [wt_g]])
        
        sol = solve(LHS, RHS)
        un = sol[:-1]
        psi_n = sol[-1]
        
        # Track maximum error over both space and time
        step_err = np.max(np.abs(un - prob.u_exact(x_int, t_next)))
        max_err = max(max_err, step_err)
        
        t = t_next
        
    return x_int, un, prob.u_exact(x_int, T), max_err

if __name__ == "__main__":
    N = 80
    dt = 0.005
    x, un, ue = solve_1d(N, dt)
    print(f"L-inf error: {np.abs(un - ue).max():.2e}")
