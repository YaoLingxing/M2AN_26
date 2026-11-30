import numpy as np
from solver import solve_1d
import pandas as pd

def compute_order(df, col_x, col_y):
    df['order'] = np.nan
    for i in range(1, len(df)):
        df.loc[i, 'order'] = np.log2(df.loc[i, col_y] / df.loc[i-1, col_y]) / np.log2(df.loc[i, col_x] / df.loc[i-1, col_x])
    return df

def run_convergence():
    T = 0.5 # Test duration
    
    # --- Case 1: Parabolic Scaling (tau = 0.5 * h^2) ---
    print("Test 1: Parabolic Scaling (tau = 0.5 * h^2)...")
    results_para = []
    Ns = [20, 40, 80, 160]
    for N in Ns:
        h = 2.0 / N
        dt = 0.5 * h**2
        _, _, _, max_err = solve_1d(N, dt, T=T)
        results_para.append({'N': N, 'h': h, 'dt': dt, 'err': max_err})
        print(f"  N={N:3}, h={h:.4f}, dt={dt:.2e}, err={max_err:.2e}")
    
    df_para = pd.DataFrame(results_para)
    df_para = compute_order(df_para, 'h', 'err')
    print("\nParabolic Scaling Table:")
    print(df_para)
    
    # --- Case 2: Spatial Convergence (Fixed dt, Vary N) ---
    print("\nTest 2: Spatial Convergence (dt=1e-5, vary N)...")
    results_dx = []
    dt_small = 1e-5
    for N in Ns:
        _, _, _, max_err = solve_1d(N, dt_small, T=T)
        results_dx.append({'N': N, 'h': 2.0/N, 'err': max_err})
        print(f"  N={N:3}, err={max_err:.2e}")
    
    df_dx = pd.DataFrame(results_dx)
    df_dx = compute_order(df_dx, 'N', 'err')
    print("\nSpatial Convergence Table (dt=1e-5):")
    print(df_dx)
    
    # --- Case 3: Temporal Convergence (Fixed N, Vary dt) ---
    print("\nTest 3: Temporal Convergence (N=400, vary dt)...")
    results_dt = []
    dts = [0.01, 0.005, 0.0025, 0.00125]
    N_large = 400
    for dt in dts:
        _, _, _, max_err = solve_1d(N_large, dt, T=T)
        results_dt.append({'dt': dt, 'err': max_err})
        print(f"  dt={dt:8.5f}, err={max_err:.2e}")
        
    df_dt = pd.DataFrame(results_dt)
    df_dt['order'] = np.nan
    for i in range(1, len(df_dt)):
        df_dt.loc[i, 'order'] = np.log2(df_dt.loc[i, 'err'] / df_dt.loc[i-1, 'err']) / np.log2(df_dt.loc[i, 'dt'] / df_dt.loc[i-1, 'dt'])
        
    print("\nTemporal Convergence Table (N=400):")
    print(df_dt)

if __name__ == "__main__":
    run_convergence()
