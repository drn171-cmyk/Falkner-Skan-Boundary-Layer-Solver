import numpy as np
import matplotlib.pyplot as plt

# --- 1. DATA READING FUNCTION ---
def read_file(file_name):
    cases = {1: {'eta': [], 'f': [], 'g': [], 'h': [], 'label': 'Case 1 (Blasius, a=0.5, b=0)'},
             2: {'eta': [], 'f': [], 'g': [], 'h': [], 'label': 'Case 2 (Stagnation, a=1, b=1)'},
             3: {'eta': [], 'f': [], 'g': [], 'h': [], 'label': 'Case 3 (Convergent, a=0, b=1)'}}
    current_case = 0
    try:
        with open(file_name, 'r') as file:
            for line in file:
                if 'Case 1' in line: current_case = 1
                elif 'Case 2' in line: current_case = 2
                elif 'Case 3' in line: current_case = 3
                
                # Capture only the data rows formatted with '|' and skip header lines with 'eta'
                if current_case != 0 and '|' in line and not 'eta' in line:
                    parts = line.split('|')
                    if len(parts) >= 4:
                        try:
                            cases[current_case]['eta'].append(float(parts[0].strip()))
                            cases[current_case]['f'].append(float(parts[1].strip()))
                            cases[current_case]['g'].append(float(parts[2].strip()))
                            cases[current_case]['h'].append(float(parts[3].strip()))
                        except ValueError:
                            pass
    except FileNotFoundError:
        print(f"ERROR: {file_name} not found! Please check the file name.")
        return None

    # Convert lists to numpy arrays for easier calculation
    for c in cases:
        for key in ['eta', 'f', 'g', 'h']:
            cases[c][key] = np.array(cases[c][key])
    return cases

# Fetching the data
tdma = read_file('results_TDMA.txt')
rk4 = read_file('results_RK4.txt')

if tdma is None or rk4 is None:
    print("Data could not be read. Terminating the program.")
    exit()

# ==============================================================================
# ABSOLUTE ERROR ANALYSIS BETWEEN RK4 AND TDMA (|RK4 - TDMA|)
# ==============================================================================
print("\n" + "="*65)
print("     RK4 vs TDMA - ABSOLUTE ERROR ANALYSIS TABLE (|RK4 - TDMA|)")
print("="*65)

for c in [1, 2, 3]:
    print(f"\n--- {tdma[c]['label']} ---")
    print(f"{'eta':>5} | {'Delta f':>14} | {'Delta f (g)':>14} | {'Delta f (h_r)':>14}")
    print("-" * 56)
    
    # Define a common eta range (from 0 to 5.0, with 0.5 steps for comparison)
    eta_common = np.arange(0, 5.5, 0.5)
    
    # Match values at the same eta points using interpolation
    f_rk4_int = np.interp(eta_common, rk4[c]['eta'], rk4[c]['f'])
    g_rk4_int = np.interp(eta_common, rk4[c]['eta'], rk4[c]['g'])
    h_rk4_int = np.interp(eta_common, rk4[c]['eta'], rk4[c]['h'])
    
    f_tdma_int = np.interp(eta_common, tdma[c]['eta'], tdma[c]['f'])
    g_tdma_int = np.interp(eta_common, tdma[c]['eta'], tdma[c]['g'])
    h_tdma_int = np.interp(eta_common, tdma[c]['eta'], tdma[c]['h'])
    
    # Calculate absolute errors
    err_f = np.abs(f_rk4_int - f_tdma_int)
    err_g = np.abs(g_rk4_int - g_tdma_int)
    err_h = np.abs(h_rk4_int - h_tdma_int)
    
    # Print the error table
    for i in range(len(eta_common)):
        print(f"{eta_common[i]:5.2f} | {err_f[i]:14.6f} | {err_g[i]:14.6f} | {err_h[i]:14.6f}")

print("\n" + "="*65 + "\n")

# --- FLUID PROPERTIES AND CONSTANTS ---
rho = 1.225            # kg/m^3 (From the assignment)
mu = 1.78e-5           # kg/ms (From the assignment)
nu = mu / rho          # Kinematic viscosity (m^2/s)
U = 5.0                # Free stream velocity (m/s)

# Color palette for plotting
colors = {1: 'blue', 2: 'red', 3: 'green'}

# ==============================================================================
# 1. COMPARATIVE PLOTS OF f(eta) AND g(eta) (ALL CASES)
# ==============================================================================
plt.figure(figsize=(14, 6))

# f(eta) - Stream Function
plt.subplot(1, 2, 1)
for c in [1, 2, 3]:
    # RK4 çizgisini daha kalın (linewidth=4) ve hafif şeffaf (alpha=0.5) yapıyoruz
    plt.plot(rk4[c]['eta'], rk4[c]['f'], color=colors[c], linestyle='-', linewidth=4, alpha=0.5, label=f"RK4 - Case {c}")
    
    # TDMA'yı kesikli, her noktada içi boş yuvarlak (markerfacecolor='white') olacak şekilde ekliyoruz
    plt.plot(tdma[c]['eta'], tdma[c]['f'], color=colors[c], linestyle='--', marker='o', markersize=5, markerfacecolor='white', label=f"TDMA - Case {c}")

plt.title("Comparative Plot of $f(\eta)$", fontsize=14)
plt.xlabel("$\eta$", fontsize=12)
plt.ylabel("$f(\eta)$", fontsize=12)
plt.grid(True, linestyle=':', alpha=0.7)
plt.legend(fontsize=9)

# g(eta) - Velocity Profile
plt.subplot(1, 2, 2)
for c in [1, 2, 3]:
    plt.plot(rk4[c]['eta'], rk4[c]['g'], color=colors[c], linestyle='-', linewidth=4, alpha=0.5, label=f"RK4 - Case {c}")
    plt.plot(tdma[c]['eta'], tdma[c]['g'], color=colors[c], linestyle='--', marker='o', markersize=5, markerfacecolor='white', label=f"TDMA - Case {c}")

plt.title("Comparative Plot of $g(\eta) = u/U$", fontsize=14)
plt.xlabel("$\eta$", fontsize=12)
plt.ylabel("$g(\eta)$", fontsize=12)
plt.grid(True, linestyle=':', alpha=0.7)
plt.legend(fontsize=9)

plt.tight_layout()
plt.savefig("Plot_1_Comparison_f_g.png", dpi=300)
# ==============================================================================
# 2. VELOCITY PROFILES u(y) (For Flat Plate - Case 1)
# ==============================================================================
plt.figure(figsize=(8, 6))
locations_x = [0.2, 0.5, 1.0]

for x in locations_x:
    scale_factor = np.sqrt((nu * x) / U)
    
    # RK4 Plot
    y_rk4 = rk4[1]['eta'] * scale_factor * 1000 # Convert y to mm
    u_rk4 = rk4[1]['g'] * U
    line, = plt.plot(u_rk4, y_rk4, linestyle='-', linewidth=4, alpha=0.5, label=f'RK4 at x={x}m')
    
    # TDMA Plot
    y_tdma = tdma[1]['eta'] * scale_factor * 1000
    u_tdma = tdma[1]['g'] * U
    plt.plot(u_tdma, y_tdma, linestyle='--', color=line.get_color(), marker='o', markersize=5, markerfacecolor='white', label=f'TDMA at x={x}m')

plt.title("Velocity Profiles $u(y)$ at Various Locations (Flat Plate)", fontsize=14)
plt.xlabel("Velocity $u$ (m/s)", fontsize=12)
plt.ylabel("Distance from wall $y$ (mm)", fontsize=12)
plt.grid(True, linestyle=':', alpha=0.7)
plt.legend()
plt.savefig("Plot_2_Comparison_uy.png", dpi=300)

# ==============================================================================
# 3. WALL SHEAR STRESS AND SKIN FRICTION (For Flat Plate - Case 1)
# ==============================================================================
x_vals = np.linspace(0.01, 1.0, 500)
tau_factor = mu * U * np.sqrt(U / (nu * x_vals))

# RK4 Calculations
f_pp_rk4 = rk4[1]['h'][0]
tau_w_rk4 = tau_factor * f_pp_rk4
Cf_rk4 = (2 * tau_w_rk4) / (rho * U**2)

# TDMA Calculations
f_pp_tdma = tdma[1]['h'][0]
tau_w_tdma = tau_factor * f_pp_tdma
Cf_tdma = (2 * tau_w_tdma) / (rho * U**2)

fig, ax1 = plt.subplots(figsize=(10, 6))

ax1.set_xlabel('Distance along plate $x$ (m)', fontsize=12)
ax1.set_ylabel('Wall Shear Stress $\\tau_w$ (Pa)', color='tab:red', fontsize=12)
ax1.plot(x_vals, tau_w_rk4, color='tab:red', linestyle='-', linewidth=2, label='RK4 $\\tau_w$')
ax1.plot(x_vals, tau_w_tdma, color='darkred', linestyle='--', linewidth=2, label='TDMA $\\tau_w$')
ax1.tick_params(axis='y', labelcolor='tab:red')
ax1.grid(True, linestyle=':', alpha=0.7)

ax2 = ax1.twinx()
ax2.set_ylabel('Skin Friction Coefficient $C_f$', color='tab:blue', fontsize=12)
ax2.plot(x_vals, Cf_rk4, color='tab:blue', linestyle='-', linewidth=2, label='RK4 $C_f$')
ax2.plot(x_vals, Cf_tdma, color='darkblue', linestyle='--', linewidth=2, label='TDMA $C_f$')
ax2.tick_params(axis='y', labelcolor='tab:blue')

# Combine legends from both axes
lines_1, labels_1 = ax1.get_legend_handles_labels()
lines_2, labels_2 = ax2.get_legend_handles_labels()
ax1.legend(lines_1 + lines_2, labels_1 + labels_2, loc='upper right')

plt.title("Comparison of Wall Shear Stress and Skin Friction up to x=1m", fontsize=14)
fig.tight_layout()
plt.savefig("Plot_3_Comparison_Shear_Friction.png", dpi=300)

# ==============================================================================
# 4. BOUNDARY LAYER THICKNESSES (x=1m, Flat Plate)
# ==============================================================================
def calculate_thicknesses(dataset, name):
    x_target = 1.0
    scale_factor = np.sqrt((nu * x_target) / U)
    eta_vals = dataset[1]['eta']
    g_vals = dataset[1]['g']
    
    # Find the first index where u/U reaches 0.99 for boundary layer thickness
    idx_99_array = np.where(g_vals >= 0.99)[0]
    if len(idx_99_array) > 0:
        idx_99 = idx_99_array[0]
        delta = eta_vals[idx_99] * scale_factor
    else:
        delta = float('nan')
        
    delta_star = scale_factor * np.trapz(1 - g_vals, eta_vals)
    theta = scale_factor * np.trapz(g_vals * (1 - g_vals), eta_vals)
    
    print(f"--- BOUNDARY LAYER THICKNESSES AT x = 1.0 m ({name}) ---")
    print(f"Boundary Layer Thickness (delta)   : {delta * 1000:.4f} mm")
    print(f"Displacement Thickness (delta_star): {delta_star * 1000:.4f} mm")
    print(f"Momentum Thickness (theta)         : {theta * 1000:.4f} mm\n")

calculate_thicknesses(rk4, "RK4 Method")
calculate_thicknesses(tdma, "TDMA Method")

plt.show()