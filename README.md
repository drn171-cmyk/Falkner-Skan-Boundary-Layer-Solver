# Numerical Solver for Falkner-Skan Boundary Layer Equations

![C++](https://img.shields.io/badge/C++-00599C?style=for-the-badge&logo=c%2B%2B&logoColor=white)
![Python](https://img.shields.io/badge/Python-3776AB?style=for-the-badge&logo=python&logoColor=white)
![Fluid Dynamics](https://img.shields.io/badge/Fluid_Dynamics-CFD-red?style=for-the-badge)

## 📌 Overview
This repository contains a robust numerical solver for the **Falkner-Skan similarity equations**, which describe the laminar, incompressible boundary layer flow over various wedge configurations. 

Rather than relying on black-box commercial software, this project builds the computational architecture from scratch in **C++**, implementing both Initial Value Problem (IVP) and Boundary Value Problem (BVP) techniques. The raw data is then processed, verified, and visualized using **Python**. This solver serves as a strong foundational tool for advanced aerodynamic analysis.

## 📐 Governing Equations
The non-linear, third-order ordinary differential equation governing the similarity boundary layer is given by:

$$f''' + \alpha f f'' + \beta [1 - (f')^2] = 0$$

This project numerically solves the equation for three classical configurations:
1. **Flat Plate (Blasius Flow):** $\alpha=0.5, \beta=0$
2. **Stagnation Point (Hiemenz Flow):** $\alpha=1.0, \beta=1.0$
3. **Convergent Channel:** $\alpha=0.0, \beta=1.0$

## ⚙️ Numerical Methodology
To ensure absolute mathematical rigor and cross-verification, the problem is solved using two entirely independent numerical schemes:
1. **Shooting Method with 4th-Order Runge-Kutta (RK4):** Coupled with the Regula-Falsi root-finding algorithm to iteratively resolve the unknown initial wall shear stress.
2. **Tri-diagonal Matrix Algorithm (TDMA):** A finite difference approach where the non-linear convective terms are linearized, and the resulting tridiagonal matrix is solved directly via the Thomas Algorithm.

---

## 📊 Results and Validation
The results obtained from both the RK4 and TDMA solvers show absolute agreement. The calculated skin friction parameters perfectly match the exact values documented in classical boundary-layer theory.

### 1. Stream Function and Velocity Profiles

<img width="4200" height="1800" alt="Plot_1_Comparison_f_g" src="https://github.com/user-attachments/assets/49dd828d-2262-44c3-b07b-33f1d2b037ec" />

> `![Comparative Stream Function and Velocity](Plot_1_Comparison_f_g.png)`

### 2. Physical Velocity Profiles $u(y)$ at Various Locations

<img width="2400" height="1800" alt="Plot_2_Comparison_uy" src="https://github.com/user-attachments/assets/caedbfd8-56df-433c-b82e-a1da961a912d" />

> `![Velocity Profiles at Various x](Plot_2_Comparison_uy.png)`

### 3. Wall Shear Stress and Skin Friction Decay

<img width="3000" height="1800" alt="Plot_3_Comparison_Shear_Friction" src="https://github.com/user-attachments/assets/64ef7d1b-dd51-414d-af7f-7cbf7d489186" />

> `![Wall Shear Stress and Skin Friction](Plot_3_Comparison_Shear_Friction.png)`

---

## 🧮 Computational Outputs

### Boundary Layer Thicknesses (Flat Plate at $x=1.0$ m)
Based on the numerical integration using the Trapezoidal rule, for U= 5 m/s the physical boundary layer parameters are extracted directly from the computed velocity fields:

* **Boundary Layer Thickness ($\delta$):8.5237 mm
* **Displacement Thickness ($\delta^*$):** 2.8803 mm
* **Momentum Thickness ($\theta$):** 1.0805 mm

### Solver Cross-Validation (RK4 vs. TDMA)
An absolute error analysis verifies that both independent numerical algorithms converge to the same solution with a maximum discrepancy on the order of $10^{-4}$.


=================================================================
     
  RK4 vs TDMA - ABSOLUTE ERROR ANALYSIS TABLE (|RK4 - TDMA|)
     
=================================================================

--- Case 1 (Blasius, a=0.5, b=0) ---

  eta |        Delta f |    Delta f (g) |  Delta f (h_r)
--------------------------------------------------------
 0.00 |       0.000000 |       0.000000 |       0.000030
 
 0.50 |       0.000020 |       0.000010 |       0.000020
 
 1.00 |       0.000040 |       0.000020 |       0.000020
 
 1.50 |       0.000090 |       0.000030 |       0.000020
 
 2.00 |       0.000160 |       0.000040 |       0.000000
 
 2.50 |       0.000220 |       0.000040 |       0.000010
 
 3.00 |       0.000280 |       0.000030 |       0.000020
 
 3.50 |       0.000330 |       0.000020 |       0.000020
 
 4.00 |       0.000350 |       0.000010 |       0.000020
 
 4.50 |       0.000370 |       0.000010 |       0.000010
 
 5.00 |       0.000370 |       0.000000 |       0.000010
 

--- Case 2 (Stagnation, a=1, b=1) ---

  eta |        Delta f |    Delta f (g) |  Delta f (h_r)
  
--------------------------------------------------------

 0.00 |       0.000000 |       0.000000 |       0.000000
 
 0.50 |       0.000010 |       0.000000 |       0.000000
 
 1.00 |       0.000020 |       0.000010 |       0.000010
 
 1.50 |       0.000030 |       0.000000 |       0.000010
 
 2.00 |       0.000030 |       0.000000 |       0.000000
 
 2.50 |       0.000040 |       0.000000 |       0.000000
 
 3.00 |       0.000040 |       0.000000 |       0.000000
 
 3.50 |       0.000040 |       0.000000 |       0.000000
 
 4.00 |       0.000040 |       0.000000 |       0.000000
 
 4.50 |       0.000040 |       0.000000 |       0.000000
 
 5.00 |       0.000040 |       0.000000 |       0.000000
 

--- Case 3 (Convergent, a=0, b=1) ---

  eta |        Delta f |    Delta f (g) |  Delta f (h_r)
  
--------------------------------------------------------

 0.00 |       0.000000 |       0.000000 |       0.000010
 
 0.50 |       0.000000 |       0.000000 |       0.000010
 
 1.00 |       0.000000 |       0.000000 |       0.000010
 
 1.50 |       0.000010 |       0.000000 |       0.000000
 
 2.00 |       0.000010 |       0.000000 |       0.000010
 
 2.50 |       0.000000 |       0.000000 |       0.000000
 
 3.00 |       0.000000 |       0.000000 |       0.000000
 
 3.50 |       0.000010 |       0.000000 |       0.000000
 
 4.00 |       0.000000 |       0.000000 |       0.000000
 
 4.50 |       0.000010 |       0.000000 |       0.000000
 
 5.00 |       0.000010 |       0.000000 |       0.000000
 

🚀 How to Run the Code
Compile and run the C++ solvers:

Bash
g++ rk4_solver.cpp -o rk4_solver
./rk4_solver > results_RK4.txt

g++ tdma_solver.cpp -o tdma_solver
./tdma_solver > results_TDMA.txt
Run the Python post-processing script:

Bash
python post_process.py

👨‍💻 About the Author
Mechanical Engineering Student @ Istanbul Technical University (ITU) Passionate about Computational Fluid Dynamics (CFD), Turbomachinery, and algorithm development for engineering problems.


















