

#include <iostream>
#include <cmath> // for using mathematical functions like pow and sqrt
#include <vector> // for using vector data structure
#include <iomanip> // for using std::setprecision and std::fixed for formatted output

// This program solves third order boundary value type ODE by using 4th order Runge-Kutta method with shooting method

int main(){

    
    long double eta=0,ETA=5,index=0.0001; // eta is the initial value, ETA is the final value, index is the step size, It is assumed that u=U is where ETA=5 
    long double k11, k12, k13, k14; // k11, k12, k13, k14 are the intermediate slopes for the first function f
    long double k21, k22, k23, k24; // k21, k22, k23, k24 are the intermediate slopes for the second function g
    long double k31, k32, k33, k34; // k31, k32, k33, k34 are the intermediate slopes for the third function h
    long double error=1; // Initialize error to a large value to start the iteration
    double tol=1e-4; // Tolerance for convergence
    int max_iter=200; // Maximum number of iterations for the shooting method
    int iter=0; // Iteration counter for the shooting method

    int n = std::round((ETA - eta) / index); // n is the number of steps, calculated by dividing the total interval (ETA-eta) by the step size (index)
    
    // Coefficients for Folkner-Skan Similarty Solution

    double alpha[3] = {0.5, 1.0, 0};
    double beta[3]={0, 1, 1};
    
    
    
    for(int j=0; j<3; j++){

        long double h_l, h_u, H_l, H_u; // Initial guesses for the shooting method, h_l is the lower guess and h_u is the upper guess for the value of h at eta=0. H_l and H_u will store the values of h at eta=ETA for the lower and upper guesses respectively.

        if (j == 0) {
            h_l = 0.2; h_u = 0.8; // 1: Blasius (Root ~ 0.332)
        } else if (j == 1) {
            h_l = 1.1; h_u = 1.5; // 2: Stagnation (Root ~ 1.232)
        } else {
            h_l = 1.14; h_u = 1.16; // 3: Convergent Channel (Root ~ 1.154)
        }

        // Create three vectors f, g, h to store the values of the functions at each step. The size of each vector is n+1 to accommodate the initial value and n steps.
        std::vector<long double> f(n+1);
        std::vector<long double> g(n+1);
        std::vector<long double> h(n+1);
    
        double error = 1.0; // Initialize error to a large value to start the iteration
        int iter = 0; // Iteration counter for the shooting method

        // Initialize the first elements of the vectors f, g, h with the initial conditions. f[0] is set to 0, g[0] is set to 0, and h[0] is set to 0.332.
        f[0]=0;
        g[0]=0;
        h[0]=h_l; // Start with the lower guess for h at eta=0 

        long double h_r, H_r; // h_r is the root approximation for h at eta=0, and H_r is the corresponding value of h at eta=ETA for the root approximation.
        long double G_l, G_u, G_r; // G_l, G_u, G_r are the values of g at eta=ETA for the lower guess, upper guess, and root approximation respectively. We want to find the root approximation such that G_r is close to 1, which is the boundary condition at eta=ETA.

        //k11, k12, k13, k14 for the first function f, k21, k22, k23, k24 for the second function g, and k31, k32, k33, k34 for the third function h at each step. 
        //The values of f[i+1], g[i+1], and h[i+1] are then updated using the weighted average of these slopes according to the 4th order Runge-Kutta method.

        for(int i=0; i<n; i++){
            k11=index*g[i];
            k12=index*h[i];
            k13=index*(h[i]*f[i]*(-1)*alpha[j]-beta[j]*(1-pow(g[i], 2)));
        
            k21=index*(g[i]+k12/2);
            k22=index*(h[i]+k13/2);
            k23=index*((-1)*(h[i]+k13/2)*(f[i]+k11/2)*(alpha[j])-beta[j]*(1-pow(g[i]+k12/2, 2)));
        
            k31 = index * (g[i] + k22 / 2.0);
            k32 = index * (h[i] + k23 / 2.0);
            k33 = index * (-alpha[j] * (h[i] + k23 / 2.0) * (f[i] + k21 / 2.0) - beta[j] * (1 - pow(g[i] + k22 / 2.0, 2)));
        
            k14 = index * (g[i] + k32);
            k24 = index * (h[i] + k33);
            k34 = index * (-alpha[j] * (h[i] + k33) * (f[i] + k31) - beta[j] * (1 - pow(g[i] + k32, 2)));
        
            f[i+1] = f[i] + (1.0 / 6.0) * (k11 + 2 * k21 + 2 * k31 + k14);
            g[i+1] = g[i] + (1.0 / 6.0) * (k12 + 2 * k22 + 2 * k32 + k24);
            h[i+1] = h[i] + (1.0 / 6.0) * (k13 + 2 * k23 + 2 * k33 + k34);

        }
    
        H_l=h[n]; // Store the value of h at eta=ETA for the lower guess
        G_l=g[n]; // Store the value of g at eta=ETA for the lower guess

        h[0]=h_u; // Now start with the upper guess for h
        f[0]=0; // Reset f[0] to 0 for the new guess
        g[0]=0; // Reset g[0] to 0 for the new guess

        for(int i=0; i<n; i++){
            k11=index*g[i];
            k12=index*h[i];
            k13=index*(h[i]*f[i]*(-1)*alpha[j]-beta[j]*(1-pow(g[i], 2)));
        
            k21=index*(g[i]+k12/2);
            k22=index*(h[i]+k13/2);
            k23=index*((-1)*(h[i]+k13/2)*(f[i]+k11/2)*(alpha[j])-beta[j]*(1-pow(g[i]+k12/2, 2)));
        
            k31 = index * (g[i] + k22 / 2.0);
            k32 = index * (h[i] + k23 / 2.0);
            k33 = index * (-alpha[j] * (h[i] + k23 / 2.0) * (f[i] + k21 / 2.0) - beta[j] * (1 - pow(g[i] + k22 / 2.0, 2)));
        
            k14 = index * (g[i] + k32);
            k24 = index * (h[i] + k33);
            k34 = index * (-alpha[j] * (h[i] + k33) * (f[i] + k31) - beta[j] * (1 - pow(g[i] + k32, 2)));
        
            f[i+1] = f[i] + (1.0 / 6.0) * (k11 + 2 * k21 + 2 * k31 + k14);
            g[i+1] = g[i] + (1.0 / 6.0) * (k12 + 2 * k22 + 2 * k32 + k24);
            h[i+1] = h[i] + (1.0 / 6.0) * (k13 + 2 * k23 + 2 * k33 + k34);
        }

        H_u=h[n]; // Store the value of h at eta=ETA for the upper guess
        G_u=g[n]; // Store the value of g at eta=ETA for the upper guess


        // Regula falsi method iteration

        do
        {
        
            // Calculate the root approximation using the formula

            h_r=((G_l-1)*h_u-(G_u-1)*h_l)/(G_l-1-G_u+1); // Calculate the root approximation for h at eta=0 using the regula falsi formula based on the values of G at eta=ETA for the lower and upper guesses
            h[0]=h_r; // Set the initial value of h to the root approximation for the next iteration
            f[0]=0; // Reset f[0] to 0 for the new guess
            g[0]=0; // Reset g[0] to 0 for the new guess


            for(int i=0; i<n; i++){
                k11=index*g[i];
                k12=index*h[i];
                k13=index*(h[i]*f[i]*(-1)*alpha[j]-beta[j]*(1-pow(g[i], 2)));
            
                k21=index*(g[i]+k12/2);
                k22=index*(h[i]+k13/2);
                k23=index*((-1)*(h[i]+k13/2)*(f[i]+k11/2)*(alpha[j])-beta[j]*(1-pow(g[i]+k12/2, 2)));
            
                k31 = index * (g[i] + k22 / 2.0);
                k32 = index * (h[i] + k23 / 2.0);
                k33 = index * (-alpha[j] * (h[i] + k23 / 2.0) * (f[i] + k21 / 2.0) - beta[j] * (1 - pow(g[i] + k22 / 2.0, 2)));
        
                k14 = index * (g[i] + k32);
                k24 = index * (h[i] + k33);
                k34 = index * (-alpha[j] * (h[i] + k33) * (f[i] + k31) - beta[j] * (1 - pow(g[i] + k32, 2)));
        
                f[i+1] = f[i] + (1.0 / 6.0) * (k11 + 2 * k21 + 2 * k31 + k14);
                g[i+1] = g[i] + (1.0 / 6.0) * (k12 + 2 * k22 + 2 * k32 + k24);
                h[i+1] = h[i] + (1.0 / 6.0) * (k13 + 2 * k23 + 2 * k33 + k34); 
            }

            H_r=h[n]; // Store the value of h at eta=ETA for the root approximation
            G_r=g[n]; // Store the value of g at eta=ETA for the root approximation

            // Update the bounds based on the sign of the function at the root approximation
        
            if ((G_r-1)*(G_u-1)<0)
            {
            
                error=std::abs((h_r-h_u)/h_r);
                h_l=h_r;
                H_l=H_r;
                G_l=G_r;
            }
            else if ((G_r-1)*(G_l-1)<0)
            {

                error=std::abs((h_r-h_l)/h_r);
                h_u=h_r;
                H_u=H_r;
                G_u=G_r;
            }

            // If the function value at the root approximation is zero, we have found the exact root

            else
            {
                std::cout<<"The root is: "<<G_r<<std::endl;
                break;
            }

            iter++; // Increment the iteration counter

            std::cout<<"Iteration: "<<iter<<"\t"<<"u/U: "<<G_r<<"\t"<<"f'': "<<h_r<<"\t"<<"error: "<<error<<std::endl; // Print the current iteration details

        
        } while (iter < max_iter && error > tol); // Continue iterating until convergence or maximum iterations reached

        // --- RUNGE-KUTTA DETAYLI TABLO ÇIKTISI ---
        std::cout << "\n--- Case " << j+1 << " (alpha=" << alpha[j] << ", beta=" << beta[j] 
                  << ") | Solved in " << iter << " iterations ---\n";
        std::cout << "  eta  |      f      |     f' (g)  |   f'' (h_r) \n";
        std::cout << "-------------------------------------------------\n";
        
        // Adım aralığı (index) = 0.001 olduğu için her 500 adımda bir yazdırıyoruz.
        // Bu sayede eta tabloda 0, 0.5, 1.0, 1.5 ... şeklinde temiz bir şekilde ilerler.
        for(int i=0; i<=n; i++){
            if (i % 5000 == 0 || i == n) {
                long double current_eta = eta + i * index;
                
                std::cout << std::fixed << std::setprecision(2) << current_eta << "  |  "
                          << std::fixed << std::setprecision(5) << f[i] << "  |  "
                          << g[i] << "  |  "
                          << h[i] << "\n";
            }
        }
        std::cout << "-------------------------------------------------\n\n";


    
    }

    return 0;  

}


