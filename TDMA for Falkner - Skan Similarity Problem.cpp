

#include <iostream>
#include <cmath> // for using mathematical functions like pow and sqrt
#include <vector> // for using vector data structure
#include <iomanip> // for using std::setprecision and std::fixed for formatted output


// This program solves linearized third order boundary value type ODE by using TDMA algorithm

int main(){

    //Coefficients for Folkner-Skan Similarty Solution
    double alpha[3] = {0.5, 1.0, 0};
    double beta[3]={0, 1, 1};

    double tol=1e-4; // Tolerance for convergence
    int max_iter=100; // Maximum number of iterations 
     

    long double eta=0, ETA=5, delta_eta=0.01; // eta is the initial value, ETA is the final value, delta_eta is the step size
    int n=std::round((ETA-eta)/delta_eta)+1; // n is the number of steps, calculated by dividing the total interval (ETA-eta) by the step size (delta_eta)

    
    // Initialize the coefficients a, b, c, d for the TDMA algorithm based on the linearized ODE and the boundary conditions.

    for(int j=0; j<3; j++){

        std::vector<long double> a(n, 0), b(n, 0), c(n, 0), d(n, 0); // Coefficients for the TDMA algorithm, a is the main diagonal, b is the super-diagonal, c is the sub-diagonal, and d is the right-hand side vector
        std::vector<long double> f(n, 0), g_plus(n, 0), g(n, 0); // The terms obtained from linearizing the ODE


        g[n-1]=1; // Boundary condition for g at eta=ETA, g is set to 1 at the last point
        f[0]=0; // Initial condition for f at eta=0
        g_plus[0]=0; // Initial condition for g_plus at eta=0
        g_plus[n-1]=1; // Boundary condition for g_plus at eta=ETA, g_plus is set to 1 at the last point
        
        double rms_error=1; // Initialize RMS error to a large value to start the iteration
        
        c[0]=0; // Sub-diagonal coefficient for the first equation is zero due to boundary condition
        b[n-1]=0; // Super-diagonal coefficient for the last equation is zero due to boundary condition

        // Initial guess for g_plus based on an exponential function, which satisfies the boundary conditions at eta=0 and eta=ETA

        for(int i=1; i<n-1; i++){
            g_plus[i]=1-exp(-(i)*delta_eta); 
        } 

        // Calculate f using the trapezoidal rule for integration

        f[0]=0; // Initial condition for f at eta=0 
        
       
       
        int iter=0; // Iteration counter for the TDMA algorithm
        
        do{

            //Assign the coefficients a, b, c, d for the TDMA algorithm based on the current guess of g_plus and the linearized ODE. 

            
             for (int i = 0; i < n-1; i++) {
                f[i+1] = f[i] + (delta_eta / 2.0) * (g_plus[i] + g_plus[i+1]);
            }
            
            
            for(int i=1; i<n-1; i++){

                a[i]=-2*pow(delta_eta,-2)-2*beta[j]*g_plus[i]; // Main diagonal coefficient for TDMA
                b[i]=pow(delta_eta,-2)+alpha[j]*f[i]/(2*delta_eta); // Super-diagonal coefficient for TDMA
                c[i]=pow(delta_eta,-2)-alpha[j]*f[i]/(2*delta_eta); // Sub-diagonal coefficient for TDMA
                d[i]=(pow(g_plus[i],2)+1)*beta[j]*(-1); // Right-hand side vector for TDMA

            }

            // Boundary conditions for the first and last equations in the TDMA system
            d[1] = d[1] - c[1]*g[0];         // g[0] = 0
            d[n-2] = d[n-2] - b[n-2]*g[n-1]; // g[n-1] = 1

            //Forward elimination step of the TDMA algorithm to modify the coefficients a, b, c, d for the upper triangular form

            for(int i=2; i<n-1; i++){
                long double m=c[i]/a[i-1]; // Multiplier for the elimination step
                a[i]=a[i]-m*b[i-1]; // Update the main diagonal coefficient
                d[i]=d[i]-m*d[i-1]; // Update the right-hand side vector
            }

            // Back substitution step of the TDMA algorithm to solve for g

            g[n-2]=d[n-2]/a[n-2]; // Solve for the second last element of g

            for(int i=n-3; i>=1; i--){
                g[i]=(d[i]-b[i]*g[i+1])/a[i]; // Solve for g[i] using back substitution
            }

            // Calculate the RMS error between the current guess g_plus and the newly computed g to check for convergence

            long double sum_error=0; // Initialize the sum of squared errors

            for(int i=0; i<n; i++){
                sum_error+=pow(g_plus[i]-g[i], 2); // Accumulate the squared error
            }

            rms_error=sqrt(sum_error/n); // Calculate the RMS error

            // Update g_plus with the newly computed g for the next iteration
            for(int i=0; i<n; i++){
                g_plus[i]=g[i]; // Update g_plus to the new values of g
            }

            iter++; // Increment the iteration counter

        }while(iter<max_iter && rms_error>tol); // Continue iterating until convergence or maximum iterations reached

    
        // PRINTING TO CONSOLE AND f'' CALCULATION

        // Calculate f'' (f_double_prime) using finite differences
        std::vector<long double> f_double_prime(n, 0.0);

        // Central Difference for internal nodes (2nd order accuracy)
        for(int i=1; i<n-1; i++){
            f_double_prime[i] = (g[i+1] - g[i-1]) / (2.0 * delta_eta);
        }

        // Forward Difference for the lower boundary (i=0)
        f_double_prime[0] = (-3.0 * g[0] + 4.0 * g[1] - g[2]) / (2.0 * delta_eta);

        // Backward Difference for the upper boundary (i=n-1)
        f_double_prime[n-1] = (3.0 * g[n-1] - 4.0 * g[n-2] + g[n-3]) / (2.0 * delta_eta);

        // Print table to console (Remember to #include <iomanip> at the top of your file)
        std::cout << "\n--- Case " << j+1 << " (alpha=" << alpha[j] << ", beta=" << beta[j] 
                  << ") | Solved in " << iter << " iterations ---\n";
        std::cout << "  eta  |      f      |     f' (g)  |     f''     \n";
        std::cout << "-------------------------------------------------\n";
        
        // Print every 100th step to avoid flooding the terminal, plus the final point
        for(int i=0; i<n; i++){
            if (i % 50 == 0 || i == n - 1) {
                long double current_eta = eta + i * delta_eta;
                
                std::cout << std::fixed << std::setprecision(2) << current_eta << "  |  "
                          << std::fixed << std::setprecision(5) << f[i] << "  |  "
                          << g[i] << "  |  "
                          << f_double_prime[i] << "\n";
            }
        }
        std::cout << "-------------------------------------------------\n\n";

    } // End of j loop

    return 0;
      
}

  


