#include <stdlib.h>
#include <math.h>
#include <gsl/gsl_rng.h>
#include "attempt.h"
#include <stdio.h>

#define PI 3.141592653589


result_t_mc MC_with_importance_sampling(int N, gsl_rng *k)
{
    result_t_mc result;
    result.integral = 0.0; // Write the integral here
    result.error = 0.0;// Write the error here
    double sum_g = 0; //sum of g(x)=f(x)/p(x)
    double sum_gg = 0; //sum of g(x)*g(x)



    FILE *file = fopen("samples.dat", "w");

    for (unsigned int i = 0; i<N; i++){

        double u = gsl_rng_uniform(k); //u is a random number between 0 and 1
        double x = acos(1.0 - 2.0 * u) / PI; //x is the inverse
        double f = x * (1.0 - x);
        double p = (PI/2.0) * sin(PI * x); //p is normalized with pi/2
        double g = f/p;

        fprintf(file, "%f\n", x);

        sum_g += g;
        sum_gg += g * g;
        
        
    }

    result.integral = sum_g / N;  
    double var = sum_gg /N - (sum_g/N)* (sum_g/N); //variance of g(x)
    result.error = sqrt(var/N); //error

    fclose(file);

    

    return result;
}




result_t_mc MC_without_importance_sampling(int N, gsl_rng *k)
{
    result_t_mc result;
    result.integral = 0.0; // Write the integral here
    result.error = 0.0;// Write the error here

    double sum = 0;
    double sum_error = 0;

    for (unsigned int i = 0; i<N; i++){
        double x = gsl_rng_uniform(k);
        double f = x * (1.0 - x);

        sum += f;
        sum_error += f * f;
    }

    result.integral = sum / N;
    double var_f = sum_error /N - sum * sum /(N*N);
    result.error = sqrt(var_f /N);

    

    return result;
}





double weight(
              double *x)
{
    return exp(-(x[0]*x[0] + x[1]*x[1] + x[2]*x[2]));

    //return 0;
}


double function(
                double *x)
{
    return x[0]*x[0] + x[0]*x[0]*x[1]*x[1] + x[0]*x[0]*x[1]*x[1]*x[2]*x[2];

    //return 0;
}



 result_t MCMC_step_displace_all(
                                 double *x,
                                 double delta,
                                 gsl_rng *k)
{
    result_t result; 
    result.weight = 0.0;
    result.function_value = 0.0;
    result.accepted = 0;

    double old_x[3] = {x[0],x[1],x[2]};  //save the old x
    double w_old = weight(x); //old weight

    double new_x[3];
    for (unsigned int i=0; i<3; i++){
        new_x[i] = old_x[i] + delta * (gsl_rng_uniform(k) - 0.5);
    }

    double w_new = weight(new_x);

    double acceptance = fmin(1.0, w_new/w_old);

    double u = gsl_rng_uniform(k);

    if (u < acceptance){
        x[0] = new_x[0];
        x[1] = new_x[1];
        x[2] = new_x[2];
        result.accepted = 1.0;
    }

    else {
        x[0] = old_x[0];
        x[1] = old_x[1];
        x[2] = old_x[2];
        result.accepted = 0.0;
    }

    result.weight = weight(x);
    result.function_value = function(x);


    return result;
}
