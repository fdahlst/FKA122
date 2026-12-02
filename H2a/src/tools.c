#include <stdlib.h>
#include <math.h>
#include <gsl/gsl_rng.h>
#include "attempt.h"
#include <stdio.h>

#define PI 3.141592653589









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


double calculate_energy(
		int ***lattice,
		int N
		){
	int count = 0;
	for(int ix = 0; ix<N+1; ++ix)
		for(int jx = 0; jx<N+1; ++jx)
			for(int zx = 0; zx <N+1;++zx)
				if(lattice[ix][iy][iz]==0)
					++count;
	double P = 2.*(double)count/(double)N - 1.;
	double N_cucu = 2*(1-P*P)*N;
	
	


}

 void metropolis_one_step(
		 int ***lattice1,
		 int ***lattice2,
		 int N,
         gsl_rng *k)
{
	//Randomize two atoms to switch
	{
		int x, y, z;
		do{
			x = gsl_rng_uniform_int(k,N+1); 
			y = gsl_rng_uniform_int(k,N+1); 
			z = gsl_rng_uniform_int(k,N+1);

			if(lattice1[x][y][z] != lattice2[x][y][z]){
				int temp = lattice1[x][y][z];
				lattice1[x][y][z] = lattice2[x][y][z];
				lattice2[x][y][z] = temp;
			}
		}
		while(lattice1[x][y][z]==lattice2[x][y][z]);
	}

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
