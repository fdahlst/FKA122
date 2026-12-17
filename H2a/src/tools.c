#include <stdlib.h>
#include <math.h>
#include <gsl/gsl_rng.h>
#include <stdio.h>

#define PI 3.141592653589
#define KB 8.61713e-5

double calculate_p(
		int ***lattice,
		int N
		){
	int cu_count = 0;
	for(int ix = 0; ix<N+1; ++ix)
		for(int jx = 0; jx<N+1; ++jx)
			for(int zx = 0; zx <N+1;++zx)
				if(lattice[ix][jx][zx]==0) //0 = Cu
					++cu_count;
	double N_atoms = (N+1)*(N+1)*(N+1);
	return(2.*(double)cu_count/(double)N_atoms - 1.);

}

double calculate_energy(
		int ***lattice,
		int N
		){
	int cu_count = 0;
	for(int ix = 0; ix<N+1; ++ix)
		for(int jx = 0; jx<N+1; ++jx)
			for(int zx = 0; zx <N+1;++zx)
				if(lattice[ix][jx][zx]==0) //0 = Cu
					++cu_count;
	double N_atoms = (N+1)*(N+1)*(N+1);
	double P = 2.*(double)cu_count/N_atoms - 1.;
	double N_cucu = 2*(1-P*P)*N_atoms;
	double N_znzn = 2*(1-P*P)*N_atoms;
	double N_cuzn = 4*(1+P*P)*N_atoms;

	double E_cucu = -436*1e-3;
	double E_cuzn = -294*1e-3;
	double E_znzn = -113*1e-3;

	double E = N_cucu*E_cucu+N_znzn*E_znzn+N_cuzn*E_cuzn;
	return E;
}

 void metropolis_one_step(
		 int ***lattice1,
		 int ***lattice2,
		 int N,
		 double temperature,
         gsl_rng *k)
{
	double E_start = calculate_energy(lattice1, N);
	
	//Randomize two atoms to switch
	int x1, y1, z1, x2, y2, z2;
	do{
		x1 = gsl_rng_uniform_int(k,N+1); 
		y1 = gsl_rng_uniform_int(k,N+1); 
		z1 = gsl_rng_uniform_int(k,N+1);

		x2 = gsl_rng_uniform_int(k,N+1); 
		y2 = gsl_rng_uniform_int(k,N+1); 
		z2 = gsl_rng_uniform_int(k,N+1);

		if(lattice1[x1][y1][z1] != lattice2[x2][y2][z2]){
			int temp = lattice1[x1][y1][z1];
			lattice1[x1][y1][z1] = lattice2[x2][y2][z2];
			lattice2[x2][y2][z2] = temp;
		}
	}
	while(lattice1[x1][y1][z1]==lattice2[x2][y2][z2]);
	
	double E_end = calculate_energy(lattice1, N);
	double alpha = exp(-(E_end-E_start)/(KB*temperature));
	
	if(alpha<1.){
		double u = gsl_rng_uniform(k);
		if(u>=alpha){
			int temp = lattice1[x1][y1][z1];
			lattice1[x1][y1][z1] = lattice2[x2][y2][z2];
			lattice2[x2][y2][z2] = temp;
		}
	}
}


int **
create_2D_array(
                unsigned int row_size,
                unsigned int column_size
               )
{
	int *array_entries = malloc(sizeof(int)*row_size*column_size);
    int **array = malloc(sizeof(int*)*row_size);
	for(int ix = 0; ix<row_size; ++ix)
		array[ix]=&array_entries[ix*column_size];

    return array;
}

void
destroy_2D_array(
                 int **array 
                ){
	free(array[0]);
	free(array);
}


double calculate_r(
		int ***lattice1,
		int ***lattice2,
		int N
		){
	double r = 0.;
	for(int ix = 0; ix<N+1;++ix)
		for(int jx = 0; jx<N+1;++jx)
			for(int kx = 0; kx<N+1;++kx){
				int q = 0;
				for(int dx = 0; dx<2;++dx)
					for(int dy = 0; dy<2;++dy)
						for(int dz = 0; dz<2;++dz){
							int x = (ix+dx)%(N+1);
							int y = (jx+dy)%(N+1);
							int z = (kx+dz)%(N+1);
							if(lattice1[ix][jx][kx]!=lattice2[x][y][z])
								++q;
						}
				r+=(double)(q-4)/4.;
			}
	r/=(N+1)*(N+1)*(N+1);
	return r;
}

void
multiplication_with_constant(
                             double *res,
                             double *v,
                             double constant,
                             unsigned int len)
{
	for(int ix = 0; ix<len;++ix)
		res[ix] = v[ix]*constant;

}

double
average(
        double *v1,
        unsigned int len
       )
{
	double sum = 0.;
	for(int ix = 0; ix<len; ++ix)
		sum += v1[ix];
	sum/=len;
    return sum;
}


double
dot_product(
            double *v1,
            double *v2,
            unsigned int len
           )
{
	double sum = 0.;
	for(int ix = 0; ix<len; ++ix)
		sum += v1[ix]*v2[ix];
    return sum;
}

void
addition_with_constant(
                       double *res,
                       double *v,
                       double constant,
                       unsigned int len)
{
	for(int ix = 0; ix<len;++ix)
		res[ix] = v[ix]+constant;

}
double variance(
		double *v1, 
		unsigned int len)
{
    double avg = average(v1, len);
    double sum = 0.;
    for (int ix = 0; ix < len; ++ix) {
        double d = v1[ix] - avg;
        sum += d * d;
    }
    return sum / len;
}
double autocorrelation(double *data,
                       int data_len,
                       int time_lag_ind,
                       double mean,
                       double var)
{
    double product_sum = 0.0;

    for (int i = 0; i < data_len - time_lag_ind; i++) {

        double deviation1 = data[i] - mean;
        double deviation2 = data[i + time_lag_ind] - mean;

        product_sum += deviation1 * deviation2;
    }

    double product_average =
        product_sum / (data_len - time_lag_ind);

    return product_average / var;
}

double calculate_energy_mc(
        int ***lattice1,
        int ***lattice2,
        int N)
{
    int N_cucu = 0;
    int N_znzn = 0;
    int N_cuzn = 0;

    for (int ix = 0; ix < N+1; ++ix) {
        for (int jx = 0; jx < N+1; ++jx) {
            for (int kx = 0; kx <N+1; ++kx) {
                int atom1 = lattice1[ix][jx][kx];
                for (int dx = 0; dx < 2; ++dx) {
                    int x = (ix + dx) % (N+1);
                    for (int dy = 0; dy < 2; ++dy) {
                        int y = (jx + dy) % (N+1);
                        for (int dz = 0; dz < 2; ++dz) {
                            int z = (kx + dz) % (N+1);
                            int atom2 = lattice2[x][y][z];

                            if (atom1 == 0 && atom2 == 0)
                                ++N_cucu;
                            else if (atom1 == 1 && atom2 == 1)
                                ++N_znzn;
                            else
                                ++N_cuzn;
                        }
                    }
                }
            }
        }
    }

    double E_cucu = -0.436; 
    double E_cuzn = -0.294; 
    double E_znzn = -0.113; 

    return N_cucu * E_cucu + N_znzn * E_znzn + N_cuzn * E_cuzn;
}

 void metropolis_one_step_mc(
		 int ***lattice1,
		 int ***lattice2,
		 int N,
		 double temperature,
         gsl_rng *k)
{
	double E_start = calculate_energy_mc(lattice1,lattice2, N);
	
	//Randomize two atoms to switch
	int x1, y1, z1, x2, y2, z2;
	do{
		x1 = gsl_rng_uniform_int(k,N+1); 
		y1 = gsl_rng_uniform_int(k,N+1); 
		z1 = gsl_rng_uniform_int(k,N+1);

		x2 = gsl_rng_uniform_int(k,N+1); 
		y2 = gsl_rng_uniform_int(k,N+1); 
		z2 = gsl_rng_uniform_int(k,N+1);

		if(lattice1[x1][y1][z1] != lattice2[x2][y2][z2]){
			int temp = lattice1[x1][y1][z1];
			lattice1[x1][y1][z1] = lattice2[x2][y2][z2];
			lattice2[x2][y2][z2] = temp;
		}
	}
	while(lattice1[x1][y1][z1]==lattice2[x2][y2][z2]);
	
	double E_end = calculate_energy_mc(lattice1,lattice2, N);
	double alpha = exp(-(E_end-E_start)/(KB*temperature));
	
	if(alpha<1.){
		double u = gsl_rng_uniform(k);
		if(u>=alpha){
			int temp = lattice1[x1][y1][z1];
			lattice1[x1][y1][z1] = lattice2[x2][y2][z2];
			lattice2[x2][y2][z2] = temp;
		}
	}
}


