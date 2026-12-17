
 void metropolis_one_step(
		 int ***lattice1,
		 int ***lattice2,
		 int N,
		 double temperature,
         gsl_rng *k);


double calculate_energy(
		int ***lattice,
		int N);

int **
create_2D_array(
                unsigned int row_size,
                unsigned int column_size
               );

void
destroy_2D_array(
		int**);


double calculate_r(
		int ***lattice1,
		int ***lattice2,
		int N);


void
multiplication_with_constant(
                             double *res,
                             double *v,
                             double constant,
                             unsigned int len);

double
average(
        double *v1,
        unsigned int len);


double
dot_product(
            double *v1,
            double *v2,
            unsigned int len);

double variance(
		double *v1, 
		unsigned int len);

double calculate_p(
		int ***lattice,
		int N
		);

double autocorrelation(double *data,
                       int data_len,
                       int time_lag_ind,
                       double mean,
                       double var);
	
double calculate_energy_mc(
        int ***lattice1,
        int ***lattice2,
        int N);

 void metropolis_one_step_mc(
		 int ***lattice1,
		 int ***lattice2,
		 int N,
		 double temperature,
         gsl_rng *k);

