#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <gsl/gsl_rng.h>
#include <time.h>
#include "tools.h"

#define KB 8.61713e-5

int
run(
    int argc,
    char *argv[]
   )
{

	int N = 10;
	int ***lattice1 = malloc((N+1)*sizeof(int**));
	int ***lattice2 = malloc((N+1)*sizeof(int**));
	double temperatures[] = {400.,500.,700.,1000.,906.};
	int cu = 0;
	int zn = 1;
	int steps = 1e6;
	int steps_eq = 5e4;
	int total_steps = steps+steps_eq;
	double *energies = malloc(sizeof(double)*total_steps);
for(int temp_index = 0; temp_index < 5; ++temp_index){
	double temperature = temperatures[temp_index];

	for(int ix = 0; ix < N+1; ++ix){
		lattice1[ix] = create_2D_array(N+1,N+1);
		lattice2[ix] = create_2D_array(N+1,N+1);
	}	
	for(int ix = 0; ix < N+1; ++ix)
		for(int jx = 0; jx < N+1; ++jx)
			for(int kx = 0; kx < N+1; ++kx){
				lattice1[ix][jx][kx] = cu;
				lattice2[ix][jx][kx] = zn;
			}

	const gsl_rng_type *T;
	gsl_rng *r;
	gsl_rng_env_setup();
	T = gsl_rng_default;
	r = gsl_rng_alloc(T);
	gsl_rng_set(r, time(NULL)); 

	//simulation loop
	for(int ix = 0; ix<total_steps; ++ix){
		energies[ix] = calculate_energy(lattice1,N);
		metropolis_one_step(lattice1,lattice2,N,temperature,r);
	}

	//save energies as csv
	char filename[64];
	snprintf(filename, sizeof(filename), "data/task2/energies_%i.csv", (int)temperature);
	FILE *fp = fopen(filename,"w");
	for(int ix = 0; ix < total_steps; ++ix){
		fprintf(fp,"%f",energies[ix]);
		if(ix != total_steps-1)
			fprintf(fp,",");
	}
	fclose(fp);
}	
	for(int ix = 0; ix < N+1; ++ix){
		destroy_2D_array(lattice1[ix]);
		destroy_2D_array(lattice2[ix]);
	}
	free(lattice1);
	free(lattice2);
	free(energies);
    return 0;
}


int
run2(
    int argc,
    char *argv[]
   )
{

	int N = 10;
	int ***lattice1 = malloc((N+1)*sizeof(int**));
	int ***lattice2 = malloc((N+1)*sizeof(int**));
	int cu = 0;
	int zn = 1;
	int steps = 5e5;
	int steps_eq = 1e5;
	int total_steps = steps+steps_eq;

	int dT = 10;
	int max_temp = 1000+dT;
	int min_temp = 300;
	int N_temp = (max_temp-min_temp)/dT;

	double *energies = malloc(sizeof(double)*steps);
	double *rs = malloc(sizeof(double)*steps);
	double *c = malloc(sizeof(double)*steps);
	double *p = malloc(sizeof(double)*steps);

	double *S_energies_block = malloc(sizeof(double)*(N_temp));
	double *S_r_block = malloc(sizeof(double)*(N_temp));
	double *S_c_block = malloc(sizeof(double)*(N_temp));
	double *S_p_block = malloc(sizeof(double)*(N_temp));

	double *S_r_corr = malloc(sizeof(double)*(N_temp));
	double *S_energies_corr = malloc(sizeof(double)*(N_temp));
	double *S_c_corr = malloc(sizeof(double)*(N_temp));
	double *S_p_corr = malloc(sizeof(double)*(N_temp));

	double *p_mean = malloc(sizeof(double)*(N_temp));
	double *c_mean = malloc(sizeof(double)*(N_temp));
	double *U_mean = malloc(sizeof(double)*(N_temp));
	double *r_mean = malloc(sizeof(double)*(N_temp));

	for(int ix = 0; ix < N+1; ++ix){
		lattice1[ix] = create_2D_array(N+1,N+1);
		lattice2[ix] = create_2D_array(N+1,N+1);
	}

for(int temperature = min_temp; temperature < max_temp; temperature+=dT){
	printf("Temperature %d/%d\n",temperature,max_temp-dT);
	int index = (temperature - min_temp) / dT;

	//Initialize at 0=k (perfect order)
	for(int ix = 0; ix < N+1; ++ix)
		for(int jx = 0; jx < N+1; ++jx)
			for(int kx = 0; kx < N+1; ++kx){
				lattice1[ix][jx][kx] = cu;
				lattice2[ix][jx][kx] = zn;
			}

	const gsl_rng_type *T;
	gsl_rng *r;
	gsl_rng_env_setup();
	T = gsl_rng_default;
	r = gsl_rng_alloc(T);
	gsl_rng_set(r, time(NULL)); 

	//equlibration loop
	for(int ix = 0; ix<steps_eq; ++ix){
		metropolis_one_step_mc(lattice1,lattice2,N,temperature,r);
	}

	//simulation loop
	for(int ix = 0; ix<steps; ++ix){
		energies[ix] = calculate_energy_mc(lattice1,lattice2,N);
		rs[ix] = calculate_r(lattice1,lattice2,N);
		p[ix] = calculate_p(lattice1,N);
		metropolis_one_step_mc(lattice1,lattice2,N,temperature,r);
	}
	printf("simulation loop done\n");	
	double f_energy_mean = average(energies,steps);

	//calculate C
	for(int ix = 0; ix<steps; ++ix){
		double dE = energies[ix] - f_energy_mean;
		c[ix] = (dE*dE)/(KB*temperature*temperature);
	}
	
	int block_size = 5e3;
	int n_blocks = steps/block_size;
	double *F_energy = malloc(sizeof(double)*n_blocks);
	double *F_r = malloc(sizeof(double)*n_blocks);
	double *F_c = malloc(sizeof(double)*n_blocks);
	double *F_p = malloc(sizeof(double)*n_blocks);

	for(int ix = 0; ix < n_blocks; ++ix){
		F_energy[ix] = 0;
		F_r[ix] = 0;
		F_c[ix] = 0;
		F_p[ix] = 0;
		for(int jx = ix*block_size; jx < (ix+1)*block_size; ++jx){
			F_energy[ix] += energies[jx];
			F_r[ix] += rs[jx];
			F_c[ix] += c[jx];
			F_p[ix] += p[jx];
		}
		F_energy[ix]/=block_size;
		F_r[ix]/=block_size;
		F_c[ix]/=block_size;
		F_p[ix]/=block_size;
	}
	double F_energy_var = variance(F_energy,n_blocks);
	double F_r_var = variance(F_r,n_blocks);
	double F_c_var = variance(F_c,n_blocks);
	double F_p_var = variance(F_p,n_blocks);
	double f_energy_var = variance(energies,steps);
	double f_r_var = variance(rs,steps);
	double f_c_var = variance(c,steps);
	double f_p_var = variance(p,steps);

	S_energies_block[index] = block_size*F_energy_var/f_energy_var;
	S_r_block[index] = block_size*F_r_var/f_r_var;
	S_c_block[index] = block_size*F_c_var/f_c_var;
	S_p_block[index] = block_size*F_p_var/f_p_var;
	printf("block averaging done \n");

	int max_lag = block_size;
	double S_r = 1.;
	double f_r_mean = average(rs,steps);
	r_mean[index] = f_r_mean;
	int time_lag = 1;
	while(S_r>0.135 && time_lag < max_lag){
		S_r = autocorrelation(rs,steps,time_lag,f_r_mean,f_r_var);
		++time_lag;
	}
	S_r_corr[index] = time_lag;
	
	double S_energy = 1.;
	U_mean[index] = f_energy_mean;
	time_lag = 1;
	while(S_energy>0.135 && time_lag < max_lag){
		S_energy = autocorrelation(energies,steps,time_lag,f_energy_mean,f_energy_var);
		++time_lag;
	}
	S_energies_corr[index] = time_lag;

	double S_c = 1.;
	time_lag = 1;
	double f_c_mean = average(c, steps);
	c_mean[index] = f_c_mean;
	while(S_c>0.135 && time_lag < max_lag){
		S_c = autocorrelation(c,steps,time_lag,f_c_mean,f_c_var);
		++time_lag;
	}
	S_c_corr[index] = time_lag;
	
	double S_p = 1.;
	time_lag = 1;
	double f_p_mean = average(p,steps);
	p_mean[index] = f_p_mean;
	while(S_p>0.135 && time_lag < max_lag){
		S_p = autocorrelation(p,steps,time_lag,f_p_mean,f_p_var);
		++time_lag;
	}
	S_p_corr[index] = time_lag;
	printf("correlation function done\n");
}
	//save all mean values as csv
	FILE *fp = fopen("data/task3/energies.csv","w");
	for(int ix = 0; ix < (N_temp); ++ix){
		fprintf(fp,"%f",U_mean[ix]);
		if(ix != total_steps-1)
			fprintf(fp,",");
	}
	fclose(fp);
	fp = fopen("data/task3/p.csv","w");
	for(int ix = 0; ix < (N_temp); ++ix){
		fprintf(fp,"%f",p_mean[ix]);
		if(ix != total_steps-1)
			fprintf(fp,",");
	}
	fclose(fp);
	fp = fopen("data/task3/c.csv","w");
	for(int ix = 0; ix < (N_temp); ++ix){
		fprintf(fp,"%f",c_mean[ix]);
		if(ix != total_steps-1)
			fprintf(fp,",");
	}
	fclose(fp);
	fp = fopen("data/task3/r.csv","w");
	for(int ix = 0; ix < (N_temp); ++ix){
		fprintf(fp,"%f",r_mean[ix]);
		if(ix != total_steps-1)
			fprintf(fp,",");
	}
	fclose(fp);
	
	//save block averaged s values as csv
	fp = fopen("data/task3/S_u_block.csv","w");
	for(int ix = 0; ix < (N_temp); ++ix){
		fprintf(fp,"%f",S_energies_block[ix]);
		if(ix != total_steps-1)
			fprintf(fp,",");
	}
	fclose(fp);
	fp = fopen("data/task3/S_p_block.csv","w");
	for(int ix = 0; ix < (N_temp); ++ix){
		fprintf(fp,"%f",S_p_block[ix]);
		if(ix != total_steps-1)
			fprintf(fp,",");
	}
	fclose(fp);
	fp = fopen("data/task3/S_c_block.csv","w");
	for(int ix = 0; ix < (N_temp); ++ix){
		fprintf(fp,"%f",S_c_block[ix]);
		if(ix != total_steps-1)
			fprintf(fp,",");
	}
	fclose(fp);
	fp = fopen("data/task3/S_r_block.csv","w");
	for(int ix = 0; ix < (N_temp); ++ix){
		fprintf(fp,"%f",S_r_block[ix]);
		if(ix != total_steps-1)
			fprintf(fp,",");
	}
	fclose(fp);
	
	//save correlation function s values as csv
	fp = fopen("data/task3/S_u_corr.csv","w");
	for(int ix = 0; ix < (N_temp); ++ix){
		fprintf(fp,"%f",S_energies_corr[ix]);
		if(ix != total_steps-1)
			fprintf(fp,",");
	}
	fclose(fp);
	fp = fopen("data/task3/S_p_corr.csv","w");
	for(int ix = 0; ix < (N_temp); ++ix){
		fprintf(fp,"%f",S_p_corr[ix]);
		if(ix != total_steps-1)
			fprintf(fp,",");
	}
	fclose(fp);
	fp = fopen("data/task3/S_c_corr.csv","w");
	for(int ix = 0; ix < (N_temp); ++ix){
		fprintf(fp,"%f",S_c_corr[ix]);
		if(ix != total_steps-1)
			fprintf(fp,",");
	}
	fclose(fp);
	fp = fopen("data/task3/S_r_corr.csv","w");
	for(int ix = 0; ix < (N_temp); ++ix){
		fprintf(fp,"%f",S_r_corr[ix]);
		if(ix != total_steps-1)
			fprintf(fp,",");
	}
	fclose(fp);

	

	for(int ix = 0; ix < N+1; ++ix){
		destroy_2D_array(lattice1[ix]);
		destroy_2D_array(lattice2[ix]);
	}

	free(lattice1);
	free(lattice2);
	free(energies);
	free(rs);
	free(p);
	free(c);
	free(S_r_block);
	free(S_energies_block);
	free(S_p_block);
	free(S_c_block);
	free(S_r_corr);
	free(S_energies_corr);
	free(S_p_corr);
	free(S_c_corr);
	free(U_mean);
	free(r_mean);
	free(c_mean);
	free(p_mean);
    return 0;
}
