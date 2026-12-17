#include "attempt.h"
#include <gsl/gsl_rng.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#define KB 1.38e-8

int main(
	int argc,
	char *argv[]
		){
	double mass = 3.013*1e-5;
	double w0 = 19.468;
	double eta = 1.0/0.0485;
	double T = 297;

	double dt = 1e-3;
	double t = 1000.;
	int timesteps = t/dt;
	result_t *results = malloc(sizeof(result_t)*timesteps);
	results[0].position = 0.;
	results[0].velocity = 0.;

	const gsl_rng_type *A;
	gsl_rng *r;
	gsl_rng_env_setup();
	A = gsl_rng_default;
	r = gsl_rng_alloc(A);
	gsl_rng_set(r, time(NULL)); 

	//equibrilation loop
	for(int step = 0; step < 1e3; ++step){
		results[0] = BD3(results[0].position, results[0].velocity, w0, dt,eta,KB,mass,T,r);
	}
	
	//simulation loop
	for(int step = 1; step<timesteps; ++step){
		results[step] = BD3(results[step-1].position, results[step-1].velocity, w0, dt,eta,KB,mass,T,r);
	}

	FILE *fp = fopen("data/task3/positions_high_1.csv","w");
	for(int ix = 0; ix < timesteps; ++ix){
		fprintf(fp,"%f",results[ix].position);
		if(ix != timesteps-1)
			fprintf(fp,",");
	}
	fclose(fp);
	fp = fopen("data/task3/velocities_high_1.csv","w");
	for(int ix = 0; ix < timesteps; ++ix){
		fprintf(fp,"%f",results[ix].velocity);
		if(ix != timesteps-1)
			fprintf(fp,",");
	}
	fclose(fp);
	
}
