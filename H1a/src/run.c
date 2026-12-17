#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include "lattice.h"
#include "potential.h"
#include "tools.h"
#include <gsl/gsl_rng.h>
#include <time.h>
#include <gsl/gsl_randist.h>

int
run(
    int argc,
    char *argv[]
   )
{
    // Write your code here
    // This makes it possible to test
    // 100% of you code
	int N = 4;
	int n_atoms = 4*N*N*N;
	double lattice_const[] = {4.0, 4.01, 4.02, 4.03, 4.04, 4.05, 4.06, 4.07, 4.08}; //Å
	int lattice_const_len = sizeof(lattice_const)/sizeof(lattice_const[0]);
	double pot_energy[lattice_const_len];
	double **positions = create_2D_array(n_atoms,3);

	
	for(int ix = 0; ix < lattice_const_len; ++ix){
		//initialize positions
		init_fcc(positions,N,lattice_const[ix]);

		//calculate potential energy
		pot_energy[ix] = get_energy_AL(positions, N*lattice_const[ix],n_atoms)/(N*N*N);
	}
	FILE *fp= fopen("ex1_pot_energy.csv", "w");
	for(int ix = 0; ix<lattice_const_len; ++ix){
		fprintf(fp,"%f",pot_energy[ix]);
		if(ix != lattice_const_len-1)
			fprintf(fp,",");
	}
	fclose(fp);
	destroy_2D_array(positions);
    return 0;
}

int
run2(
    int argc,
    char *argv[]
   )
{
    // Write your code here
    // This makes it possible to test
    // 100% of you code
	int N = 4;
	int n_atoms = 4*N*N*N;
	double lattice_const = 4.03;
	double **positions = create_2D_array(n_atoms,3);
	double **accelerations = create_2D_array(n_atoms,3);
	double **velocities = create_2D_array(n_atoms,3);
	double **forces = create_2D_array(n_atoms,3);
	double displacement_const = 0.065;
	double mass_AL = 2.7963*1e-3;
	double total_time = 1;
	double dt = 1e-1;
	int timesteps = total_time/dt;
	double *total_energies = malloc(sizeof(double)*timesteps);
	double *kinetic_energies = malloc(sizeof(double)*timesteps);
	double *potential_energies = malloc(sizeof(double)*timesteps);

	const gsl_rng_type *T;
	gsl_rng *r;
	gsl_rng_env_setup();
	T = gsl_rng_default;
	r = gsl_rng_alloc(T);
	gsl_rng_set(r, time(NULL)); 



	//initial values
	init_fcc(positions,N,lattice_const);
	for(int ix = 0; ix<n_atoms; ++ix)
		for(int jx = 0; jx < 3; ++jx){
			positions[ix][jx] += lattice_const*displacement_const*(-1.0+2*gsl_rng_uniform(r));
			velocities[ix][jx] = 0;
		}
	get_forces_AL(forces,positions,N*lattice_const,n_atoms);
	calculate_acceleration(accelerations,forces,mass_AL,n_atoms);
	kinetic_energies[0] = calculate_kinetic_energy(velocities,mass_AL,n_atoms);
	potential_energies[0] = get_energy_AL(positions, N*lattice_const,n_atoms);
	total_energies[0] = kinetic_energies[0]+potential_energies[0];

	for(int ix = 1; ix < timesteps; ++ix){
		velocity_verlet_one_step(accelerations,positions,velocities,forces,mass_AL,dt,n_atoms,N,lattice_const);
		kinetic_energies[ix] = calculate_kinetic_energy(velocities, mass_AL, n_atoms);
		potential_energies[ix] = get_energy_AL(positions,N*lattice_const,n_atoms);
		total_energies[ix] = potential_energies[ix]+kinetic_energies[ix];
	}
	FILE *fp= fopen("ex2_pot_energy.csv", "w");
	for(int ix = 0; ix<timesteps; ++ix){
		fprintf(fp,"%f",potential_energies[ix]);
		if(ix != timesteps-1)
			fprintf(fp,",");
	}
	fclose(fp);

	fp= fopen("ex2_kin_energy.csv", "w");
	for(int ix = 0; ix<timesteps; ++ix){
		fprintf(fp,"%f",kinetic_energies[ix]);
		if(ix != timesteps-1)
			fprintf(fp,",");
	}
	fclose(fp);

	fp = fopen("ex2_tot_energy.csv","w");
	for(int ix = 0; ix<timesteps; ++ix){
		fprintf(fp,"%f",total_energies[ix]);
		if(ix != timesteps-1)
			fprintf(fp,",");
	}
	fclose(fp);



	free(kinetic_energies);
	free(potential_energies);
	free(total_energies);
	destroy_2D_array(forces);
	destroy_2D_array(positions);
	destroy_2D_array(accelerations);
	destroy_2D_array(velocities);
	gsl_rng_free(r);
    return 0;
}
int
run3(
    int argc,
    char *argv[]
   )
{
	int N = 4;
	int n_atoms = 4*N*N*N;
	double lattice_const = 4.03;
	double **positions = create_2D_array(n_atoms,3);
	double **accelerations = create_2D_array(n_atoms,3);
	double **velocities = create_2D_array(n_atoms,3);
	double **forces = create_2D_array(n_atoms,3);
	double mass_AL = 2.7963*1e-3;
	double total_time = 30;
	double dt = 1e-3;
	double T_eq = 700.+ 273.15; 
	double P_eq = 6.2415 * 1e-7; //1 bar
	double tau_T = 1.;
	double tau_P = 1.;
	double displacement_const = 0.065;
	int timesteps = total_time/dt;
	double *temperatures = malloc(sizeof(double)*timesteps);
	double *pressures = malloc(sizeof(double)*timesteps);
	double kappa_T = 2.219;
	double virial;
	double *kinetic_energies = malloc(sizeof(double)*timesteps);
	double *potential_energies = malloc(sizeof(double)*timesteps);
	double *lattice_constants = malloc(sizeof(double)*timesteps);	
	const gsl_rng_type *T;
	gsl_rng *r;
	gsl_rng_env_setup();
	T = gsl_rng_default;
	r = gsl_rng_alloc(T);
	gsl_rng_set(r, time(NULL)); 



	//initial values
	init_fcc(positions,N,lattice_const);
	for(int ix = 0; ix<n_atoms; ++ix)
		for(int jx = 0; jx < 3; ++jx){
			positions[ix][jx] += lattice_const*displacement_const*(-1.0+2*gsl_rng_uniform(r));
			velocities[ix][jx] = 0.;
		}
	get_forces_AL(forces,positions,N*lattice_const,n_atoms);
	calculate_acceleration(accelerations,forces,mass_AL,n_atoms);
	temperatures[0] = 1.;
	virial = get_virial_AL(positions,N*lattice_const,n_atoms);
	pressures[0] = P_eq*5*1e-4;

	kinetic_energies[0] = calculate_kinetic_energy(velocities,mass_AL,n_atoms);
	potential_energies[0] = get_energy_AL(positions,N*lattice_const,n_atoms);


	FILE *fp = fopen("data/task4/positions.csv","w");
	fprintf(fp, "%g, %g, %g, %g, %g, %g, %g, %g, %g \n",
			positions[0][0], positions[0][1],positions[0][2],
			positions[100][0], positions[100][1],positions[100][2],
			positions[n_atoms-1][0], positions[n_atoms-1][1],positions[n_atoms-1][2]);

	double T_target = T_eq;
	//run simulation
	for(int ix = 1; ix < timesteps; ++ix){

		T_target = (ix * dt < 10.0) ? 2000.0 : T_eq;

		velocity_verlet_one_step(accelerations,positions,velocities,forces,mass_AL,dt,n_atoms,N,lattice_const);
		temperatures[ix] = calculate_temperature(velocities,mass_AL,n_atoms);
		virial = get_virial_AL(positions, N*lattice_const,n_atoms);
		pressures[ix] = calculate_pressure(temperatures[ix],virial,N*lattice_const,n_atoms);

		kinetic_energies[ix] = calculate_kinetic_energy(velocities,mass_AL,n_atoms);
		potential_energies[ix] = get_energy_AL(positions, N*lattice_const,n_atoms);
		lattice_constants[ix] = lattice_const;
		if(ix*dt<20.0){
			scale_velocity(velocities, temperatures[ix],T_target,tau_T,dt,n_atoms);
			scale_pressure(positions,dt,tau_P,P_eq,n_atoms,pressures[ix],kappa_T,&lattice_const);
		}
		
		//write particle positions
		fprintf(fp, "%g, %g, %g, %g, %g, %g, %g, %g, %g \n",
				positions[0][0], positions[0][1],positions[0][2],
				positions[100][0], positions[100][1],positions[100][2],
				positions[n_atoms-1][0], positions[n_atoms-1][1],positions[n_atoms-1][2]);
		
	}
	fclose(fp);

	//write data

	fp = fopen("data/task4/temperatures.csv", "w");
	for(int ix = 0; ix<timesteps; ++ix){
		fprintf(fp,"%g",temperatures[ix]);
		if(ix != timesteps-1)
			fprintf(fp,",");
	}
	fclose(fp);

	fp = fopen("data/task4/pressures.csv", "w");
	for(int ix = 0; ix<timesteps; ++ix){
		fprintf(fp,"%g",pressures[ix]);
		if(ix != timesteps-1)
			fprintf(fp,",");
	}
	fclose(fp);
	
	fp = fopen("data/task4/end_positions.csv", "w");
	write_csv(fp,positions,n_atoms,3);

	printf("lattice constant: %g Å", lattice_const);

	fp = fopen("data/task4/kinetic.csv", "w");
	for(int ix = 0; ix<timesteps; ++ix){
		fprintf(fp,"%g",kinetic_energies[ix]);
		if(ix != timesteps-1)
			fprintf(fp,",");
	}
	fclose(fp);

	fp = fopen("data/task4/potential.csv", "w");
	for(int ix = 0; ix<timesteps; ++ix){
		fprintf(fp,"%g",potential_energies[ix]);
		if(ix != timesteps-1)
			fprintf(fp,",");
	}
	fclose(fp);

	fp = fopen("data/task4/lattice_constant.csv", "w");
	for(int ix = 0; ix<timesteps; ++ix){
		fprintf(fp,"%g",lattice_constants[ix]);
		if(ix != timesteps-1)
			fprintf(fp,",");
	}
	fclose(fp);




	destroy_2D_array(forces);
	destroy_2D_array(positions);
	destroy_2D_array(accelerations);
	destroy_2D_array(velocities);
	free(pressures);
	free(temperatures);
	free(lattice_constants);
	gsl_rng_free(r);
    return 0;

}

int
run6(
    int argc,
    char *argv[]
   )
{
	int N = 4;
	int n_atoms = 4*N*N*N;
	double lattice_const = 4.03;
	double **positions = create_2D_array(n_atoms,3);
	double **accelerations = create_2D_array(n_atoms,3);
	double **velocities = create_2D_array(n_atoms,3);
	double **forces = create_2D_array(n_atoms,3);
	double mass_AL = 2.7963*1e-3;
	double total_time = 20;
	double dt = 1e-3;
	double T_eq = 700.+ 273.15; 
	double P_eq = 6.2415 * 1e-7; //1 bar
	double tau_T = 1.;
	double tau_P = 1.;
	double displacement_const = 0.065;
	int timesteps = total_time/dt;
	double *temperatures = malloc(sizeof(double)*timesteps);
	double *pressures = malloc(sizeof(double)*timesteps);
	double kappa_T = 2.219;
	double virial;
	double *kinetic_energies = malloc(sizeof(double)*timesteps);
	double *potential_energies = malloc(sizeof(double)*timesteps);
	int eq_steps = 15000;
	double dr = 0.05;
	double r_max = 8.;
	int n_bins = (int)(r_max/dr);
	int *hist = malloc(n_bins*sizeof(int));
	double V_sum = 0.;
	int n_samples = 0;


	const gsl_rng_type *T;
	gsl_rng *r;
	gsl_rng_env_setup();
	T = gsl_rng_default;
	r = gsl_rng_alloc(T);
	gsl_rng_set(r, time(NULL)); 

	for(int ix = 0; ix < n_bins; ++ix)
		hist[ix] = 0.;

	//initial values
	init_fcc(positions,N,lattice_const);
	for(int ix = 0; ix<n_atoms; ++ix)
		for(int jx = 0; jx < 3; ++jx){
			positions[ix][jx] += lattice_const*displacement_const*(-1.0+2*gsl_rng_uniform(r));
			velocities[ix][jx] = 0.;
		}
	get_forces_AL(forces,positions,N*lattice_const,n_atoms);
	calculate_acceleration(accelerations,forces,mass_AL,n_atoms);
	temperatures[0] = 1.;
	virial = get_virial_AL(positions,N*lattice_const,n_atoms);
	pressures[0] = P_eq*5*1e-4;

	kinetic_energies[0] = calculate_kinetic_energy(velocities,mass_AL,n_atoms);
	potential_energies[0] = get_energy_AL(positions,N*lattice_const,n_atoms);



	double T_target;
	//run simulation
	for(int ix = 1; ix < timesteps; ++ix){

		T_target = (ix * dt < 5.0) ? 2000.0 : T_eq;

		velocity_verlet_one_step(accelerations,positions,velocities,forces,mass_AL,dt,n_atoms,N,lattice_const);
		temperatures[ix] = calculate_temperature(velocities,mass_AL,n_atoms);
		virial = get_virial_AL(positions, N*lattice_const,n_atoms);
		pressures[ix] = calculate_pressure(temperatures[ix],virial,N*lattice_const,n_atoms);

		kinetic_energies[ix] = calculate_kinetic_energy(velocities,mass_AL,n_atoms);
		potential_energies[ix] = get_energy_AL(positions, N*lattice_const,n_atoms);
		
		scale_velocity(velocities, temperatures[ix],T_target,tau_T,dt,n_atoms);
		scale_pressure(positions,dt,tau_P,P_eq,n_atoms,pressures[ix],kappa_T,&lattice_const);

		if(ix>eq_steps){
			double L = N*lattice_const;
			calculate_gr(positions,n_atoms,L,dr,n_bins,hist);
			V_sum += L*L*L;
			++n_samples;
		}
		if(ix%1000 ==0)
			printf("%i/%i\n",ix, timesteps);
	}

	double V_avg = V_sum/n_samples;
	double prefactor = ((double)(n_atoms-1)/V_avg)*(4.0*M_PI/3.0)*dr*dr*dr;
	FILE *fp = fopen("data/task6/gr.csv","w");
	
	for(int bin = 0; bin<n_bins; bin++){
		int k = bin+1;
		double r_k = (k-0.5)*dr;
		double N_avg = (double)hist[bin]/(double)(n_atoms*n_samples);
		double N_ideal = prefactor*(3*k*k-3*k+1.);
		double g_r = N_avg/N_ideal;
		fprintf(fp,"%g,%g\n",r_k,g_r);
	}
	fclose(fp);


	free(hist);
	destroy_2D_array(forces);
	destroy_2D_array(positions);
	destroy_2D_array(accelerations);
	destroy_2D_array(velocities);
	free(pressures);
	free(temperatures);
	gsl_rng_free(r);
    return 0;

}

int
run7(
    int argc,
    char *argv[]
   )
{
	int N = 4;
	int n_atoms = 4*N*N*N;
	double lattice_const = 4.03;
	double **positions = create_2D_array(n_atoms,3);
	double **accelerations = create_2D_array(n_atoms,3);
	double **velocities = create_2D_array(n_atoms,3);
	double **forces = create_2D_array(n_atoms,3);
	double mass_AL = 2.7963*1e-3;
	double total_time = 20;
	double dt = 1e-3;
	double T_eq = 700.+ 273.15; 
	double P_eq = 6.2415 * 1e-7; //1 bar
	double tau_T = 1.;
	double tau_P = 1.;
	double displacement_const = 0.065;
	int timesteps = total_time/dt;
	double *temperatures = malloc(sizeof(double)*timesteps);
	double *pressures = malloc(sizeof(double)*timesteps);
	double kappa_T = 2.219;
	double virial;
	int eq_steps = 15000;
	int n_max = 22;
	double dq = 0.1;
	double q_max = 8.5;
	int n_qbins = (int)(q_max / dq);
	double *sq_sum = malloc(n_qbins*sizeof(double));
	int *sq_count = malloc(n_qbins*sizeof(int));
	
	for(int ix = 0; ix<n_qbins; ++ix){
		sq_sum[ix] = 0.;
		sq_count[ix] = 0;
	}

	const gsl_rng_type *T;
	gsl_rng *r;
	gsl_rng_env_setup();
	T = gsl_rng_default;
	r = gsl_rng_alloc(T);
	gsl_rng_set(r, time(NULL)); 

	//initial values
	init_fcc(positions,N,lattice_const);
	for(int ix = 0; ix<n_atoms; ++ix)
		for(int jx = 0; jx < 3; ++jx){
			positions[ix][jx] += lattice_const*displacement_const*(-1.0+2*gsl_rng_uniform(r));
			velocities[ix][jx] = 0.;
		}
	get_forces_AL(forces,positions,N*lattice_const,n_atoms);
	calculate_acceleration(accelerations,forces,mass_AL,n_atoms);
	temperatures[0] = 1.;
	virial = get_virial_AL(positions,N*lattice_const,n_atoms);
	pressures[0] = P_eq*5*1e-4;

	double T_target;
	//run simulation
	for(int ix = 1; ix < timesteps; ++ix){

		T_target = (ix * dt < 5.0) ? 2000.0 : T_eq;

		velocity_verlet_one_step(accelerations,positions,velocities,forces,mass_AL,dt,n_atoms,N,lattice_const);
		temperatures[ix] = calculate_temperature(velocities,mass_AL,n_atoms);
		virial = get_virial_AL(positions, N*lattice_const,n_atoms);
		pressures[ix] = calculate_pressure(temperatures[ix],virial,N*lattice_const,n_atoms);

		scale_velocity(velocities, temperatures[ix],T_target,tau_T,dt,n_atoms);
		scale_pressure(positions,dt,tau_P,P_eq,n_atoms,pressures[ix],kappa_T,&lattice_const);

		if(ix>eq_steps){
			double L = N*lattice_const;
			calculate_sq(positions, n_atoms, L, n_max, dq, n_qbins, sq_sum, sq_count);
		}
		if(ix%1000 ==0)
			printf("%i/%i\n",ix, timesteps);
	}

	FILE *fp = fopen("data/task7/sq.csv", "w");
	for (int bin = 0; bin < n_qbins; ++bin) {
		if (sq_count[bin] > 0) {
			double q_k = (bin + 0.5) * dq;
			double S_q = sq_sum[bin] / (double)sq_count[bin];
			fprintf(fp, "%g,%g\n", q_k, S_q);
		}
	}
	fclose(fp);

	free(sq_sum);
	free(sq_count);
	destroy_2D_array(forces);
	destroy_2D_array(positions);
	destroy_2D_array(accelerations);
	destroy_2D_array(velocities);
	free(pressures);
	free(temperatures);
	gsl_rng_free(r);
    return 0;

}
