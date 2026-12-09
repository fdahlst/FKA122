#include <string.h>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>
#include "attempt.h"
#include <math.h>


#define PI 3.141592653589

/*
 * The following struct is defined in the header file
 * Use it to store the result

typedef struct {
    double position;
    double velocity; 
} result_t;
 */


/* **********************************************
 *
 * Perform one step of the BD3 algorithm and
 * store the positions and velocities in result
 *
 * Parameters
 * ----------
 *  initial_position  - the initial position of the 
 *                      particle
 *  initial_veclotity - the initial velocity of the 
 *                      particle
 *  w0                - the angular frequency of the
 *                      optical trap
 *  dt                - the timestep
 *  eta               - 1 / relaxation time
 *  kB                - Boltzmann constant
 *  mass              - mass of particle
 *  T                 - The temperature
 *  k                 - GSL random number generator object
 *
 * Returns
 * -------
 *  Struct with the result
 *
 * **********************************************/
result_t BD3(
		double initial_position, 
		double initial_velocity, 
		double w0, 
		double dt, 
		double eta, 
		double kB, 
		double mass, 
		double T, 
		gsl_rng *k)
{
    result_t result;

	double c0 = exp(-eta*dt);
	double vth = sqrt(kB*T/mass);
	double G1 = gsl_ran_gaussian(k,1.);
	double G2 = gsl_ran_gaussian(k,1.);
	
	double a_n = -w0*w0*initial_position;
	double v_tilde = 0.5*a_n*dt+sqrt(c0)*initial_velocity+vth*sqrt(1-c0)*G1;
	double x_n1 = initial_position + v_tilde*dt;
	double a_n1 = -w0*w0*x_n1;
	double v_n1 = 0.5*sqrt(c0)*a_n1*dt+sqrt(c0)*v_tilde+vth*sqrt(1-c0)*G2;
		
	result.velocity = v_n1;
	result.position = x_n1;
	
	return result;
}
