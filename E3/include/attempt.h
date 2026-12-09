#ifndef ATTEMPT_H
#define ATTEMPT_H

#include <gsl/gsl_rng.h>

typedef struct {
    double position;
    double velocity; 
} result_t;

result_t BD3(
		double initial_position, 
		double initial_velocity, 
		double w0, 
		double dt, 
		double eta, 
		double kB, 
		double mass, 
		double T, 
		gsl_rng *k);

#endif
