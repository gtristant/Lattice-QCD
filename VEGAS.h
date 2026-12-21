#ifndef VEGAS_H
#define VEGAS_H

#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <assert.h>
#include <math.h>
#include <limits.h>

double vegas_integration(double* borne_inf, double* borne_sup, double (*f)(double* x,int D), int N, int K, int D, double precision, double alpha, int M);


#endif