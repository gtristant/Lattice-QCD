#ifndef METROPOLIS_H
#define METROPOLIS_H

#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <assert.h>
#include <math.h>
#include <limits.h>
#include <string.h>

#define N 20
#define a (1./2.)
#define e (1.4)
#define Ncor 20

double* metropolis(int Ncf,double (*V)(double x), double (*gamma)(double* path,int n),int n);

#endif