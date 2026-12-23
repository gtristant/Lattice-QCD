#include "metropolis.h"

//Discretized action of a path
double Slat(double* x,double (*V)(double x)){
    double k = 1.0/(2*a);       // m/(2a), with m = 1
    double S = 0;

    for(int j=0 ; j<N-1 ; j++) S+= k*(x[j+1] - x[j])*(x[j+1] - x[j]) + V(x[j])*a;

    S += k*(x[0] - x[N-1])*(x[0] - x[N-1]) + V(x[N-1])*a; //Add the looping end

    return S;
}

//Update fonction for the path
void update(double* path,double (*V)(double x)){
    //Update at all the N sites
    for(int i=0;i<N;i++){
        //Save old data
        double old_xi = path[i];
        double old_Si = Slat(path,V);
        //Compute new value for the i-th site
        double ksi = -e + ((double) rand()/ (double) RAND_MAX)*2*e;
        path[i] += ksi; //update the path
        //Compute dS
        double dS = Slat(path,V) - old_Si;
        //Restore the path
        if(dS>0 && ((double) rand()/ (double) RAND_MAX) > exp(-dS)) path[i] = old_xi;
    }
}

//Metropolis algorithm applied to quantum physics to generate path
double* metropolis(int Ncf,double (*V)(double x), double (*gamma)(double* path,int n), int n){

    //Allocate the memory to store the path
    double* gammas = malloc(sizeof(double)*Ncf);

    //Initialize the path
    double* path = calloc(N,sizeof(double));

    //Thermalize the path
    for(int i=0; i<10*Ncor ;i++) update(path,V);

    //Loop
    for(int k=0; k<Ncf ;k++){
        for(int i=0; i<Ncor; i++) update(path,V); // Update Ncor times
        gammas[k] = gamma(path,n); //Save gamma
    }

    free(path);

    return gammas;
}