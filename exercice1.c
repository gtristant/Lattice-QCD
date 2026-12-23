#include <stdio.h>
#include <stdlib.h>
#include "VEGAS.h"

#define a (1./2)
#define N 8
#define m 1
#define pi M_PI
#define M 100000

double x_end = 0;

//V(x) = x²/2
double V1(double x){
    return x*x/2;
}

//Discretized action of the path
double Slat(double* x, int D, double (*V)(double x)){
    double k = 1.0/(2*a);       // m/(2a), with m = 1
    double S = 0;

    S += k*(x[0] - x_end)*(x[0] - x_end) + V(x_end)*a;
    S += k*(x_end - x[D-1])*(x_end - x[D-1]) + V(x[D-1])*a;

    for(int j=0 ; j<D-1 ; j++) S+= k*(x[j+1] - x[j])*(x[j+1] - x[j]) + V(x[j])*a;

    return S;
}

double f1(double* x,int D){
    return pow(1/pi,4)*exp(-Slat(x,D,V1));
}

int main(){

    srand(time(NULL));

    double* borne_inf = malloc(sizeof(double)*7);
    double* borne_sup = malloc(sizeof(double)*7);
    for(int i=0; i<7 ;i++){
        borne_inf[i] = -5;
        borne_sup[i] = 5;
    }

    //Writing simulation results on a text file
    FILE *fichier = fopen("exercice1.txt", "w");
    if (fichier == NULL) {
        perror("Erreur à l'ouverture du fichier");
        return EXIT_FAILURE;
    }

    //Solutions computing
    for(int i=0;i<20;i++){
        x_end = (double) i/10.;
        double path_integral = vegas_integration(borne_inf,borne_sup,f1,N,16,7,0.0005,1.5,M);
        double exact_solution = pow(pi,-1/2.)*exp(-x_end*x_end)*exp(-0.5*N*a);

        printf("Path integral for x_end = %f : %f\n",x_end,path_integral);
        printf("Exact solution for x_end = %f : %f\n",x_end,exact_solution);

        fprintf(fichier,"%lf %lf %lf\n",x_end, path_integral, exact_solution);
    }
    //Fermeture du fichier
    if (fclose(fichier) == EOF) {
        perror("Erreur à la fermeture du fichier");
        return EXIT_FAILURE;
    }

    free(borne_inf);
    free(borne_sup);
    return EXIT_SUCCESS;
}