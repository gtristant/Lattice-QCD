#include "metropolis.h"

//V(x) = x²/2
double V1(double x){
    return x*x/2;
}

//V(x) = x⁴/2
double V2(double x){
    return x*x*x*x/2;
}

//<<x(j+n mod N)x(j)>>
double computeDelta(double* path,int j,int n){return path[(j+n) % N]*path[j];}

//1/N * Sum_O^N (<<x(j+n mod N)x(j)>>)
double computeGn(double* path,int n){
    double g = 0;
    for(int j=0;j<N;j++) g += computeDelta(path,j,n);
    return g/N;
}

int main(){

    srand(time(NULL));

    FILE* resultat = fopen("exercice2.txt","w");
    if(resultat == NULL){
        perror("Erreur à l'ouverture du fichier");
        return EXIT_FAILURE;
    }

    int Ncf[4] = {25,100,1000,10000}; //Numbre of paths per metropolis runs
    
    for(int k=0;k<4;k++){

        printf("#########################################################\n");
        printf("####################### Ncf = %d ########################\n",Ncf[k]);
        printf("#########################################################\n");

        double* G = calloc(N,sizeof(double)); //Gn
        double* errors = calloc(N,sizeof(double)); //sigma_Gn
        
        for(int n=0;n<N;n++){

            double* gammas = metropolis(Ncf[k],V1,computeGn,n); //Compute the sum

            //calculate the Monte Carlo approximation and its error
            for( int j=0;j<Ncf[k];j++){
                G[n] += gammas[j];
                errors[n] += gammas[j]*gammas[j];
            }
            errors[n] /= (double) Ncf[k];
            G[n] /= (double) Ncf[k];

            errors[n] -= G[n]*G[n];
            errors[n] /= (double) Ncf[k];
            errors[n] = sqrt(errors[n]);

            //DEBUG
            printf("G%d = %f | sigma%d = %lf\n",n,G[n],n,errors[n]);

            free(gammas);
        }

        fprintf(resultat,"%d\n",Ncf[k]);
        for(int i=0;i<4;i++){
            printf("deltaE%d = %lf  ",i,log(G[i]/G[i+1])/a); //printing the deltaE
            printf("error_deltaE%d = %lf\n",i,sqrt(errors[i]*errors[i]/(G[i]*G[i]) + errors[i+1]*errors[i+1]/(G[i+1]*G[i+1]))/a); //Printing the errors on deltaE
            //saving the results
            fprintf(resultat,"%lf %lf\n",log(G[i]/G[i+1])/a,sqrt(errors[i]*errors[i]/(G[i]*G[i]) + errors[i+1]*errors[i+1]/(G[i+1]*G[i+1]))/a);
        }

        free(G);
        free(errors);
    }


    return EXIT_SUCCESS;

   
}