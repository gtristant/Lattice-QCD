#include "VEGAS.h"

//Power function for int
long pow_int(long base, unsigned int exp) {
    long res = 1;
    for (unsigned int i = 0; i < exp; i++) {
        res *= base;
    }
    return res;
}

//Convert i \in [0, N^D -1] into a vector of N^D
int* conv(int i,int N,int D){
    int* tab = malloc(sizeof(int)*D);

    for(int d = 0; d<D; d++){
        tab[d] = (i/pow_int(N,d)) % N;
    }

    return tab;
}

//Draws a real number uniformely between a and b
double tirage_aleatoire(double a, double b){ //a<b
    
    assert(a<b);

    return a + (b-a)*((double) rand()/(double) RAND_MAX);

}

//Draws N*D numbers in each intervals defined by the increments
double** tirages(double** increments, int N, int D){

    double** X = malloc(sizeof(double*)*D);
    for(int d = 0; d<D; d++){
        X[d] = malloc(sizeof(double)*N);
        for(int i = 0; i<N; i++){
            X[d][i] = tirage_aleatoire(increments[d][i],increments[d][i+1]);
        }
    }

    return X;
}

//Evaluate integral value with an approximation for a loop turn
double evaluate_integral(double (*f)(double* x, int D), int D, int N, double** increments, double** X){
    /*increments has (N+1)*D cases */

    //Evaluation de l'integrale
    double I = 0;

    // Tirages aleatoires
    double x[D];

    // Somme des (f/p)/N^D = f*(delta x1)* ... *(delta xD)
    for(int i = 0;i<pow_int(N,D);i++){
        int* indices = conv(i,N,D);
        double delta = 1;
        for(int d=0;d<D;d++){
            x[d] = X[d][indices[d]];
            delta *= (increments[d][indices[d]+1] - increments[d][indices[d]]);
        }

        I += f(x,D)*delta;

        free(indices);
    }

    return I;
}

//Evaluate second moment for a loop turn
double evaluate_second_moment(double (*f)(double* x, int D), int D, int N, double** increments, double** X){
    /*increments has (N+1)*D cases */

    //Initialisation of the moment
    double S2 = 0;

    // Tirages aleatoires
    double x[D];

    // Somme des (f/p)/N^D = f*(delta x1)* ... *(delta xD)
    for(int i = 0;i<pow_int(N,D);i++){
        int* indices = conv(i,N,D);

        double delta = 1;
        for(int d=0;d<D;d++){
            x[d] = X[d][indices[d]];
            delta *= (increments[d][indices[d]+1] - increments[d][indices[d]]);
        }

        S2 += f(x,D)*delta*f(x,D)*delta*pow_int(N,D);

        free(indices);
    }

    return S2;
}

//Compute the coefficients fi,d to further refine the increments
double f_id(double (*f)(double* x, int D), double** X,int D, int d, int N, int n, double** increments){
    
    double f_2 = 0;
    
    double x[D];

    for (int i=0 ; i<pow_int(N,D-1) ;i++){

        int* indices = conv(i,N,D-1);

        double delta = 1;
        for(int e=0;e<D;e++){

            if(e<d) delta *= (increments[e][indices[e]+1] - increments[e][indices[e]]);
            if(e>d) delta *= (increments[e][indices[e-1]+1] - increments[e][indices[e-1]]);

            if(e<d) x[e] = X[e][indices[e]];
            else if(e==d) x[e] = X[e][n];
            else x[e] = X[e][indices[e-1]];

        }

        f_2 += f(x,D)*f(x,D)*delta;

        free(indices);
    }

    return sqrt(f_2);
}

//Updates the increments array (adaptive Monte-Carlo)
void update_increments(double** increments, int N, int D, int K, int m[D][N]){

    double temp[D][N];

    for(int d=0; d<D; d++){
        double total=0; for(int k=0;k<N;k++) total+=m[d][k];
        double per = total/N, used = 0; int k = 0;
        for(int i=1;i<N;i++){
            double need = per;
            while(need > m[d][k]-used){ need -= m[d][k]-used; k++; used = 0; }
            used += need;
            temp[d][i] = increments[d][k] + (increments[d][k+1]-increments[d][k])*used/m[d][k];
        }
        for(int i=1;i<N;i++) increments[d][i]=temp[d][i];
    }
}


//Main function
double vegas_integration(double* borne_inf, double* borne_sup, double (*f)(double* x, int D), int N, int K, int D, double precision, double alpha, int M){
    
    //Initialize the scheme with uniform probability density

    double** increments = malloc(sizeof(double*)*D);
    for(int d=0; d<D;d++){
        increments[d] = malloc(sizeof(double)*(N+1));
        for(int i=0; i<(N+1); i++){
            increments[d][i] = borne_inf[d] + (borne_sup[d] - borne_inf[d])*i/ (double) N;
        }
    }

    /*QUANTITIES FOR THE COMPUTING AND MONITORING OF THE FUNCTION*/


    //Cumulative estimate of the integral
    double I_cumulative = 0;

    //Error reevaluated at each loop turn
    double error; // Will be assimilated with the variance (adapted for this algo)

    //Error over the cumulative estimate
    double error_cumulative = (double) INFINITY;

    //Integral calculated at each loop turn
    double I;

    //Moments calculated at each loop turn
    double S1,S2;

    //Useful quantity
 //   double s = 0;
    double sum_w = 0; //sum of the inverse of weights 
    double sum_wI = 0; // sum of the evaluation of integral over I


    /*UTILITY FOR THE COMPUTING*/
    //Numbers of subincrements
    int m[D][N];

    int n = 0; //Loop count

    //Iteration loop
    while(error_cumulative>precision){

        /*VESTIGES
        double** X = tirages(increments,N,D); //Random draws of the X values

        I = evaluate_integral(f,D,N,increments,X); //Computing of the I value at these steps
        S2 = evaluate_second_moment(f,D,N,increments,X);
        error = (S2 - I*I)/(pow_int(N,D) - 1);  //Computing the variance for this loop turn
        I_cumulative = (s/(s+ (I*I)/(error))) * I_cumulative + I * (I*I/error)/(s+ (I*I)/(error)); //Update of the cumulative integral value
        error_cumulative = I_cumulative * I_cumulative * (s + (I*I)/error); //Update of the cumulative error

        s += (I*I)/error;//Update of the sum*/ 

        S1 = 0;//Initialization of moments
        S2 = 0;
        double dsum[D][N]; //Stocke la somme pour chaque parcelle
        for(int i=0 ; i<N ;i++) for(int d=0; d<D; d++) dsum[d][i] =0;

        for(int p=0; p<M; p++){
            int idx[D]; double x[D], w = 1;
            for(int d=0; d<D; d++){
                idx[d] = rand() % N;
                double lo = increments[d][idx[d]], hi = increments[d][idx[d]+1];
                x[d] = lo + (hi-lo)*((double)rand()/RAND_MAX);
                w *= N*(hi-lo);                       // 1/p
            }
            double fw = f(x,D)*w;
            S1 += fw;  S2 += fw*fw;
            for(int d=0; d<D; d++) dsum[d][idx[d]] += fw*fw;
        }

        I = S1/M;
        error = (S2/M - I*I)/(M-1);

        sum_w  += 1.0/error;
        sum_wI += I/error;
        I_cumulative = sum_wI/sum_w;
        error_cumulative = sqrt(1.0/sum_w);

        //DEBUG
        /*printf("Evaluation %d :\n",n);
        printf(" - Integral evaluation : I = %f \n",I);
        printf(" - Second moment evaluation : S2 = %f\n",S2);
        printf(" - Error evaluation : sigma = %f \n",error);
        printf(" - Cumulative integral evaluation : I_c = %f \n",I_cumulative);
        printf(" - Cumulative error evaluation : sigma_c = %f \n",error_cumulative);*/

        /*VESTIGES
        //Computing of the subincrements
        for(int d=0; d<D; d++){

            double sum = 0; //sums of the coefficients

            //precomputing coefficients
            for(int i=0 ; i<N ; i++){
                sum += dsum[d][i];
            }

            //effectively computing subincrements number mdi
            for(int i=0 ; i<N ; i++){
                double r = dsum[d][i]/sum;                        // sum must be double
                double w = (r<=0) ? 0 : (r>=1 ? 1 : pow((r-1)/log(r), alpha)); // Claude correction to ensure no division over 0
                m[d][i] = (int)(K*w) + 1;                   // +1 guarantees m >= 1 (no division by 0 later)
            }
        }*/

        for(int d=0; d<D; d++){
            double sum = 0;
            for(int i=0; i<N; i++) sum += dsum[d][i];
            if(sum <= 0) continue;                    // nothing sampled usefully, keep grid
            for(int i=0; i<N; i++){
                double r = dsum[d][i]/sum;            // use sqrt(dsum) if you follow Lepage exactly
                double wt = (r<=0) ? 0 : (r>=1 ? 1 : pow((r-1)/log(r), alpha));
                m[d][i] = (int)(K*wt) + 1;            // m >= 1
            }
        }

        //Updating the increments
        update_increments(increments,N,D,K,m);

        n++;
    }


    for(int d=0; d<D;d++){
        free(increments[d]);
    }
    free(increments);

    return I_cumulative;
}