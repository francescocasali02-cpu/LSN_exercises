#include <iostream>
#include <fstream>
#include <cmath>
#include <cstdlib>
#include <vector>
#include "random.h"

using namespace std;

//function that returns the required p(x)
double pdf (int order, double x) {
    if (order == 0) return 1.0;
    else if (order == 1) return (1/( 2*sqrt(8)/3 + pow(M_PI,3)/48 - M_PI/2 )) * abs( M_PI/2 - pow(M_PI,3)*x*x/16 );
    else if (order == 2) return ( 3840/( 1920*M_PI + pow(M_PI,5) - 80*pow(M_PI,3) ) ) * (M_PI/2 - pow(M_PI,3)*pow(x,2)/16 + pow(M_PI,5)*pow(x,4)/768);
    else {
        cerr << "Variable -order- must assume one of these values: 0, 1 or 2" << endl;
        return 0;
    }
}

//function that returns the g(x) that will be used to estimate the integral
double g_fun (int order, double x, double pdf(int, double)) {
    if (order == 0) {
        return (M_PI/2) * cos(M_PI*x/2);
    }
    else if (order == 1) {
        return (M_PI/2) * cos(M_PI*x/2) / pdf(1, x);
    }
    else if (order == 2) {
        return (M_PI/2) * cos(M_PI*x/2) / pdf(2, x);
    }
    else {
        cerr << "Variable -order- must assume one of these values: 0, 1 or 2" << endl;
        return 0;
    }
}


//function for generating a unmber distribuited like p(x) using an hybrid rejection method
//order 0 --> uniform distribution in [0,1)
//order 1 --> hybrid method using as an upperbound pdf in [0,1): f(x) = (1.3/sin(1.3)) * cos(1.3 x)
//f(x) is a pdf with an invertible cumulative distribution. Its parameters are choosen in order to make the rejection efficient
//acceptance condition: r < p(x) / (M*f(x)), where M is a constant that make M*f(x) an upperbound of p(x) in [0,1)
//order 2 --> hybrid method using as an upperbound pdf in [0,1): f(x) = (1.4/sin(1.4)) * cos(1.4 x)

double rand_p (Random & rnd, int order, double pdf(int, double)) {
    if (order == 0) {
        double x = rnd.Rannyu();
        return x;
    }
    else if (order == 1) {
        double max_p = (M_PI/2) * (1/( 2*sqrt(8)/3 + pow(M_PI,3)/48 - M_PI/2 ));
        double x = (1/1.3)*asin(sin(1.3) * rnd.Rannyu());  //generating a number drawn from the normalized up-bound function
        double f_x = max_p * cos(1.3 * x);  //up-bound function (not normalized)
        double y = rnd.Rannyu();
        //redo until the acceptance condition is fulfilled
        while (y > pdf(order, x)/ f_x) {
            x = (1/1.3)*asin(sin(1.3) * rnd.Rannyu());
            y = rnd.Rannyu();   
            f_x = max_p * cos(1.3 * x);
        }
        return x;
    }
    else if (order == 2) {
        double max_p = (M_PI/2) * ( 3840/( 1920*M_PI + pow(M_PI,5) - 80*pow(M_PI,3) ) );
        double x = (1/1.4)*asin(sin(1.4) * rnd.Rannyu());  //generating a number drawn from the normalized up-bound function
        double f_x = max_p * cos(1.4 * x);  //up-bound function (not normalized)
        double y = rnd.Rannyu();
        //redo until the acceptance condition is fulfilled
        while (y > pdf(order, x)/ f_x) {
            x = (1/1.4)*asin(sin(1.4) * rnd.Rannyu());
            y = rnd.Rannyu();   
            f_x = max_p * cos(1.4 * x);
        }
        return x;
    }
    else {
        cerr << "Variable -order- must assume one of these values: 0, 1 or 2" << endl;
        return 0;
    }
}

//function for statistical uncertainty estimation
double error (const vector<double> &AV, const vector<double> &AV2, int n) {
    if (n==0) return 0;
    else {
        return sqrt((AV2[n] - AV[n]*AV[n])/n);
    }
}


int main (int argc, char * argv[]) {

//preparation of the random number generator
        Random rnd;
        int seed[4];
        int p1, p2;
        ifstream Primes("Primes");
        if (Primes.is_open()){
            Primes >> p1 >> p2 ;
        } else cerr << "PROBLEM: Unable to open Primes" << endl;
        Primes.close();

        
        ifstream input("seed.in");
        string property;
        if (input.is_open()){
            while ( !input.eof() ){
                input >> property;
                if( property == "RANDOMSEED" ){
                input >> seed[0] >> seed[1] >> seed[2] >> seed[3];
                rnd.SetRandom(seed,p1,p2);
                }
            }
            input.close();
        } else cerr << "PROBLEM: Unable to open seed.in" << endl;
        rnd.SaveSeed();
//end of the preparation

//evaluation of the integral and its uncertainty

    //order 0 --> uniform p(x)
    //order 1 --> p(x) obtained from the modulus of the second order Taylor expansion of the integrand
    //ordine 2 --> p(x) obtained from the fourth order Taylor expansion of the integrand

    int order = 2; 
    int M = 10000;  //total number of throws
    int N = 100;  //number of blocks

    //vectors for the storage of averages and error
    vector<double> ave_G, ave_G_sqr, error_G;
    vector<double> one_block_ave, one_block_ave_sqr;
    
    double current_x;
    double current_mean = 0;

//block averages

    //cicle on the blocks
    for (int i=0; i<N; ++i) {   
        //cicle on the throws for each block
        for (int j=0; j<M/N; ++j) {
            current_x = rand_p(rnd, order, pdf);
            current_mean += g_fun(order, current_x, pdf) / (M/N);            
        }
        one_block_ave.push_back(current_mean);
        one_block_ave_sqr.push_back(current_mean*current_mean);
        current_mean = 0;
    }

//cumulative averages
    double current_arg_1 = 0;
    double current_arg_2 = 0;
    for (int i=0; i<N; ++i) {
        if (i == 0) {
            ave_G.push_back(one_block_ave[i]);
            ave_G_sqr.push_back(one_block_ave_sqr[i]);
            current_arg_1 = one_block_ave[i];
            current_arg_2 = one_block_ave_sqr[i];            
        }
        else {
            current_arg_1 += one_block_ave[i];
            current_arg_2 += one_block_ave_sqr[i];
            ave_G.push_back(current_arg_1/(i+1));
            ave_G_sqr.push_back(current_arg_2/(i+1));
        }
        error_G.push_back(error(ave_G, ave_G_sqr, i));
    }

//output file: column 1 = number of blocks, column 2 = <G> - 1, column 3 = error
    ofstream Write_out;
    Write_out.open("es_1-1_Lec2_order2.out");
    if (Write_out.is_open()){
        Write_out<<"Ordine di sviluppo: "<<order<<endl;
        for (int i = 0; i < N; ++i) {
            Write_out<<i+1<<"    "<<ave_G[i] - 1<<"    "<<error_G[i]<<endl;
        }
    } else cerr << "PROBLEM: Unable to open es_1-1_Lec2.out" << endl;
    Write_out.close();

    return 0;
}