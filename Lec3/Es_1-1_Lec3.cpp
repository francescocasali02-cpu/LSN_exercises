#include <iostream>
#include <fstream>
#include <cmath>
#include <cstdlib>
#include <vector>
#include <algorithm>
#include "random.h"

using namespace std;

//function tha calculates the asset price at time t given the price at the input time t_0
double S_price (Random & rnd, double r, double sigma, double t_0, double S_0, double t) {
    double Z = rnd.Gauss(0,1);
    return S_0 * exp( (r-sigma*sigma/2)*(t-t_0) + sigma*Z*sqrt(t-t_0) );
}

//function for statistical uncertainty estimation
double error (const vector<double> &AV, const vector<double> &AV2, int n) {
    if (n==0) return 0;
    else {
        return sqrt((AV2[n] - AV[n]*AV[n])/n);
    }
}

//main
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

//parameters of the problem
    double T = 1;  //delivery time
    double K = 100;  //strike price
    double r = 0.1;  //risk-free interest rate
    double sigma = 0.25;  //volatility
    double S_0 = 100;  //asset price at t=0
    int step_number = 100; //number of steps in discretization of the interval [0,T]
    bool is_call = false; //if "true" it is a call-option, otherwise it is a put-option

//data-blocking parameters
    int M = 10000; //total number of samples of S
    int N = 100; //number of blocks
    double t_vec[step_number+1];  //vector of time steps of [0,T]
    t_vec[0] = 0;
    for (int i=1; i<step_number+1; ++i) {
        t_vec[i] = t_vec[i-1] + T/step_number;
    } 
    vector<double> block_price_mean;  //vectors to store the one-block averages
    vector<double> block_price_mean_sqr; 
    vector<double> price_mean;  //vectors to store the cumulative averages 
    vector<double> price_error;
    vector<double> price_mean_sqr;
    double one_block_price = 0;  
    double S = S_0;  //setting the asset price at t=0

//block averages

    //cicle on blocks
    for (int i=0; i<N; ++i) {
        //cicle on "throws" for each block
        for (int j=0; j<M/N; ++j) {
            //cicle on the number of steps of [0,T]
            for (int k=1; k<step_number+1; ++k) {
                S = S_price(rnd, r, sigma, t_vec[k-1], S, t_vec[k]);     
            }
            if (is_call == true) one_block_price += exp(-r*T) * max(0.0, S-K) / (M/N);
            else one_block_price += exp(-r*T) * max(0.0, K-S) / (M/N);
            S = S_0;       
        }
        block_price_mean.push_back(one_block_price);
        block_price_mean_sqr.push_back(one_block_price*one_block_price);
        one_block_price = 0;
    }

//cumulative averages
    double current_arg_1 = 0;
    double current_arg_2 = 0;
    for (int i=0; i<N; ++i) {
        if (i == 0) {
            price_mean.push_back(block_price_mean[i]);
            price_mean_sqr.push_back(block_price_mean_sqr[i]);
            current_arg_1 = block_price_mean[i];
            current_arg_2 = block_price_mean_sqr[i];            
        }
        else {
            current_arg_1 += block_price_mean[i];
            current_arg_2 += block_price_mean_sqr[i];
            price_mean.push_back(current_arg_1/(i+1));
            price_mean_sqr.push_back(current_arg_2/(i+1));
        }
        price_error.push_back(error(price_mean, price_mean_sqr, i));
    }

//output file: column 1 = number of blocks, column 2 = option price, column 3 = err.)
    ofstream Write_out;
    Write_out.open("es_1-1_Lec3_put_disc.out");
    if (Write_out.is_open()){
        for (int i = 0; i < N; ++i) {
            Write_out<<i+1<<"    "<<price_mean[i]<<"    "<<price_error[i]<<endl;
        }
    } else cerr << "PROBLEM: Unable to open es_1-1_Lec3.out" << endl;
    Write_out.close();


    return 0;
}