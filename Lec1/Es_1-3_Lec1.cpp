#include <iostream>
#include <fstream>
#include <cmath>
#include "random.h"
#include <cstdlib>
#include <vector>
#include <algorithm>

using namespace std;

int main (int argc, char * argv[]) {

    int M = 100;  //number of bins in the interval [0,1]  
    int n = 10000; //number of throws 
    int N_camp_chi = 10000;  //number of chi-squared values sampled
    int bin_vec[M];  //vector for the binning of the throws
    vector<double> chisqr_vec;  //vector for storing the chi-squared values
    int i, j, k, l;
    for (i=0;i<M;++i) {
        bin_vec[i]=  0;
    }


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

//chi-squared evaluation
    double randval;
    int s;
    double chisqr_hundred_mean = 0;  //mean on the 100 (or < 100 if N_camp_chi < 100) values
    //cicle on the chi-square values to sample
    for (i=0;i<N_camp_chi;++i) {
        chisqr_vec.push_back(0.0);
        //cicle on the number of throws
        for (j=0;j<n;++j) {
            randval = rnd.Rannyu();
            s = int(randval * M);
            bin_vec[s] += 1;
        }
        //cicle on the bins
        for (l=0;l<M;++l) {
            chisqr_vec[i] += ( (bin_vec[l] - (double)n/M)*(bin_vec[l] - (double)n/M) )/((double)n/M);
        }
        for(k=0;k<M;++k) {
            bin_vec[k] = 0;
        }
        if(i<100) chisqr_hundred_mean += chisqr_vec[i]/N_camp_chi;
    }

//output file: value of chi-squared 
//the first row is the chi-squared average on the first 100 measures
    ofstream Write_out;
    Write_out.open("es_1-3_Lec1.out");
    if (Write_out.is_open()){
        Write_out<<chisqr_hundred_mean<<endl;
        for (i = 0; i < N_camp_chi; ++i) {
            Write_out<<chisqr_vec[i]<<endl;
        }
    } else cerr << "PROBLEM: Unable to open es_1-3_Lec1.out" << endl;
    Write_out.close();

    return 0;
}