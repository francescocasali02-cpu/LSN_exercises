#include <iostream>
#include <fstream>
#include <cmath>
#include <cstdlib>
#include <vector>
#include "random.h"

using namespace std;

//function for statistical uncertainty estimation
double error (const vector<double> &AV, const vector<double> &AV2, int n) {
    if (n==0) return 0;
    else {
        return sqrt((AV2[n] - AV[n]*AV[n])/n);
    }
}

int main (int argc, char * argv[]) {
    int M = 10000;  // total number of throws
    int N = 100;  // number of blocks
    int L = M/N;  // number of throws for each block
    vector<double> ave;  //vector for storing the average of each block
    vector<double> av2;  //vector for storing (average)^2
    vector<double> sum_cum;  //vector for storing the cumulative averages
    vector<double> sum_cum_sqr;  //vector for storing the cumulative squared averages
    vector<double> error_bar;  //vector for storing the error for eache cumulative average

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
    
//block averages
    int i = 0;
    int j = 0;
    double rand_val = 0;
    double aver = 0;
    //cicle on the blocks
    for (i=0; i < N; ++i) {
        //cicle on the throws in each block
        for (j=0; j < L; ++j) {
            rand_val = (rnd.Rannyu() - 0.5)*(rnd.Rannyu() - 0.5);
            aver += rand_val/L;
        }
        ave.push_back(aver);
        av2.push_back(aver*aver);
        aver = 0;
    }

//cumulative averages
    double current_arg_1 = 0;
    double current_arg_2 = 0;
    for (i=0; i<N; ++i) {
        if (i == 0) {
            sum_cum.push_back(ave[i]);
            sum_cum_sqr.push_back(av2[i]);
            current_arg_1 = ave[i];
            current_arg_2 = av2[i];            
        }
        else {
            current_arg_1 += ave[i];
            current_arg_2 += av2[i];
            sum_cum.push_back(current_arg_1/(i+1));
            sum_cum_sqr.push_back(current_arg_2/(i+1));
        }
        error_bar.push_back(error(sum_cum, sum_cum_sqr, i));
    }

//creation of the output file  (column 1 = number of throws, column 2 = <(r-1/2)^2>, column 3 = err.)
    ofstream Write_out;
    Write_out.open("es_1-2_Lec1.out");
    if (Write_out.is_open()){
        for (i = 0; i < N; ++i) {
            Write_out << (i+1)*L << "   " << sum_cum[i] - 1/12 << "    " << error_bar[i] << endl;;
        }
    } else cerr << "PROBLEM: Unable to open es_1-2_Lec1.out" << endl;
    Write_out.close();

    return 0;
}