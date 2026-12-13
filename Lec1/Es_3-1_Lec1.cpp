#include <iostream>
#include <fstream>
#include <cmath>
#include <cstdlib>
#include <vector>
#include "random.h"

using namespace std;

//function that checks if the needle thrown is inside the box
bool is_in_the_box (double L, double d, double xmax, double ymax, double xc, double yc, double theta) {
    if (xc<L/2) {
        if (xc<0.5*L*abs(cos(theta))) return false;
        else {
            if (yc<L/2 && yc<0.5*L*abs(sin(theta))) return false;
            else if (yc>ymax-d+L/2 && (ymax-yc)<0.5*L*abs(sin(theta))) return false;
            else return true;
        }
    }
    else if (xc>(xmax-L/2)) {
        if ((xmax-xc)<0.5*L*abs(cos(theta))) return false;
        else {
            if (yc<L/2 && yc<0.5*L*abs(sin(theta))) return false;
            else if (yc>ymax-d+L/2 && (ymax-yc)<0.5*L*abs(sin(theta))) return false;
            else return true;
        }
    }
    else if (xc>=L/2 && xc<=(xmax-L/2)) {
        if (yc<L/2 && yc<0.5*L*abs(sin(theta))) return false;
        else if (yc>(ymax-L/2) && (ymax-yc)<0.5*L*abs(sin(theta))) return false;
        else return true;
    }
}

//function that checks if the needle thrown intercects a line
bool intercept (double L, double yc, double theta, double yrow) {
    if (abs(yc-yrow) <= L*abs(sin(theta))/2) return true;
    else return false;
}

//function that returns uniform random numbers in the range [0,Pi]
//input: x -> uniform random number in [-1,1], y -> uniform random number in [0,1]
double rand_theta (double x, double y) {
    double r = sqrt( pow(x,2) + pow(y,2) );
    if ( r > 1 ) return false;
    else return acos(x/r);
}

//function that returns one Pi estimation performing the Buffon's experiment
double Pi_ext (Random & rnd, double L, double d, double xmax, int Nrows, int Nthr) {
    int Nhit = 0;  //number of hits
    double ymax = d*(Nrows-1);  //maximum of y of the box
    double xc, yc;
    double x_theta, y_theta, theta;
    double yrow;
    //iteriation on the total number of throws
    for (int j=0;j<Nthr;++j) {
        xc = rnd.Rannyu(0, xmax);  //generation of the center of the needle
        yc = rnd.Rannyu(0, ymax);
        x_theta = rnd.Rannyu(-1, 1);  //generation of the orientation
        y_theta = rnd.Rannyu(0, 1);
        theta = rand_theta(x_theta, y_theta);
        while (theta == false) {
            x_theta = rnd.Rannyu(-1, 1);
            y_theta = rnd.Rannyu(0, 1);
            theta = rand_theta(x_theta, y_theta);        
        }
        //throws the needle until it is in the box
        while ( is_in_the_box(L, d, xmax, ymax, xc, yc, theta) == false ) {
            xc = xmax * rnd.Rannyu();
            yc = ymax * rnd.Rannyu();
            theta = rand_theta(x_theta, y_theta);
            while (theta == false) {
                x_theta = rnd.Rannyu(-1, 1);
                y_theta = rnd.Rannyu(0, 1);
                theta = rand_theta(x_theta, y_theta);        
            }          
        }
        //check if the needle generated has intercected a line
        yrow = round(yc/d) * d;  
        if ( intercept(L, yc, theta, yrow) == true ) Nhit += 1;
    }
    return (double) 2*L*Nthr/( (double) Nhit*d );   
}

//function for statistical uncertainty estimation
double error (const vector<double> &AV, const vector<double> &AV2, int n) {
    if (n==0) return 0;
    else {
        return sqrt((AV2[n] - AV[n]*AV[n])/n);
    }
}

int main (int argc, char * argv[]) {

    //parameters of the experiment

    int Nthr = 1000; //number of throws used for a single Pi estimation
    int Nrows = 1001; //number of rows
    double d = 1.0; //distance between the rows
    double L = 1.8; //lenght of the needle
    double xmax = (Nrows-1)*d; //lenght of the box along x-axis
    int M = 10000; //total number of Pi estimations
    int N = 100; //number of blocks 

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

    vector<double> sum_cum, sum_cum_sqr, error_bar; //vectors for cumulative averages
    double current_mean = 0;

    vector<double> one_block_mean; 
    vector<double> one_block_mean_sqr;

    //cicle on the blocks
    for (int i=0; i<N; ++i) {
        //cicle on the throws for each block
        for (int j=0; j<M/N; ++j) {
            current_mean += Pi_ext(rnd, L, d, xmax, Nrows, Nthr)/(M/N);
        }
        one_block_mean.push_back(current_mean);
        one_block_mean_sqr.push_back(current_mean*current_mean);
        current_mean = 0;
    }
    
//cumulative averages
    double current_arg_1 = 0;
    double current_arg_2 = 0;
    for (int i=0; i<N; ++i) {
        if (i == 0) {
            sum_cum.push_back(one_block_mean[i]);
            sum_cum_sqr.push_back(one_block_mean_sqr[i]);
            current_arg_1 = one_block_mean[i];
            current_arg_2 = one_block_mean_sqr[i];            
        }
        else {
            current_arg_1 += one_block_mean[i];
            current_arg_2 += one_block_mean_sqr[i];
            sum_cum.push_back(current_arg_1/(i+1));
            sum_cum_sqr.push_back(current_arg_2/(i+1));
        }
        error_bar.push_back(error(sum_cum, sum_cum_sqr, i));
    }

//creation of the output file  (column 1 = number of blocks, column 2 = Pi, column 3 = err.)
    ofstream Write_out;
    Write_out.open("es_3-1_Lec1_L18.out");
    if (Write_out.is_open()){
        for (int i = 0; i < N; ++i) {
            Write_out << (i+1) << "   " <<sum_cum[i]<< "    " <<error_bar[i] << endl;;
        }
    } else cerr << "PROBLEM: Unable to open es_3-1_Lec1.out" << endl;
    Write_out.close();


    return 0;
}

