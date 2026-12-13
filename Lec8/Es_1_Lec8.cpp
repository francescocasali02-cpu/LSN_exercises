#include <iostream>
#include <fstream>
#include <cmath>
#include <cstdlib>
#include <vector>
#include <iomanip>
#include "random.h"
#include "Point.h"

using namespace std;

//function for statistical uncertainty estimation
double error (const vector<double> &AV, const vector<double> &AV2, int n) {
    if (n==0) return 0;
    else {
        return sqrt((AV2[n] - AV[n]*AV[n])/n);
    }
}

//function that returns the vector of temperatures used in the simulated annealing
//the values are taken from: tmax * exp( (-1)*pow(((i+1)*dx/tmax), 2) )
vector<double> T_vec (double tmax, double N_temp) {
    vector<double> T;
    double dx = tmax*sqrt(log(100))/N_temp;
    double curr_t;
    T.push_back(tmax);
    for (int i=0; i<N_temp; ++i) {
        curr_t = tmax * exp( (-1)*pow(((i+1)*dx/tmax), 2) );
        T.push_back(curr_t);
    }
    return T;
}

//pdf (not normalized) |Psi(x)|^2
double pdf (double x, double mu, double sig) {
    return exp( -(x-mu)*(x-mu)/(sig*sig) ) + exp( -(x+mu)*(x+mu)/(sig*sig) ) + 2 * exp (- (x*x + mu*mu)/(sig*sig));
}

//local energy
double E_loc (double x, double mu, double sig) {
    return ( 1/(2*pow(sig,4)) ) * ( sig*sig -mu*mu -x*x + 2*x*mu*tanh(x*mu/pow(sig,2)) ) + pow(x,4) -5*pow(x,2)/2;
}

//function that returns the acceptance probabilty of the move
double P_accept (double pdf(double,double,double), Point & curr_pos, Point & prop_move, double mu, double sig) {
    double p_y = pdf(curr_pos.x_point(), mu, sig);
    double p_x = pdf(prop_move.x_point(), mu, sig);
    double r = p_x/p_y;
    return min(1.0, r);
}

//function that makes one step of the Metropolis algorithm
double metro (Random & rnd, double pdf(double,double,double), Point & cur_pos, double l, double mu, double sig) {
    double x;
    x = rnd.Rannyu(-l, l);
    Point step(x,0,0);
    Point prop_move = cur_pos + step;
    double alfa = P_accept (pdf, cur_pos, prop_move, mu, sig);
    double rand = rnd.Rannyu();
    if (rand < alfa) {
        cur_pos += step;
        return alfa;
    }
    else {
        return alfa;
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
    
//sampling of |Psi(x)|^2

    //variational parameters
    double mu = 0.805082;
    double sig = 0.621392;

    //Metropolis parameters
    Point rnd_walk(0,0,0);  //Point object for the random walk
    int N_step = 1000000;  //total number of Metropolis steps
    int N_block = 100;  //number of blocks
    int N_eq = 100000;  //number of equilibration steps
    double l_step = sig*2.3;  //maximum length of the Metropolis step
    // double l_step = sig*5;  //maximum length of the Metropolis step

    vector<double> x_path;  //vector to store the walker path
    vector<double> block_mean_eq;  //block averages for the equilibartion run
    vector<double> block_mean_sqr_eq;
    double current_alfa;  //acceptance probability
    double alfa_mean = 0;  
    double curr_mean = 0;
    double curr_x = 0;

//equilibration run

    x_path.push_back(rnd_walk.x_point());
    //cicle on blocks
    for (int i=0; i<N_block;++i) {
        //cicle on equilibration steps per block
        for (int j=0; j<N_eq/N_block; ++j) {
            current_alfa = metro(rnd, pdf, rnd_walk, l_step, mu, sig);
            curr_x = rnd_walk.x_point();
            alfa_mean += current_alfa/N_eq;
            curr_mean += E_loc(curr_x, mu, sig)/(N_eq/N_block);
        }
        block_mean_eq.push_back(curr_mean);
        block_mean_sqr_eq.push_back(curr_mean*curr_mean);
        curr_mean = 0;
    }
    cout<<"average acceptance ratio during the equilibration "<<alfa_mean<<endl;
    
//measure run

    //(not that the walk continues from the end of the equilibration run)
    curr_mean = 0;
    vector<double> block_mean;  //block averages for the measure run
    vector<double> block_mean_sqr;
    curr_x=0;
    //cicle on blocks
    for (int i=0; i<N_block; ++i) {
        //cicle on steps per block
        for (int j=0; j<N_step/N_block; ++j) {
            current_alfa = metro(rnd, pdf, rnd_walk, l_step, mu, sig);
            curr_x = rnd_walk.x_point();
            x_path.push_back(curr_x);
            curr_mean += E_loc(curr_x, mu, sig)/(N_step/N_block);
        }
        block_mean.push_back(curr_mean);
        block_mean_sqr.push_back(curr_mean*curr_mean);
        curr_mean = 0;
    }

//cumulative averages for both equilibration and measure run
    double current_arg_1_eq = 0;
    double current_arg_2_eq = 0;
    double current_arg_1 = 0;
    double current_arg_2 = 0;
    vector<double> cumul_mean_eq;  //vector to store cumulative averages
    vector<double> cumul_mean_sqr_eq;
    vector<double> error_mean_eq;
    vector<double> cumul_mean;
    vector<double> cumul_mean_sqr;
    vector<double> error_mean;

    for (int i=0; i<N_block; ++i) {
        if (i == 0) {
            cumul_mean_eq.push_back(block_mean_eq[i]);
            cumul_mean_sqr_eq.push_back(block_mean_sqr_eq[i]);
            current_arg_1_eq = block_mean_eq[i];
            current_arg_2_eq = block_mean_sqr_eq[i]; 
            cumul_mean.push_back(block_mean[i]);
            cumul_mean_sqr.push_back(block_mean_sqr[i]);
            current_arg_1 = block_mean[i];
            current_arg_2 = block_mean_sqr[i];           
        }
        else {
            current_arg_1_eq += block_mean_eq[i];
            current_arg_2_eq += block_mean_sqr_eq[i];
            cumul_mean_eq.push_back(current_arg_1_eq/(i+1));
            cumul_mean_sqr_eq.push_back(current_arg_2_eq/(i+1));
            current_arg_1 += block_mean[i];
            current_arg_2 += block_mean_sqr[i];
            cumul_mean.push_back(current_arg_1/(i+1));
            cumul_mean_sqr.push_back(current_arg_2/(i+1));
        }
        error_mean.push_back(error(cumul_mean, cumul_mean_sqr, i));
        error_mean_eq.push_back(error(cumul_mean_eq, cumul_mean_sqr_eq, i));
    }

//output file 1 (measure run): column 1 -> # of blocks, column 2 -> <H> block average, column 3 -> <H> cumulative average, column 4 -> error
    ofstream Write_out;
    Write_out.open("E_loc_absolute_best.out");
    if (Write_out.is_open()){
        Write_out<<"Number of blocks: "<<N_block<<endl;
        Write_out<<"       "<<"<H> block"<<"       "<<"<H> cumulative"<<"       "<<"errore <H>"<<endl;
        for (int i = 0; i < N_block; ++i) {
            Write_out<<i+1<<"          "<<block_mean[i]<<"          "<<cumul_mean[i]<<"          "<<error_mean[i]<<endl;
        }
    } 
    else cerr << "PROBLEM: Unable to open file output" << endl;
    Write_out.close();

// //output file 2 (thermalization run): column 1 -> # of blocks, column 2 -> <H> block average, column 3 -> <H> cumulative average, column 4 -> error
//     Write_out.open("E_loc_equil.out");
//     if (Write_out.is_open()){
//         Write_out<<"Number of blocks: "<<N_block<<endl;
//         Write_out<<"       "<<"<H> block"<<"       "<<"<H> cumulative"<<"       "<<"errore <H>"<<endl;
//         for (int i = 0; i < N_block; ++i) {
//             Write_out<<i+1<<"          "<<block_mean_eq[i]<<"          "<<cumul_mean_eq[i]<<"          "<<error_mean_eq[i]<<endl;
//         }
//     } 
//     else cerr << "PROBLEM: Unable to open file output" << endl;
//     Write_out.close();

//output file 3: path of the walker ----> column 1 -> step, column 2 -> x position
    Write_out.open("path_absolute_best.out"); 
    if (Write_out.is_open()){
        for (int i = 0; i < N_step; ++i) {
            if(i%100==0) Write_out<<i+1<<"    "<<x_path[i]<<endl; 
        }
    } 
    else cerr << "PROBLEM: Unable to open file output" << endl;

//     Write_out.close();

    return 0;
}