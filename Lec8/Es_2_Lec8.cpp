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
double error (double AV, double AV2, int n) {
    if (n==1) return 0;
    else return sqrt((AV2 - AV*AV)/(n-1));
}

//function that returns the vector of temperatures used in the simulated annealing
//the values are taken from: tmax * exp( (-1)*pow(((i+1)*dx/tmax), 2) )
vector<double> T_vec (double tmax, double tmin, double N_temp) {
    vector<double> T;
    //double dx = tmax*sqrt(log(1000))/(N_temp-1);
    double dx = tmax*sqrt(log(tmax/tmin))/(N_temp-1);
    double curr_t;
    T.push_back(tmax);
    for (int i=0; i<N_temp; ++i) {
        curr_t = tmax * exp( (-1)*pow( (i+1)*dx/tmax, 2 ) );
        T.push_back(curr_t);
    }
    return T;
}

// vector<double> T_vec (double tmax, double N_temp) {
//     vector<double> T;
//     double dx = tmax*0.009/(N_temp-1);
//     double curr_t;
//     T.push_back(tmax);
//     for (int i=0; i<N_temp; ++i) {
//         curr_t = -dx*(i+1) + tmax;
//         T.push_back(curr_t);
//     }
//     return T;
// }

//pdf (not normalized) |Psi(x)|^2
double pdf (double x, double mu, double sig) {
    return exp( -(x-mu)*(x-mu)/(sig*sig) ) + exp( -(x+mu)*(x+mu)/(sig*sig) ) + 2 * exp (- (x*x + mu*mu)/(sig*sig));
}

//"local energy" for the evaluation of <H>
double E_loc (double x, double mu, double sig) {
    return ( 1/(2*pow(sig,4)) ) * ( sig*sig -mu*mu -x*x + 2*x*mu*tanh(x*mu/pow(sig,2)) ) + pow(x,4) -5*pow(x,2)/2;
}

//function that return the acceptance probability of the proposed move in the M(RT)^2
double P_accept (double pdf(double,double,double), Point & curr_pos, Point & prop_move, double mu, double sig) {
    double p_y = pdf(curr_pos.x_point(), mu, sig);
    double p_x = pdf(prop_move.x_point(), mu, sig);
    double r = p_x/p_y;
    return min(1.0, r);
}

//function that executes one Metropolis step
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

//function that evaluates <H> and its uncertainty with the given variational parameters using M(RT)^2
vector<double> H_mean (Random & rnd, double pdf(double,double,double), double mu, double sig) {
    Point rnd_walk(0,0,0);  //starting point of the Markov chain
    int N_step = 100000;  //total number of steps
    int N_block = 100;  //number of blocks
    int N_eq = 10000; //numero di step per equilibrare il campionamento
    double l_step = sig*2.3;  //maximum length of the Metropolis step

    double current_alfa;
    double alfa_mean = 0;

    //equilibration steps
    for (int i=0; i<N_eq; ++i) {
        current_alfa = metro(rnd, pdf, rnd_walk, l_step, mu, sig);
        alfa_mean += current_alfa/N_eq;
    }
    
    //measure steps
    double curr_mean = 0;
    double curr_x;
    vector<double> block_mean;
    vector<double> block_mean_sqr;
    for (int i=0; i<N_block; ++i) {
        for (int j=0; j<N_step/N_block; ++j) {
            current_alfa = metro(rnd, pdf, rnd_walk, l_step, mu, sig);
            curr_x = rnd_walk.x_point();
            curr_mean += E_loc(curr_x, mu, sig)/(N_step/N_block);
        }
        block_mean.push_back(curr_mean);
        block_mean_sqr.push_back(curr_mean*curr_mean);
        curr_mean = 0;
    }

    //evaluation of the mean energy and the error
    vector<double> H_vec(2);
    curr_mean = 0;
    double curr_mean_sqr = 0;
    double error_mean;
    for (int i=0; i<N_block; ++i) {
        curr_mean += block_mean[i]/N_block;
        curr_mean_sqr += block_mean_sqr[i]/N_block;       
    }
    error_mean = error(curr_mean, curr_mean_sqr, N_block);
    H_vec[0] = curr_mean;
    H_vec[1] = error_mean;
    return H_vec;
}

//function that executes one step of the simulated annealing
double annealing_step (Random & rnd, vector<double> & mu, vector<double> & sig, vector<double> & Energy, vector<double> & error_energy, double l_var, double T) {
    double current_mu = mu.back();  //current position in the parameter' space
    double current_sig = sig.back(); 
    double mu_proposed;  
    double sig_proposed;
    mu_proposed = abs ( current_mu + rnd.Rannyu(-l_var, l_var) );  //proposed move in the parameter' space
    sig_proposed = abs( current_sig + rnd.Rannyu(-l_var, l_var) );
    vector<double> L_curr = H_mean(rnd, pdf, current_mu, current_sig);  //current value of the loss-function
    vector<double> L_prop = H_mean(rnd, pdf, mu_proposed, sig_proposed);  //loss-function with the proposed step
    double P_acc = min (1.0, exp( (-1/T)*(L_prop[0] - L_curr[0]) ) );  //acceptance probability of the simulated annealing
    double r = rnd.Rannyu();
    //decision on the move
    if (r < P_acc) {
        mu.push_back(mu_proposed);
        sig.push_back(sig_proposed);
        Energy.push_back(L_prop[0]);
        error_energy.push_back(L_prop[1]);
    }
    else {
        mu.push_back(current_mu);
        sig.push_back(current_sig);
        Energy.push_back(L_curr[0]);
        error_energy.push_back(L_curr[1]);       
    }
    
    return P_acc;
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
    

//parameters and variables for the algorithm

    //initial value of the variation parameters
    double mu = 3;
    double sig = 3;

    double l_var = 0.1;  //maximum length of the proposal step in the simulated annealing algorithm
    vector<double> mu_vec;  //vector to store the mu path during the annealing
    vector<double> sig_vec;  //vector to store the sigma path during the annealing
    vector<double> Energy;  //vectors to store energy and its uncertainty during the annealing
    vector<double> error_energy;

    mu_vec.push_back(mu);
    sig_vec.push_back(sig);
    
    vector<double> First_Energy = H_mean(rnd, pdf, mu, sig);
    Energy.push_back( First_Energy[0] );
    error_energy.push_back( First_Energy[1] );
    First_Energy.clear();

//MINIMIZATION OF <H> VIA SIMULATED ANNEALING

    int M = 100;  //number of minimization step for each temperature's value 
    int N_temp = 20;  //number of temperatures used  
    double t_max = 10;  //maximum temperature
    double t_min = 0.00001; //minimum temperature
    vector<double> Temp = T_vec(t_max, t_min, N_temp);  //creation of the temperatures' vector
    double P_acc_mean = 0;

    //cicle on the temperaures
    for (int i=0; i<N_temp; ++i) {
        //cicle on the steps per temperature
        for (int j=0; j<M; ++j) {
            P_acc_mean += annealing_step(rnd, mu_vec, sig_vec, Energy, error_energy, l_var, Temp[i])/M;
        }
        cout<<"average acceptance probability for the annealing move: "<<P_acc_mean<<endl;
        cout<<"///////////////////////////////"<<endl;
        cout<<"END OF TEMPERATURE "<<i<<"-TH"<<endl;
        cout<<"///////////////////////////////"<<endl;
        P_acc_mean = 0;
    }


    ofstream Write_out;
    Write_out.open("Energy_absolute_best.out");
    if (Write_out.is_open()){
        Write_out<<"Step"<<"          "<<"<H>"<<"          "<<"Error"<<endl;
        for (int i = 0; i < N_temp*M+1; ++i) {
            Write_out<<i<<"          "<<Energy[i]<<"          "<<error_energy[i]<<endl;
        }
    } 
    else cerr << "PROBLEM: Unable to open file output" << endl;
    Write_out.close();

    Write_out.open("Trajectory_absolute_best.out");
    if (Write_out.is_open()){
        Write_out<<"Step"<<"          "<<"mu"<<"          "<<"sigma"<<endl;
        for (int i = 0; i < N_temp*M+1; ++i) {
            Write_out<<i<<"          "<<mu_vec[i]<<"          "<<sig_vec[i]<<endl;
        }
    } 
    else cerr << "PROBLEM: Unable to open file output" << endl;
    Write_out.close();  


    return 0;
}