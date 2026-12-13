#include <iostream>
#include <fstream>
#include <cmath>
#include <cstdlib>
#include <vector>
#include "random.h"
#include "Point.h"

using namespace std;

//distribution: |Psi_100(x,y,z)|^2
double P_100 (double x, double y, double z) {
    return (exp((-1)*2*sqrt(x*x + y*y + z*z)))/M_PI;
}

//distribution: |Psi_210(x,y,z)|^2
double P_210 (double x, double y, double z) {
    double r = sqrt(x*x + y*y + z*z);
    return (1/(32*M_PI)) * pow(z,2) * exp(-r);
}

//function that returns the acceptance probability of the move
double P_accept (double pdf(double, double, double), Point curr_pos, Point prop_move ) {
    double p_y = pdf(curr_pos.x_point(), curr_pos.y_point(), curr_pos.z_point());
    double p_x = pdf(prop_move.x_point(), prop_move.y_point(), prop_move.z_point());
    double r = p_x/p_y;
    return min(1.0, r);
}

//step of Metropolis algorithm:
//propose a move with probability T(x|y), evaluate P_accept and update the position;
//the function returns the acceptance probability
double metro (bool is_gauss, Random & rnd, double pdf(double, double, double), Point & cur_pos, double l) {
    double x,y,z;
    if (is_gauss == true) {
        x = rnd.Gauss(0, l);
        y = rnd.Gauss(0, l);
        z = rnd.Gauss(0, l);       
    }
    else {
        x = rnd.Rannyu(-l, l);
        y = rnd.Rannyu(-l, l);
        z = rnd.Rannyu(-l, l);
    }
    Point step(x,y,z);
    Point prop_move = cur_pos + step;
    double alfa = P_accept (pdf, cur_pos, prop_move);
    double rand = rnd.Rannyu();
    if (rand < alfa) {
        cur_pos += step;
        return alfa;
    }
    else {
        return alfa;
    }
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

    //parameters for the Metroplis algorithm

    bool is_P100 = false; //if true uses the distribution P100, otherwise uses P210
    bool is_Gauss = true;  //if true uses a gaussian as T(x|y), otherwise uniform

    double l_P100 = 1.2225;  //length parameter for uniform T(x|y): 
    double l_P210 = 2.97;     //it is the maximum length for the proposed move

    double sigma_P100 = 0.76;  //length parameter for gaussian T(x|y):
    double sigma_P210 = 1.55;  //it is the standard deviation

    Point path(10, 10, 10);  //Point object to describe Metroplis' random walk, initialized at the starting point
    double x;
    double y;
    double z;

    vector<double> r_mean_vec;  //vectors for single-block averages
    vector<double> r_mean_sqr_vec; 

    int M=1000000;  //total number of steps of the M(RT)^2
    int N=1000;  //number of blocks

    double current_alpha; 
    double mean_alpha = 0;
    double r_mean_block = 0;
    int start_block = N/2;  //index of the first block from which averages will be evaluated
    vector<double> x_vec_path;  //vector for storing some sampled points of the distributions
    vector<double> y_vec_path;
    vector<double> z_vec_path;

//M(RT)^2 sampling

    //cicle on blocks
    for (int i=0; i<N; ++i) {
        //cicle on throws for each block
        for (int j=0; j<M/N; ++j) {
            //step of Metropolis algorithm
            if (is_P100 == true) {
                if (is_Gauss == true) current_alpha = metro(is_Gauss, rnd, P_100, path, sigma_P100);
                else current_alpha = metro(is_Gauss, rnd, P_100, path, l_P100);
            }
            else {
                if (is_Gauss == true) current_alpha = metro(is_Gauss, rnd, P_210, path, sigma_P210);
                else current_alpha = metro(is_Gauss, rnd, P_210, path, l_P210);
            }
            x = path.x_point();
            y = path.y_point();
            z = path.z_point();
            //update the mean acceptance probability
            mean_alpha += current_alpha/M;
            if (i >= start_block) {
                //update the block average <r> if equilibration is ended
                r_mean_block += (sqrt(x*x + y*y + z*z))/(M/N);
                if (j==0 || j==M/(4*N) || j==M/(2*N) || j==3*M/(4*N) || j==M/N-1) {
                    //update 
                    x_vec_path.push_back(x);
                    y_vec_path.push_back(y);
                    z_vec_path.push_back(z);
                }
            }
        }
        if (i >= start_block) {
            r_mean_vec.push_back(r_mean_block);
            r_mean_sqr_vec.push_back(r_mean_block*r_mean_block);
            r_mean_block = 0;
        }
    }

    vector<double> cum_mean_r;  //vector for cumulative averages
    vector<double> cum_mean_sqr_r; 
    vector<double> error_r;  //vector for errors
    double current_mean = 0;
    double current_mean_sqr = 0;


//cumulative averages

    double current_arg_1 = 0;
    double current_arg_2 = 0;
    int N_actual = (N-1) - start_block + 1; //actual number of blocks used

    for (int i=0; i<N_actual; ++i) {
        if (i == 0) {
            cum_mean_r.push_back(r_mean_vec[i]);
            cum_mean_sqr_r.push_back(r_mean_sqr_vec[i]);
            current_arg_1 = r_mean_vec[i];
            current_arg_2 = r_mean_sqr_vec[i];            
        }
        else {
            current_arg_1 += r_mean_vec[i];
            current_arg_2 += r_mean_sqr_vec[i];
            cum_mean_r.push_back(current_arg_1/(i+1));
            cum_mean_sqr_r.push_back(current_arg_2/(i+1));
        }
        error_r.push_back(error(cum_mean_r, cum_mean_sqr_r, i));
    }
    
    cout<<"average alpha:  "<<mean_alpha<<endl; 

//output files

    //plot of some sampled points: x, y, z
    ofstream Write_out;
    Write_out.open("es_1-1_Lec5_path_P210_gauss.out");
    if (Write_out.is_open()){
        //Write_out <<"X"<<"   "<<"Y"<<"   "<<"Z"<<endl;
        for (int i = 0; i < x_vec_path.size(); ++i) {
            Write_out<<x_vec_path[i]<<"    "<<y_vec_path[i]<<"    "<<z_vec_path[i]<<endl;
        }
    } else cerr << "PROBLEM: Unable to open es_1-1_Lec5_path.out" << endl;
    Write_out.close();

    //plot of <r>: column 1 -> # of blocks, column 2 -> cumulative <r>, column 3 -> error
    if (is_P100 == true) {
        if (is_Gauss == false) Write_out.open("es_1-1_Lec5_r_P100________.out");
        else Write_out.open("es_1-1_Lec5_r_P100_gauss.out");
    }
    else {
        if (is_Gauss == false) Write_out.open("es_1-1_Lec5_r_P210________.out");
        else Write_out.open("es_1-1_Lec5_r_P210_gauss.out");      
    }
    if (Write_out.is_open()){
        for (int i = 0; i < N_actual; ++i) {
            Write_out<<i+1<<"    "<<cum_mean_r[i]<<"    "<<error_r[i]<<endl;
        }
    } 
    else cerr << "PROBLEM: Unable to open file output" << endl;

    Write_out.close();
    
    return 0;
}