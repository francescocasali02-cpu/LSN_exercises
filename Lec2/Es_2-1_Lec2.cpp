#include <iostream>
#include <fstream>
#include <cmath>
#include <cstdlib>
#include <vector>
#include "random.h"
#include "Point.h"

using namespace std;

//function that returns a unitary vector in a uniform random direction:
//-in a cubic lattice (discrete random walk)
//-in the solid angle (continuum random walk) 
Point random_step (bool is_discrete, Random & rnd) {
    //discrete case
    if (is_discrete == true) {
        int rand_val = (int) ((double)6 * (double)rnd.Rannyu());
        if (rand_val == 0) {
            Point p(1, 0, 0);
            return p;
        }
        if (rand_val == 1) {
            Point p(-1, 0, 0);
            return p;
        }
        if (rand_val == 2) {
            Point p(0, 1, 0);
            return p;
        }
        if (rand_val == 3) {
            Point p(0, -1, 0);
            return p;
        }
        if (rand_val == 4) {
            Point p(0, 0, 1);
            return p;
        }
        if (rand_val == 5) {
            Point p(0, 0, -1);
            return p;
        }
    }
    else {
        //continuum case
        double phi = rnd.Rannyu() * 2*M_PI;
        double theta = acos(1-2*rnd.Rannyu());
        double x = sin(theta)*cos(phi);
        double y = sin(theta)*sin(phi);
        double z = cos(theta);
        Point p(x,y,z);
        return p;
    }
    
}

//function for statistical uncertainty estimation
double error (double AV, double AV2, int n) {
    if (n==1) return 0;
    else return sqrt((AV2 - AV*AV)/(n-1));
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
    
    int M = 10000; //total number of random walk simulations
    int N = 100; //number of blocks for the averages
    int N_passi = 100; //number of steps for each random walk

    bool is_discrete = false; //if "false" the simulation is a continuum random walk

    vector<double> one_block_RNDMW;  //vector for the storage of single-block averages
    vector<Point> steps;  //vector of Point objects that stores the trajectory
    vector<vector<double>> Traj(N_passi+1, vector<double>(3,0));  //vector the 3D coordinates of an example of the trajectory
    Point p(0,0,0);  //starting point
    Point null(0,0,0);
    double one_block_mean = 0;
    double mean = 0;
    vector<double> RNDMW(N_passi+1, 0);
    vector<double> RNDMW_sqr(N_passi+1, 0);
    vector<double> error_RNDMW(N_passi+1, 0);

//simulation of the random walk

    //cicle on blocks
    for (int j=0; j<N; ++j) {
        //cicle on steps
        for (int i=0; i<=N_passi; ++i) {
            //computing the one-block average of the i-th step
            for (int k=0; k<M/N; ++k) {
                if (i == 0) {
                    steps.push_back(null);
                    one_block_mean = 0;
                }
                else {
                    steps[k] += random_step(is_discrete, rnd);
                    one_block_mean += steps[k].modulus_sqr() / (M/N);
                }
            }
            //fill the trajectory matrix for the 3D plot of one arbitrary trajectory 
            Traj[i][0] = steps[0].x_point(); 
            Traj[i][1] = steps[0].y_point(); 
            Traj[i][2] = steps[0].z_point(); 
            //updating the total averages 
            one_block_RNDMW.push_back( sqrt(one_block_mean) );
            RNDMW[i] += one_block_RNDMW[i] / N;
            RNDMW_sqr[i] += one_block_RNDMW[i]*one_block_RNDMW[i]/ N;
            one_block_mean = 0;
        }
        one_block_RNDMW.clear();
        steps.clear();
    }
    
    //computing the error for each step
    for (int i=0; i<N_passi+1; ++i) {
        error_RNDMW[i] = error(RNDMW[i], RNDMW_sqr[i], N);
    }

//output file 1: column 1 = step index, column 2 = sqrt(<|r|^2>), column 3 = error
    ofstream Write_out;
    Write_out.open("es_2-1_Lec2_rmean_cont.out");
    if (Write_out.is_open()){
        for (int i = 0; i < N_passi+1; ++i) {
            Write_out<<i<<"    "<<RNDMW[i]<<"    "<<error_RNDMW[i]<<endl;
        }
    } else cerr << "PROBLEM: Unable to open es_2-1_Lec2_rmean.out" << endl; 
    Write_out.close();

//output file 2: column 1 = step index, column 2 = x, column 3 = y, column 4 = z
    Write_out.open("es_2-1_Lec2_Traj_cont.out");
    if (Write_out.is_open()){
        for (int i = 0; i < N_passi+1; ++i) {
            Write_out<<i<<"    "<<Traj[i][0]<<"    "<<Traj[i][1]<<"    "<<Traj[i][2]<<endl;
        }
    } else cerr << "PROBLEM: Unable to open es_2-1_Lec2_Traj.out" << endl;
    Write_out.close();

    return 0;
}