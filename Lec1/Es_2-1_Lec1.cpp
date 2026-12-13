#include <iostream>
#include <fstream>
#include <cmath>
#include "random.h"
#include <cstdlib>
#include <vector>

using namespace std;

//function that returns a number distribuited exponentially from a uniform one
double exp_dist (double y, double lamb) {
    return (-1/lamb)*log(1-y);
}

//function that returns a number distribuited like Cauchy from a uniform one
double cauchy_dist (double y, double mean, double gamma) {
    return (mean + gamma * tan(M_PI*(y-0.5)));
}

int main (int argc, char * argv[]) {

    int Nthrows = 10000;  //total number of throws
    int N_vec[4];  //vector containing the number on which the avaregaes will be calculated 
    N_vec[0]=1;
    N_vec[1]=2;
    N_vec[2]=10;
    N_vec[3]=100;   

    //matrices of dimension 4 X 10^4 for the dynamical storage of Sn = (1/n) * Sum_i (x_i) in the 3 cases:
    //rows --> values of N_vec
    //columns --> values of Sn

    vector<vector<double>> M_std;
    vector<vector<double>> M_exp;
    vector<vector<double>> M_cauchy;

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

    double randval;
    double stdval;
    double cauchyval;
    double expval;
    int std_dice;
    int cauchy_dice;
    int exp_dice;
    double mean_std=0;
    double mean_cauchy=0;
    double mean_exp=0;
    //vectors for temporary storing Sn
    vector<double> mean_vec_std;
    vector<double> mean_vec_cauchy;
    vector<double> mean_vec_exp;

    double P_thr = 0.01;  //probability threshold for distributions with unbounded domain
    double mu = 0; //center of the Cauchy distribution
    double exp_max_sample = log(1/P_thr);  //greater values are rejected
    double cauchy_max_sample = exp_max_sample; //greater values are rejected (in absolute value)

    //iteration on the values of N_vec
    for (int i=0;i<4;++i) {
        //iteration on the throws
        for(int j=0;j<Nthrows;++j) {
            //iretation for the evaluation of the averages
            for(int k=0;k<N_vec[i];++k) {
                stdval = rnd.Rannyu();
                cauchyval = cauchy_dist(stdval, mu, 1);
                expval = exp_dist(stdval, 1);
                while (abs(cauchyval) > cauchy_max_sample) {
                    cauchyval = cauchy_dist(rnd.Rannyu(), mu, 1.0);
                }
                while (expval > exp_max_sample) {
                    expval = exp_dist(rnd.Rannyu(), 1.0);
                }
                //converting the numbers obtained in dice faces
                std_dice = (int)(stdval*6) + 1;
                cauchy_dice = (int) ((abs(cauchyval)/cauchy_max_sample)*6.0) + 1;
                exp_dice = (int) ((expval/exp_max_sample)*6.0) + 1;
                //evaluation of Sn
                mean_std += (double)std_dice/N_vec[i];
                mean_cauchy += (double)cauchy_dice/N_vec[i];
                mean_exp += (double)exp_dice/N_vec[i];
            }
        //filling of the rows of the matrices
        mean_vec_std.push_back(mean_std);
        mean_vec_cauchy.push_back(mean_cauchy);
        mean_vec_exp.push_back(mean_exp);
        mean_std = 0;
        mean_cauchy = 0;
        mean_exp = 0;
        }
    M_std.push_back(mean_vec_std);
    M_cauchy.push_back(mean_vec_cauchy);
    M_exp.push_back(mean_vec_exp);
    mean_vec_std.clear();
    mean_vec_cauchy.clear();
    mean_vec_exp.clear();
    }

    //output file:
    //first 4 columns --> Nthrows values of Sn in the cases N=1,2,10,100 for the uniform distribution
    //next 4 columns --> Nthrows values of Sn in the cases N=1,2,10,100 for the Cauchy distribution
    //last 4 columns --> Nthrows values of Sn in the cases N=1,2,10,100 for the exponential distribution

    ofstream Write_out;
    Write_out.open("es_2-1_Lec1.out");
    if (Write_out.is_open()) {
        for (int i=0;i<Nthrows;++i) {
            for (int j=0;j<3;++j) {
                if (j==0) {
                    Write_out<<M_std[0][i]<<"   "<<M_std[1][i]<<"   "<<M_std[2][i]<<"   "<<M_std[3][i];
                }
                else if (j==1) {
                    Write_out <<"   "<<M_cauchy[0][i]<<"    "<<M_cauchy[1][i]<<"    "<<M_cauchy[2][i]<<"    "<<M_cauchy[3][i];
                }
                else {
                    Write_out <<"   "<<M_exp[0][i]<<"   "<<M_exp[1][i]<<"    "<<M_exp[2][i]<<"    "<<M_exp[3][i]<<endl;
                }
            }
        }
    }
    else cerr << "PROBLEM: Unable to open es_2-1_Lec1.out" << endl;
    Write_out.close();

    return 0;

}