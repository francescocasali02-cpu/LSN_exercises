#include <iostream>
#include <fstream>
#include <cmath>
#include <cstdlib>
#include <armadillo>
#include <vector>
#include <algorithm>
#include "random.h"
#include "GATSP_MPI.h"
#include "mpi.h"

using namespace std;
using namespace arma;


//function that exchanges the best between two walkers using a "non-blocking" subroutine
void exchange (int N_cities, int rank, int rank_1, int rank_2, int walker_1, int walker_2, 
    irowvec & best_chrom_0, irowvec & best_chrom_1, MPI_Request& req, MPI_Status& stat1, MPI_Status& stat2) {

    if (rank != rank_1 and rank != rank_2) return;
    //implementation of the exchange in all the possible cases
    int itag=1; int itag2=2;
    if (rank_1 == rank_2) {
        if (walker_1 != walker_2) swap(best_chrom_0, best_chrom_1);
    }
    else {
        irowvec vec_1(N_cities-1), vec_2(N_cities-1);
        vector<int> vec_copy_1(N_cities-1);  //necessary copies for the data type in input to Isend and Recv 
        vector<int> vec_copy_2(N_cities-1);
        if (walker_1 == 0 and walker_2 == 0) {
            vec_1 = best_chrom_0;
            vec_2 = best_chrom_0;
        }
        else if (walker_1 == 1 and walker_2 == 1) {
            vec_1 = best_chrom_1;
            vec_2 = best_chrom_1;        
        }
        else if (walker_1 == 1 and walker_2 == 0) {
            vec_1 = best_chrom_1;
            vec_2= best_chrom_0;        
        }
        else if (walker_1 == 0 and walker_2 == 1) {
            vec_1 = best_chrom_0;
            vec_2 = best_chrom_1;        
        }
        for(int i=0; i<N_cities-1; ++i) {
            vec_copy_1[i] = vec_1[i];
            vec_copy_2[i] = vec_2[i];
        }

        if (rank == rank_1) {
            MPI_Isend(&vec_copy_1[0],N_cities-1,MPI_INT,rank_2,itag, MPI_COMM_WORLD,&req);
            MPI_Recv(&vec_copy_2[0],N_cities-1,MPI_INT,rank_2,itag2,MPI_COMM_WORLD,&stat2);
            MPI_Wait(&req, &stat1);
            for(int i=0; i<N_cities-1; ++i) {
                vec_2[i] = vec_copy_2[i];
            }
            if (walker_1 == 0) best_chrom_0 = vec_2;
            else best_chrom_1 = vec_2;
        }
        else if (rank == rank_2) {
            MPI_Send(&vec_copy_2[0],N_cities-1,MPI_INT,rank_1,itag2,MPI_COMM_WORLD);
            MPI_Recv(&vec_copy_1[0],N_cities-1,MPI_INT,rank_1,itag,MPI_COMM_WORLD, &stat1);
            for(int i=0; i<N_cities-1; ++i) {
                vec_1[i] = vec_copy_1[i];
            }
            if (walker_2 == 0) best_chrom_0 = vec_1;
            else best_chrom_1 = vec_1;
        }
    } 
}


int main (int argc, char * argv[]) {

    int size, rank;
    MPI_Init(&argc,&argv);
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    if (size > 4) {
        if (rank == 0) cerr << "Errore: massimo 4 rank" << endl;
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    MPI_Request req;
    MPI_Status stat1, stat2;
    double tstart = MPI_Wtime();

    //TSP parameters
    int N_pop_half = 100;       
    int N_pop = 2*N_pop_half; //size of the population (> 1 and always even) 
    // int N_cicle = 100;  //number of GA steps 
    int N_cicle = 200;  //number of GA steps 
    bool cartesian = true;  //if false uses data from input file cap_prov_ita.dat
    bool on_circle = true;  //if true TSP is solved for random cities on a unitary circle, otherwise inside a square
    int N_cities;  //number of cities 
    if (cartesian == true) N_cities = 34;
    else N_cities = 110;
    bool elitism = true;  //if true the single walker applied elitism after half of the steps
    int index_walker;  //walker's index inside the rank 
    int N_migr = 20;  //number of steps between two conscutive migrations 

//preparation of the random number generator
    Random rnd;  //Random object necessary in the case of random generation of the cities
    Random rnd_0;  //Random object for the walker 1 of the rank
    Random rnd_1;  //Random object for the walker 2 of the rank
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

    //initialization of the matrix of cities' coordinates
    mat cities(2, N_cities, arma::fill::zeros);


    //random generation of the cities in the circle and square cases
    if (cartesian == true) {
        double angle;
        double x_city, y_city;
        if (on_circle == true) {
            //generation on the unitary circumference
            for (int i=0; i<N_cities; ++i) {
                angle = rnd.Rannyu(0, 2*M_PI);
                cities(0, i) = cos(angle);
                cities(1, i) = sin(angle);
            }
        }
        else {
            //generation inside the unitary square
            for (int i=0; i<N_cities; ++i) {
                x_city = rnd.Rannyu(0, 1);
                y_city = rnd.Rannyu(0, 1);
                cities(0, i) = x_city;
                cities(1, i) = y_city;
            }
        }
    }

    //reading of input file: "cap_prov_ita.dat"
    else {
        ifstream input_cities("cap_prov_ita.dat");
        int i=0;
        if (input_cities.is_open()){
            while ( !input_cities.eof() ){
                input_cities >> cities(0, i) >> cities(1, i);
                ++i;
            }
        } else cerr << "PROBLEM: Unable to open cap_prov_ita.dat" << endl;
        input_cities.close();
    }


//random number initialization with different seeds for every walker
    if (rank == 0) {
        //preparazione rnd_0
        ifstream input("seed_0_0.in");
        if (input.is_open()){
            while ( !input.eof() ){
                input >> property;
                if( property == "RANDOMSEED" ){
                input >> seed[0] >> seed[1] >> seed[2] >> seed[3];
                rnd_0.SetRandom(seed,p1,p2);
                }
            }
            input.close();
        } else cerr << "PROBLEM: Unable to open seed_0_0.in" << endl;
        rnd_0.SaveSeed();
        //preparazione rnd_1
        input.open("seed_0_1.in");
        if (input.is_open()){
            while ( !input.eof() ){
                input >> property;
                if( property == "RANDOMSEED" ){
                input >> seed[0] >> seed[1] >> seed[2] >> seed[3];
                rnd_1.SetRandom(seed,p1,p2);
                }
            }
            input.close();
        } else cerr << "PROBLEM: Unable to open seed_0_1.in" << endl;
        rnd_1.SaveSeed();
        //fine preparazione
    }

    if (rank == 1) {
        //preparazione rnd_0
        ifstream input("seed_1_0.in");
        if (input.is_open()){
            while ( !input.eof() ){
                input >> property;
                if( property == "RANDOMSEED" ){
                input >> seed[0] >> seed[1] >> seed[2] >> seed[3];
                rnd_0.SetRandom(seed,p1,p2);
                }
            }
            input.close();
        } else cerr << "PROBLEM: Unable to open seed_1_0.in" << endl;
        rnd_0.SaveSeed();
        //preparazione rnd_1
        input.open("seed_1_1.in");
        if (input.is_open()){
            while ( !input.eof() ){
                input >> property;
                if( property == "RANDOMSEED" ){
                input >> seed[0] >> seed[1] >> seed[2] >> seed[3];
                rnd_1.SetRandom(seed,p1,p2);
                }
            }
            input.close();
        } else cerr << "PROBLEM: Unable to open seed_1_1.in" << endl;
        rnd_1.SaveSeed();
        //fine preparazione
    }

    if (rank == 2) {
        //preparazione rnd_0
        ifstream input("seed_2_0.in");
        if (input.is_open()){
            while ( !input.eof() ){
                input >> property;
                if( property == "RANDOMSEED" ){
                input >> seed[0] >> seed[1] >> seed[2] >> seed[3];
                rnd_0.SetRandom(seed,p1,p2);
                }
            }
            input.close();
        } else cerr << "PROBLEM: Unable to open seed_2_0.in" << endl;
        rnd_0.SaveSeed();
        //preparazione rnd_1
        input.open("seed_2_1.in");
        if (input.is_open()){
            while ( !input.eof() ){
                input >> property;
                if( property == "RANDOMSEED" ){
                input >> seed[0] >> seed[1] >> seed[2] >> seed[3];
                rnd_1.SetRandom(seed,p1,p2);
                }
            }
            input.close();
        } else cerr << "PROBLEM: Unable to open seed_2_1.in" << endl;
        rnd_1.SaveSeed();
        //fine preparazione
    }

    if (rank == 3) {
        //preparazione rnd_0
        ifstream input("seed_3_0.in");
        if (input.is_open()){
            while ( !input.eof() ){
                input >> property;
                if( property == "RANDOMSEED" ){
                input >> seed[0] >> seed[1] >> seed[2] >> seed[3];
                rnd_0.SetRandom(seed,p1,p2);
                }
            }
            input.close();
        } else cerr << "PROBLEM: Unable to open seed_3_0.in" << endl;
        rnd_0.SaveSeed();
        //preparazione rnd_1
        input.open("seed_3_1.in");
        if (input.is_open()){
            while ( !input.eof() ){
                input >> property;
                if( property == "RANDOMSEED" ){
                input >> seed[0] >> seed[1] >> seed[2] >> seed[3];
                rnd_1.SetRandom(seed,p1,p2);
                }
            }
            input.close();
        } else cerr << "PROBLEM: Unable to open seed_3_1.in" << endl;
        rnd_1.SaveSeed();
        //fine preparazione
    }
//end of the initialization

    //definition of the walkers: GATSP_MPI objects
    GATSP_MPI Walker_0(rnd_0, cities, N_cities, N_pop, N_cicle, rank, 0, cartesian);
    GATSP_MPI Walker_1(rnd_1, cities, N_cities, N_pop, N_cicle, rank, 1, cartesian);

    irowvec best_chrom_0;
    irowvec best_chrom_1;

    //vector for the migration of the bests:
    //couples[0] --> rank 0, walker 0
    //couples[1] --> rank 0, walker 1
    //ecc...
    irowvec couples(2*size);
    for (int i=0; i<2*size; ++i) couples[i] = i;


    int random_pos; 
    int rank_1, rank_2;
    int walk_1, walk_2;

//PARALLEL RUN OF THE WALKERS

    //iteration on the GA steps
    for (int i=0; i<N_cicle; ++i) {
        //random migration: exchange of the bests between randomly generated couples
        if (i > 0 && i % N_migr == 0) {
            best_chrom_0 = Walker_0.GA_MPI_Best_chrom();
            best_chrom_1 = Walker_1.GA_MPI_Best_chrom();
            //creation of the couples
            for (int k=2*size-1; k>=0; --k) {
                random_pos = int( rnd.Rannyu(0, k+1) );
                swap(couples[k], couples[random_pos]);
            }
            for (int k=0; k<2*size; k+=2) {
                rank_1 = int( double(couples[k]) / 2 );
                rank_2 = int( double(couples[k+1]) / 2 );
                if (couples[k]%2 == 0) walk_1 = 0;
                else walk_1 = 1;
                if (couples[k+1]%2 == 0) walk_2 = 0;
                else walk_2 = 1;
                if (rank == rank_1 or rank == rank_2) {
                    exchange (N_cities, rank, rank_1, rank_2, walk_1, walk_2, best_chrom_0, best_chrom_1, req, stat1, stat2);
                }   
            }
            //walkers' update with the received bests
            Walker_0.GA_MPI_Push_chrom(best_chrom_0);
            Walker_1.GA_MPI_Push_chrom(best_chrom_1);
        }
        //GA step
        Walker_0.GA_MPI_Step(elitism);
        Walker_1.GA_MPI_Step(elitism);
    }
    Walker_0.GA_MPI_Print_results();
    Walker_1.GA_MPI_Print_results();

    vector<double> best_recv(2*size, 0.0);
    vector<double> best_send(2, 0.0);
    best_send[0] = Walker_0.GA_MPI_Best_L();
    best_send[1] = Walker_1.GA_MPI_Best_L();

    //gathering of the final bests of each walker in the 0th-rank
    MPI_Gather(&best_send[0],2,MPI_DOUBLE,&best_recv[0],2,MPI_DOUBLE,0, MPI_COMM_WORLD);

    //extraction of the absolute best 
    if (rank == 0) {
        auto it = min_element(best_recv.begin(), best_recv.end());
        double absolute_best = *it;                          
        int best_index = distance(best_recv.begin(), it);

        int i;
        if (best_index % 2 == 0) i = 0;
        else i = 1; 

        cout<<"Best walker: "<<"rank = "<<int( double(best_index)/2 )<<",  walker's index: "<<i<<endl;
        if (cartesian == true) cout<<"Length of the best path: "<<absolute_best<<endl;
        else cout<<"Length of the best path: "<<6371 * absolute_best<<" Km"<<endl;
           
    }

    double tend = MPI_Wtime();
    if (rank == 0) cout<<"execution time: "<<tend-tstart<<" sec"<<endl;

    MPI_Finalize();
    return 0;
}