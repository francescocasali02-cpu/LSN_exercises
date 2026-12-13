#include <iostream>
#include <fstream>
#include <cmath>
#include <cstdlib>
#include <armadillo>
#include "random.h"

using namespace std;
using namespace arma;

//returns the cost of a given chromosome
double cost (const mat & cities, const arma::irowvec & chrom) {
    arma::irowvec chrom_copy = chrom;
    chrom_copy.insert_cols(0, 1);    
    double L = 0;    
    double x_1 = 0;
    double y_1 = 0;
    double x_2 = 0;
    double y_2 = 0;
    for (int i=1; i<chrom_copy.size(); ++i) {
        x_1 = cities( 0, chrom_copy(i) );
        y_1 = cities( 1, chrom_copy(i) );
        x_2 = cities( 0, chrom_copy(i-1) );
        y_2 = cities( 1, chrom_copy(i-1) );
        L += sqrt( pow(x_1-x_2, 2) + pow(y_1-y_2, 2) );
    }
    x_1 = cities( 0, chrom_copy(chrom_copy.size()-1) );
    y_1 = cities( 1, chrom_copy(chrom_copy.size()-1) );
    x_2 = cities( 0, 0 );
    y_2 = cities( 1, 0 );
    L += sqrt( pow(x_1-x_2, 2) + pow(y_1-y_2, 2) );
    return L;
}

bool constraints_check (const irowvec & chrom) {
    irowvec u = arma::unique(chrom);
    if (u.size() < chrom.size()) return false;
    else return true;
}

//selection operator:
//selects two parents taking in to account the cost function
irowvec selection (Random & rnd, int N_pop, vec cost_vec) {
    irowvec parents(2); //vector of parents
    int par_1 = 0;
    int par_2 = 1;
    double k = 3;  //exponent given to the cost
    //transformation of the costs in probabilities to be selected
    double norm = 1 / arma::accu(1/pow(cost_vec, k) );
    cost_vec = norm / pow(cost_vec, k);
    double r = rnd.Rannyu();
    //creation of a "cumulative" probability vector
    vec sample_space(N_pop+1);
    sample_space.zeros();
    for (int i=1; i<N_pop+1; ++i) {
        sample_space(i) = sample_space(i-1) + cost_vec(i-1);
    }
    //selection of parent 1
    for (int i=1; i<N_pop+1; ++i) {
        if (r >= sample_space(i-1) and r < sample_space(i)) {
            par_1 = i-1;
            break;
        }
    }
    //selection of parent 2 (imposed to be different from par_1)
    cost_vec.shed_row(par_1);
    norm = arma::accu(cost_vec);
    //normalization of the new probabilities
    cost_vec = (1 / norm) * cost_vec;
    sample_space.set_size(N_pop);      
    sample_space.zeros();
    for (int i=1; i<N_pop; ++i) {
        sample_space(i) = sample_space(i-1) + cost_vec(i-1);
    }
    r = rnd.Rannyu();
    for (int i=1; i<N_pop; ++i) {
        if (r >= sample_space(i-1) and r < sample_space(i)) {
            if (i-1 < par_1) par_2 = i-1;
            else par_2 = (i-1) + 1;
            break;
        }
    }
    parents(0) = par_1;
    parents(1) = par_2;
    return parents;
}

//cross-over operator
void crossover (Random & rnd, int N_cities, irowvec  & par_1, irowvec & par_2) {
    int cross_index = int (rnd.Rannyu(0, N_cities-2));
    irowvec copy_1 = par_1;  //parent 1
    irowvec copy_2 = par_2;  //parent 2
    irowvec son_1 = copy_1;  //son 1
    irowvec son_2 = copy_2;  //son 2
    int k_1=0;
    int k_2=0;
    //crossover
    for (int i=0; i<N_cities-1;++i) {
        for (int j=cross_index+1; j<N_cities-1; ++j) {
            if (copy_2[i] == copy_1[j]) {
                son_1[cross_index+1+k_1] = copy_2[i];
                k_1 += 1;
            }
            if (copy_1[i] == copy_2[j]) {
                son_2[cross_index+1+k_2] = copy_1[i];
                k_2 += 1;
            }
        }
    }
    //substitution of the parents
    par_1 = son_1;
    par_2 = son_2;
    return;
}

//permutation operator:
//permutes the m consecutive elements at the right or left of the input index (the index is counted in m)
//m > 0 --> permutation on the right; m < 0 --> permutation on the left
void permutation (Random & rnd, irowvec & chrom, int m, int index) {
    if (abs(m) <= 1) {
        cerr <<"Number of elements to permute must be greater than 1"<<endl;
        exit(1);
    }
    //if m > size of chrom --> total permutation
    else if (abs(m) >= chrom.size()) {
        int random_pos;
        for (int i=chrom.size()-1; i>=0; --i) {
            random_pos = int( rnd.Rannyu(0, i+1) );
            swap(chrom(i), chrom(random_pos));
        }
    }
    else {
        int random_pos;
        if (m > 0) {
            for (int k = m - 1; k >= 1; --k) {  // k = relative position in the block
                int j = int( rnd.Rannyu(0, k + 1) );  // j in 0 ... k 
                int pos_k = index + k;  // absolute position of k
                int pos_j = index + j;  // absolute position of j
                if (pos_k > (int)chrom.size() - 1) pos_k -= chrom.size();
                if (pos_j > (int)chrom.size() - 1) pos_j -= chrom.size();
                swap(chrom(pos_k), chrom(pos_j));
            }
        }
        if (m < 0) {
            for (int k = abs(m) - 1; k >= 1; --k) {
                int j = int( rnd.Rannyu(0, k + 1) );  // j in 0 ... k
                int pos_k = index - k;
                int pos_j = index - j;
                if (pos_k < 0) pos_k += chrom.size();
                if (pos_j < 0) pos_j += chrom.size();
                swap(chrom(pos_k), chrom(pos_j));
            }
        }
    }
} 

//inversion operator
void inversion(Random & rnd, irowvec & chrom) {
    int n = chrom.n_elem;
    int i = int(rnd.Rannyu(0, n));
    int j = int(rnd.Rannyu(0, n));
    if (i == j) return;
    if (i > j) std::swap(i, j);
    std::reverse(chrom.begin() + i, chrom.begin() + j + 1);
}

//mutation operator:
//it uses inversion and permutation on the input chromosome
void mutate (Random & rnd, irowvec & chrom, int N_cities, double P_exc, double P_4, double P_2, double P_tot, double P_inv) {
    double r;
    int index;
    //single exchange
    r = rnd.Rannyu();
    if (r < P_exc) {
        index = rnd.Rannyu(0, N_cities-1);
        //left or right permuation
        r = rnd.Rannyu();
        if (r > 0.5) {
            permutation(rnd, chrom, 2, index);
        }
        else {
            permutation(rnd, chrom, -2, index);
        }
    }
    //permutation of N/4 elements
    r = rnd.Rannyu();
    if (r < P_4) {
        index = rnd.Rannyu(0, N_cities-1);
        //left or right permuation
        r = rnd.Rannyu();
        int n = max(N_cities/4, 2);
        if (r > 0.5) {
            permutation(rnd, chrom, n, index);
        }
        else {
            permutation(rnd, chrom, -n, index);
        }
    }
    //permutation of N/2 elements
    r = rnd.Rannyu();
    if (r < P_2) {
        index = rnd.Rannyu(0, N_cities-1);
        //left or right permuation
        r = rnd.Rannyu();
        if (r > 0.5) {
            permutation(rnd, chrom, N_cities/2, index);
        }
        else {
            permutation(rnd, chrom, -N_cities/2, index);
        }
    }
    //total permutation
    r = rnd.Rannyu();
    if (r < P_tot) {
        permutation(rnd, chrom, N_cities-1, 0);
    }
    //inversion
    r = rnd.Rannyu();
    if (r < P_inv) {
        inversion(rnd, chrom);
    }
    return;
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


    int N_cities = 34;  //number of cities
    int N_pop_half = 200;       
    int N_pop = 2*N_pop_half;  //number of individuals in the population of "chromosomes" (always even)
    int N_cicle = 200;  //number of selection cicles 
    bool on_circle = true;  //if true the cities are generated on a unitary circumference, otherwise in a square

    mat cities(2, N_cities, arma::fill::zeros);  //matrix of cities
    double angle;
    double x_city, y_city;
    if (on_circle == true) {
        //generation of the cities on the unitary circumference
        for (int i=0; i<N_cities; ++i) {
            angle = rnd.Rannyu(0, 2*M_PI);
            cities(0, i) = cos(angle);
            cities(1, i) = sin(angle);
        }
    }
    else {
        //generation of the cities in the square
        for (int i=0; i<N_cities; ++i) {
            x_city = rnd.Rannyu(0, 1);
            y_city = rnd.Rannyu(0, 1);
            cities(0, i) = x_city;
            cities(1, i) = y_city;
        }
    }

    //Probabilities of mutations and cross-over
    double P_exc = 0.10;  //single exchange
    double P_4 = 0.04;  //permutation of N/4 cities
    double P_2 = 0.02;  //permutation of N/2 cities
    double P_tot = 0.009;  //total permutation
    double P_inv = 0.1;  //inversion
    double P_cross = 0.85;  //cross-over


    vec cross_ind_vec;

    //generation of the initial population
    imat pop(N_pop, N_cities-1, arma::fill::zeros);
    for (int i=0; i<N_pop; ++i) {
        pop.row(i) = arma::regspace<irowvec>(1, N_cities - 1);
    }
    irowvec current_row;
    for (int i=0; i<N_pop; ++i) {
        current_row = pop.row(i);
        permutation(rnd, current_row, N_cities-1, 0);
        pop.row(i) = current_row;
    }

    double r;
    imat modified_pop(N_pop, N_cities-1, arma::fill::zeros);  //population to be modified
    int best_1, best_2;  //index of parent 1 and 2 
    irowvec best_vec;  //vector of the parents 
    irowvec best_chrom(N_cities-1);  //vector for storing the best chromosome and apply elitism
    vec best_vec_fin(N_pop);  //vector for storing the best chromosome at the and of the run 
    best_vec_fin.zeros();

    irowvec par_1(N_cities-1);  //parent 1
    irowvec par_2(N_cities-1);  //parent 2
    vec cost_vec(N_pop);  //vector for storing the costs of the population 
    irowvec individual;  
    vec best_half(N_cicle, arma::fill::zeros);  //vector for storing <L> on the best half of the poulation at every cicle
    vec best_cost(N_cicle, arma::fill::zeros);  //vector for storing L_best at every cicle
    vec sorted_cost_vec(N_pop); 
    int best_index;
 
    //iteration on the selection cicles
    for (int i=0; i<N_cicle; ++i) {
        //evaluation of the costs
        for (int k=0; k<N_pop; ++k) {
            individual = pop.row(k);
            cost_vec(k) = cost(cities, individual);
        }
        sorted_cost_vec = arma::sort(cost_vec);
        best_cost[i] = sorted_cost_vec[0];
        best_half[i] = arma::accu(sorted_cost_vec.head(N_pop/2))/(N_pop/2);
        //generation of N_pop sons using selection and mutations
        for (int j=0; j<N_pop/2; ++j) {
            best_vec = selection(rnd, N_pop, cost_vec);
            best_1 = best_vec(0);
            par_1 = pop.row(best_1);
            best_2 = best_vec(1);
            par_2 = pop.row(best_2);
            r = rnd.Rannyu();
            //crossover
            if (r < P_cross) crossover(rnd, N_cities, par_1, par_2);
            //mutation of the sons (or the parents if cross-over didn't happen)
            mutate(rnd, par_1, N_cities, P_exc, P_4, P_2, P_tot, P_inv);     
            mutate(rnd, par_2, N_cities, P_exc, P_4, P_2, P_tot, P_inv);
            modified_pop.row(2*j) = par_1;
            modified_pop.row(2*j+1) = par_2;
        }
        //substitution with the new population
        //application of elitism after a sufficient number of cicles
        if (i > N_cicle/2) {
            best_index = cost_vec.index_min();
            best_chrom = pop.row(best_index);
        } 
        pop = modified_pop;
        if (i > N_cicle/2) pop.row(0) = best_chrom;
    }

    //evaluation of the costs of the final paths obtained
    double L;
    for (int i=0; i<N_pop; ++i) {
        current_row = pop.row(i);
        L = cost(cities, current_row);
        best_vec_fin(i) = L;
    }
    best_index = best_vec_fin.index_min();
    best_chrom = pop.row(best_index);
    best_chrom.insert_cols(0, 1);
    vec best_path_x(N_cities+1, arma::fill::zeros);
    vec best_path_y(N_cities+1, arma::fill::zeros);
    int k=0;
    double x;
    double y;
    

    for (int i=0; i<N_cities; ++i) {
        k = best_chrom[i];
        x = cities(0, k);
        y = cities(1, k);
        best_path_x[i] = x;
        best_path_y[i] = y;
    }
    x = cities(0, 0);
    y = cities(1, 0);
    best_path_x[N_cities] = x;
    best_path_y[N_cities] = y;

    ofstream Write_out;
    Write_out.open("Trajectory_testsss.out");
    if (Write_out.is_open()){
        Write_out<<"x"<<"          "<<"y"<<endl;
        for (int i = 0; i < N_cities+1; ++i) {
            Write_out<<best_path_x[i]<<"          "<<best_path_y[i]<<endl;
        }
    }
    Write_out.close();
    Write_out.open("Best_cost_testsss.out");
    if (Write_out.is_open()){
        Write_out<<"ciclo"<<"          "<<"L best"<<endl;
        for (int i = 0; i < N_cicle; ++i) {
            Write_out<<i+1<<"          "<<best_cost[i]<<endl;
        }
    } 
    Write_out.close(); 
    Write_out.open("Best_half_testsss.out");
    if (Write_out.is_open()){
        Write_out<<"ciclo"<<"          "<<"<L_best>"<<endl;
        for (int i = 0; i < N_cicle; ++i) {
            Write_out<<i+1<<"          "<<best_half[i]<<endl;
        }
    }  
    Write_out.close();

    return 0;
}