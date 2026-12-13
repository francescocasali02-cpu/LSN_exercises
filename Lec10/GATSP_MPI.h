#ifndef GATSP_MPI_h
#define GATSP_MPI_h

#include <iostream>
#include <fstream>
#include <cmath>
#include <cstdlib>
#include <armadillo>
#include "random.h"

using namespace std;
using namespace arma;

class GATSP_MPI {

        public:
        GATSP_MPI (Random & rnd, const mat & cities, int N_cities, int N_pop, int N_cicle, int rank, int walk_index, bool cartesian)
                :
                rnd_m(rnd),
                cities_m(cities),
                N_cities_m(N_cities),
                N_pop_m(N_pop),
                N_cicle_m(N_cicle),
                rank_m(rank),
                walk_index_m(walk_index),
                cartesian_m(cartesian),
                pop_m(N_pop, N_cities - 1, arma::fill::zeros),
                best_cost_m(N_cicle, arma::fill::zeros),
                best_half_m(N_cicle, arma::fill::zeros)
        {
              GA_Init(); 
        };
        ~GATSP_MPI () {};


        //executes a single GA step
        void GA_MPI_Step(bool elitism) {
                //mutations and cross-over probabilities
                double P_exc = 0.10;
                double P_4 = 0.04;
                double P_2 = 0.02;
                double P_tot = 0.009;
                double P_inv = 0.1;
                double P_cross = 0.85;
                imat modified_pop(N_pop_m, N_cities_m-1, arma::fill::zeros);  //population to be modified
                int best_1, best_2;  //index of parent 1 and 2
                irowvec best_vec;  //vector of the parents
                irowvec best_chrom(N_cities_m-1);  //vector for storing the best chromosome and apply elitism
                vec best_vec_fin(N_pop_m);  //vector for storing the best chromosome at the end of the run
                best_vec_fin.zeros();

                irowvec par_1(N_cities_m-1);  //parent 1
                irowvec par_2(N_cities_m-1);  //parent 2
                vec cost_vec(N_pop_m);  //vector for storing the costs of the population
                irowvec individual;  
                vec sorted_cost_vec(N_pop_m); 
                int best_index;
                double r;

                //evaluation of the costs
                for (int k=0; k<N_pop_m; ++k) {
                        individual = pop_m.row(k);
                        cost_vec(k) = cost(cities_m, individual);
                }
                sorted_cost_vec = arma::sort(cost_vec);
                best_cost_m(step_count_m) = sorted_cost_vec[0];
                best_half_m(step_count_m) = arma::accu(sorted_cost_vec.head(N_pop_m/2))/(N_pop_m/2);
                //generation of N_pop sons using selection and mutations
                for (int j=0; j<N_pop_m/2; ++j) {
                        best_vec = selection(rnd_m, N_pop_m, cost_vec);
                        best_1 = best_vec(0);
                        par_1 = pop_m.row(best_1);
                        best_2 = best_vec(1);
                        par_2 = pop_m.row(best_2);
                        r = rnd_m.Rannyu();
                        //crossover
                        if (r < P_cross) crossover(rnd_m, N_cities_m, par_1, par_2);
                        //mutation of the sons (or the parents if cross-over didn't happen)
                        mutate(rnd_m, par_1, N_cities_m, P_exc, P_4, P_2, P_tot, P_inv);     
                        mutate(rnd_m, par_2, N_cities_m, P_exc, P_4, P_2, P_tot, P_inv);
                        modified_pop.row(2*j) = par_1;
                        modified_pop.row(2*j+1) = par_2;
                }
                //substitution with the new population
                //application of elitism after a sufficient number of cicles
                if (elitism == true) {
                        if (step_count_m > N_cicle_m/2) {
                                best_index = cost_vec.index_min();
                                best_chrom = pop_m.row(best_index);
                        } 
                }
                pop_m = modified_pop;
                if (elitism == true) {
                        if (step_count_m > N_cicle_m/2) pop_m.row(0) = best_chrom;
                }

                //updating of the step count
                step_count_m += 1;
        }

        //method that print on files:
        //-Trajectory of the best path
        //-L_best for every step
        //-<L> average on the best half of the population for every step
        void GA_MPI_Print_results () {
                //evaluation of the cost of the final paths 
                double L;
                irowvec current_row;
                vec best_vec_fin(N_pop_m);  //vector for the best
                best_vec_fin.zeros();
                for (int i=0; i<N_pop_m; ++i) {
                        current_row = pop_m.row(i);
                        L = cost(cities_m, current_row);
                        best_vec_fin(i) = L;
                }
                int best_index = best_vec_fin.index_min();
                irowvec best_chrom = pop_m.row(best_index);
                best_chrom.insert_cols(0, 1);
                //trajectory of the best
                vec best_path_x(N_cities_m+1, arma::fill::zeros);
                vec best_path_y(N_cities_m+1, arma::fill::zeros);
                int k=0;
                double x;
                double y;
                for (int i=0; i<N_cities_m; ++i) {
                        k = best_chrom[i];
                        x = cities_m(0, k);
                        y = cities_m(1, k);
                        best_path_x[i] = x;
                        best_path_y[i] = y;
                }
                x = cities_m(0, 0);
                y = cities_m(1, 0);
                best_path_x[N_cities_m] = x;
                best_path_y[N_cities_m] = y;
                ofstream Write_out;
                Write_out.open("Trajectory_" + to_string(rank_m) + "_" + to_string(walk_index_m) + ".out");
                if (Write_out.is_open()){
                        Write_out<<"x"<<"          "<<"y"<<endl;
                        for (int i = 0; i < N_cities_m+1; ++i) {
                        Write_out<<best_path_x[i]<<"          "<<best_path_y[i]<<endl;
                        }
                }
                Write_out.close();
                Write_out.open("Best_cost_" + to_string(rank_m) + "_" + to_string(walk_index_m) + ".out");
                if (Write_out.is_open()){
                        Write_out<<"ciclo"<<"          "<<"L best"<<endl;
                        for (int i = 0; i < N_cicle_m; ++i) {
                        Write_out<<i+1<<"          "<<best_cost_m[i]<<endl;
                        }
                } 
                Write_out.close(); 
                Write_out.open("Best_half_" + to_string(rank_m) + "_" + to_string(walk_index_m) + ".out");
                if (Write_out.is_open()){
                        Write_out<<"ciclo"<<"          "<<"<L_best>"<<endl;
                        for (int i = 0; i < N_cicle_m; ++i) {
                        Write_out<<i+1<<"          "<<best_half_m[i]<<endl;
                        }
                }  
                Write_out.close();
        }

        //reset of the run
        void GA_MPI_Reset() {
                GA_Init(); 
        }

        //method that returns the best "chromosome"
        irowvec GA_MPI_Best_chrom() {
                double L;
                irowvec current_row;
                vec best_vec(N_pop_m); 
                best_vec.zeros();
                for (int i=0; i<N_pop_m; ++i) {
                        current_row = pop_m.row(i);
                        L = cost(cities_m, current_row);
                        best_vec(i) = L;
                }
                int best_index = best_vec.index_min();
                irowvec best_chrom = pop_m.row(best_index);
                return best_chrom;
        }

        //method that returns the index of the best "chromosome" 
        int GA_MPI_Best_index() {
                double L;
                irowvec current_row;
                vec best_vec(N_pop_m);  
                best_vec.zeros();
                for (int i=0; i<N_pop_m; ++i) {
                        current_row = pop_m.row(i);
                        L = cost(cities_m, current_row);
                        best_vec(i) = L;
                }
                return best_vec.index_min();
        }
        
        //method that returns the index of the worst "chromosome"
        int GA_MPI_Worst_index() {
                double L;
                irowvec current_row;
                vec best_vec(N_pop_m); 
                best_vec.zeros();
                for (int i=0; i<N_pop_m; ++i) {
                        current_row = pop_m.row(i);
                        L = cost(cities_m, current_row);
                        best_vec(i) = L;
                }
                return best_vec.index_max();
        }
        
        //method that returns the lenght of the best path
        double GA_MPI_Best_L() {
                double L;
                irowvec current_row;
                vec best_vec(N_pop_m); 
                best_vec.zeros();
                for (int i=0; i<N_pop_m; ++i) {
                        current_row = pop_m.row(i);
                        L = cost(cities_m, current_row);
                        best_vec(i) = L;
                }
                return best_vec.min(); 
        }

        //method that take an input "chromosome" and uses it to replace the worst "chromosome"
        void GA_MPI_Push_chrom(const irowvec & chrom) {
                irowvec input = chrom;
                int worst_index = GA_MPI_Worst_index();
                pop_m.row(worst_index) = input;
        }

        private:

        //method that returns the cost of a specific "chromosome"
        double cost (const mat & cities, const arma::irowvec & chrom) {
                arma::irowvec chrom_copy = chrom;
                chrom_copy.insert_cols(0, 1);    
                double L = 0;    
                if (cartesian_m == true) {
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
                else {
                        double long_1 = 0;
                        double long_2 = 0;
                        double lat_1 = 0;
                        double lat_2 = 0;
                        double l = 0;
                        for (int i=1; i<chrom_copy.size(); ++i) {
                                long_1 = cities( 0, chrom_copy(i) );
                                lat_1 = cities( 1, chrom_copy(i) );
                                long_2 = cities( 0, chrom_copy(i-1) );
                                lat_2 = cities( 1, chrom_copy(i-1) );
                                l = single_arc(long_1, long_2, lat_1, lat_2);
                                L += l;
                        }
                        long_1 = cities( 0, chrom_copy(chrom_copy.size()-1) );
                        lat_1 = cities( 1, chrom_copy(chrom_copy.size()-1) );
                        long_2 = cities( 0, 0 );
                        lat_2 = cities( 1, 0 );
                        l = single_arc(long_1, long_2, lat_1, lat_2);
                        L += l;
                        return L;
                }
        }

        //method that returns the arc length used to evaluate distances in the "capoluoghi di provincia" case
        double single_arc(double long_1, double long_2, double lat_1, double lat_2) {
                double phi_1 = long_1*M_PI/180;
                double phi_2 = long_2*M_PI/180;
                double theta_1 = (90-lat_1)*M_PI/180;
                double theta_2 = (90-lat_2)*M_PI/180;
                double arg = sin(theta_1)*cos(phi_1)*sin(theta_2)*cos(phi_2)+sin(theta_1)*sin(phi_1)*sin(theta_2)*sin(phi_2)+cos(theta_1)*cos(theta_2);
                return acos(arg);
        }

        //method that generates an initial random population of chromosomes
        void GA_Init () {
                //reset del conteggio degli step
                step_count_m = 0;  
                //costruzione di una popolazione iniziale
                for (int i=0; i<N_pop_m; ++i) {
                        pop_m.row(i) = arma::regspace<irowvec>(1, N_cities_m - 1);
                }
                irowvec current_row;
                for (int i=0; i<N_pop_m; ++i) {
                        current_row = pop_m.row(i);
                        permutation(rnd_m, current_row, N_cities_m-1, 0);
                        pop_m.row(i) = current_row;
                }
                best_cost_m.zeros();
                best_half_m.zeros();
        }

        //permutation operator:
        //permutes the m consecutive elements at the right or left of the input index (the index is counted in m)
        //m > 0 --> permutation on the right; m < 0 --> permutation on the left
        void permutation (Random & rnd, irowvec & chrom, int m, int index) {
                if (abs(m) <= 1) {
                        cerr <<"Numero di elementi da permutare deve essere maggiore di 1"<<endl;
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
                                int pos_k = index + k;  //absolute position of k
                                int pos_j = index + j;  //absolute position of j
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
                        //left or right permutation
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
                        //left or right permutation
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
                        //left or right permutation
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

        Random & rnd_m;
        mat cities_m;
        int N_cities_m, N_pop_m, N_cicle_m;
        int rank_m;
        int walk_index_m;
        bool cartesian_m;
        imat pop_m;
        vec best_cost_m, best_half_m;
        int step_count_m;

};

#endif