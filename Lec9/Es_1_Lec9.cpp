#include <iostream>
#include <fstream>
#include <cmath>
#include <cstdlib>
#include <armadillo>
#include "random.h"

using namespace std;
using namespace arma;

double cost (const vec & cities, const arma::irowvec & chrom) {
    arma::irowvec chrom_copy = chrom;
    chrom_copy.insert_cols(0, 1);
    double L = 0;
    double x_1 = 0;
    double y_1 = 0;
    double x_2 = 0;
    double y_2 = 0;
    for (int i=1; i<chrom_copy.size(); ++i) {
        x_1 = cos( cities( chrom_copy(i) ) );
        y_1 = sin( cities( chrom_copy(i) ) );
        x_2 = cos( cities( chrom_copy(i-1) ) );
        y_2 = sin( cities( chrom_copy(i-1) ) );
        L += sqrt( pow(x_1-x_2, 2) + pow(y_1-y_2, 2) );
    }
    x_1 = cos( cities( chrom_copy(chrom_copy.size()-1) ) );
    y_1 = sin( cities( chrom_copy(chrom_copy.size()-1) ) );
    x_2 = cos( cities( 0 ) );
    y_2 = sin( cities( 0 ) );
    L += sqrt( pow(x_1-x_2, 2) + pow(y_1-y_2, 2) );
    return L;
}

bool constraints_check (const irowvec & chrom) {
    irowvec u = arma::unique(chrom);
    if (u.size() < chrom.size()) return false;
    else return true;
}

//operatore di selezione
//seleziona due genitori della popolazione in base alla funzione costo
irowvec selection (Random & rnd, int N_pop, const vec & cities, const imat & pop) {
    irowvec parents(2); //vettore dei genitori
    int par_1 = 0;
    int par_2 = 1;
    double k = 3;  //esponente dato al costo
    vec cost_vec(N_pop);
    irowvec individual;
    //calcolo dei costi degli individui della popolazione
    for (int i=0; i<N_pop; ++i) {
        individual = pop.row(i);
        cost_vec(i) = cost(cities, individual);
    }

    individual.reset();
    //tramutazione dei costi in probabilità di selezione
    double norm = 1 / arma::accu(1/pow(cost_vec, k) );
    cost_vec = norm / pow(cost_vec, k);
    double r = rnd.Rannyu();
    //creazione vettore di probabilità cumulativo
    vec sample_space(N_pop+1);
    sample_space.zeros();
    for (int i=1; i<N_pop+1; ++i) {
        sample_space(i) = sample_space(i-1) + cost_vec(i-1);
    }
    //selezione del genitore 1
    for (int i=1; i<N_pop+1; ++i) {
        if (r >= sample_space(i-1) and r < sample_space(i)) {
            par_1 = i-1;
            break;
        }
    }
    //selezione del genitore 2 (imposto diverso dal genitore 1)
    cost_vec.shed_row(par_1);
    norm = arma::accu(cost_vec);
    //rinormalizzazione delle nuove probabiltà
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

//operatore di crossover
void crossover (Random & rnd, int N_pop, int N_cities, imat & pop, int par_1, int par_2) {
    int cross_index = int (rnd.Rannyu(0, N_cities-2));
    irowvec copy_1 = pop.row(par_1);  //genitore 1
    irowvec copy_2 = pop.row(par_2);  //genitore 2
    irowvec son_1 = copy_1;  //figlio 1
    irowvec son_2 = copy_2;  //figlio 2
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
    //sostituzione dei genitori con i figli
    pop.row(par_1) = son_1;
    pop.row(par_2) = son_2;
    return;
}

//permuta gli m elementi contigui a destra o a sinistra dell'indice dato in input (indice compreso)
//m > 0 --> permuta a destra; m < 0 --> permuta a sinistra
void permutation (Random & rnd, irowvec & chrom, int m, int index) {
    if (abs(m) > chrom.size()) {
        cerr <<"Numero di elementi da permutare maggiore del numero totale di elementi"<<endl;
        exit(1);
    }
    else if ( abs(m) <= 1 ) {
        cerr <<"Numero di elementi da permutare deve essere >= 2"<<endl;
        exit(1);
    }
    else if (abs(m) == chrom.size()) {
        int random_pos;
        for (int i=chrom.size()-1; i>=0; --i) {
            random_pos = int( rnd.Rannyu(0, i+1) );
            swap(chrom(i), chrom(random_pos));
        }
    }
    else {
        int random_pos;
        if (m > 0) {
            for (int i=index+m-1; i>=index; --i) {
                if (i < chrom.size()) {
                    random_pos = int( rnd.Rannyu(0, m) );
                    if (index + random_pos > chrom.size()-1) random_pos = index + random_pos - chrom.size();
                    else random_pos = index + random_pos;
                    swap (chrom(i), chrom(random_pos));
                }
                else {
                    random_pos = int( rnd.Rannyu(0, m) );
                    if (index + random_pos > chrom.size()-1) random_pos = index + random_pos - chrom.size();
                    else random_pos = index + random_pos;
                    swap (chrom(i-chrom.size()), chrom(random_pos));
                }
            }
        }
        if (m < 0) {
            for (int i=index; i >= index+m+1; --i) {
                if (i >= 0) {
                    random_pos = int( rnd.Rannyu(0, abs(m)) );
                    if (index - random_pos < 0) random_pos = index - random_pos + chrom.size();
                    else random_pos = index - random_pos;
                    swap (chrom(i), chrom(random_pos));
                }
                else {
                    random_pos = int( rnd.Rannyu(0, abs(m)) );
                    if (index - random_pos < 0) random_pos = index - random_pos + chrom.size();
                    else random_pos = index - random_pos;
                    swap (chrom(i+chrom.size()), chrom(random_pos));
                }
            }
        }
    }
} 

void inversion(Random & rnd, irowvec & chrom) {
    int n = chrom.n_elem;
    int i = int(rnd.Rannyu(0, n));
    int j = int(rnd.Rannyu(0, n));
    if (i == j) return;
    if (i > j) std::swap(i, j);
    std::reverse(chrom.begin() + i, chrom.begin() + j + 1);
}



int main (int argc, char * argv[]) {

    //preparazione del generatore di numeri casuali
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
    //fine preparazione

    for(int i=0; i<12; ++i) {
        double prep = rnd.Rannyu();
    }

    int N_cities = 15;
    int N_pop = 100;
    vec cities(N_cities);
    //generazione delle posizioni delle città su una circonferenza unitaria
    for (int i=0; i<N_cities; ++i) {
        cities(i) = rnd.Rannyu(0, 2*M_PI);
    }

    //Probabilità di mutazione e crossover
    double P_m_exchange = 0.60;
    double P_m_6 = 0.5;
    double P_m_4 = 0.09;
    double P_m_8 = 0.03;
    double P_m_10 = 0.1;
    double P_m_14 = 0.1;
    double P_m_tot = 0.01;
    double P_inversion = 0.3;
    double P_cross = 0.85;


    vec cross_ind_vec;

    //generazione della popolazione iniziale 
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

    cout<<"Popolazione iniziale"<<endl;
    //pop.print();
    cout<<"/////////////////////"<<endl;

    // irowvec v_1;
    // for (int i=0; i<N_pop; ++i) {
    //     v_1 = pop.row(i);
    //     inversion(rnd, v_1);
    //     pop.row(i) = v_1;
    // }
    
    // cout<<"Popolazione finale"<<endl;
    // pop.print();
    // cout<<"/////////////////////"<<endl;


    // irowvec pars = selection(rnd, N_pop, cities, pop);
    // int par_1 = pars(0);
    // int par_2 = pars(1);
    // double prep = rnd.Rannyu();
    // cout<<"genitore 1:  "<<par_1<<"     genitore 2:  "<<par_2<<endl;
    // crossover(rnd, N_pop, N_cities, pop, par_1, par_2);
    // cout<<"Popolazione finale"<<endl;
    // pop.print();
    // cout<<"/////////////////////"<<endl;

    // for (int i=0; i<1000; ++i) {
    //     pars = selection(rnd, N_pop, cities, pop);
    //     par_1 = pars(0);
    //     par_2 = pars(1);
    //     crossover(rnd, N_pop, N_cities, pop, par_1, par_2);
    // }

    // double index_mean = 0;
    // double N = cross_ind_vec.n_elem;
    // for(int i=0; i<N; ++i) {
    //     index_mean += cross_ind_vec(i)/N;
    // }
    // cout<<index_mean<<endl;
    
    double L;
    vec best_vec_in(N_pop);
    for (int i=0; i<N_pop; ++i) {
        current_row = pop.row(i);
        L = cost(cities, current_row);
        best_vec_in(i) = L;
    }

    double r_m;
    double r_m_4;
    double r_m_6;
    double r_m_8;
    double r_m_14;
    double r_m_tot;
    double r_inversion;
    int index;
    double sign;
    imat modified_pop = pop;
    int best;
    irowvec best_vec;
    vec cost_best(N_pop);
    irowvec best_chrom(N_cities-1);
    vec best_vec_fin(N_pop);
    best_vec_fin.zeros();
 

    for (int i=0; i<1000; ++i) {
        for (int j=0; j<N_pop; ++j) {
            current_row = pop.row(j);
            cost_best(j) = cost(cities, current_row);
        }
        int best_ind = cost_best.index_min();
        best_chrom = pop.row(best_ind);
        for (int k=0; k<N_pop; ++k) {
            r_m = rnd.Rannyu();
            r_m_4 = rnd.Rannyu();
            r_m_8 = rnd.Rannyu();
            r_m_14 = rnd.Rannyu();
            r_m_tot = rnd.Rannyu();
            r_inversion = rnd.Rannyu();
            if (r_m < P_m_exchange) {
                index = rnd.Rannyu(0, N_cities-2);
                sign = rnd.Rannyu();
                if (sign > 0.5) {
                    current_row = pop.row(k);
                    permutation(rnd, current_row, 2, index);
                    pop.row(k) = current_row;
                }
                else {
                    current_row = pop.row(k);
                    permutation(rnd, current_row, -2, index);
                    pop.row(k) = current_row;
                }
            }
            if (r_m_4 < P_m_4) {
                index = rnd.Rannyu(0, N_cities-2);
                sign = rnd.Rannyu();
                if (sign > 0.5) {
                    current_row = pop.row(k);
                    permutation(rnd, current_row, 4, index);
                    pop.row(k) = current_row;
                }
                else {
                    current_row = pop.row(k);
                    permutation(rnd, current_row, -4, index);
                    pop.row(k) = current_row;
                }
            }
            if (r_m_8 < P_m_8) {
                index = rnd.Rannyu(0, N_cities-2);
                sign = rnd.Rannyu();
                if (sign > 0.5) {
                    current_row = pop.row(k);
                    permutation(rnd, current_row, 8, index);
                    pop.row(k) = current_row;
                }
                else {
                    current_row = pop.row(k);
                    permutation(rnd, current_row, -8, index);
                    pop.row(k) = current_row;
                }
            }
            if (r_m_tot < P_m_tot) {
                current_row = pop.row(k);
                permutation(rnd, current_row, N_cities-1, 0);
                pop.row(k) = current_row;
            }
            if (r_inversion < P_inversion) {
                current_row = pop.row(k);
                inversion(rnd, current_row);
                pop.row(k) = current_row;
            }
        }
        
        for (int j=0; j<N_pop; ++j) {
            best_vec = selection(rnd, N_pop, cities, pop);
            best = best_vec(0);
            modified_pop.row(j) = pop.row(best); 
        }
        modified_pop.row(0) = best_chrom; 
        pop = modified_pop;
       
    }

    cout<<"Popolazione finale"<<endl;
    pop.print();
    cout<<"/////////////////////////////////"<<endl;


    for (int i=0; i<N_pop; ++i) {
        current_row = pop.row(i);
        L = cost(cities, current_row);
        best_vec_fin(i) = L;
    }

    cout<<"best iniziale: L = "<<arma::min(best_vec_in)<<endl;
    cout<<"best finale: L = "<<arma::min(best_vec_fin)<<endl;

    return 0;
}