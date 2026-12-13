/****************************************************************
*****************************************************************
    _/    _/  _/_/_/  _/       Numerical Simulation Laboratory
   _/_/  _/ _/       _/       Physics Department
  _/  _/_/    _/    _/       Universita' degli Studi di Milano
 _/    _/       _/ _/       Prof. D.E. Galli
_/    _/  _/_/_/  _/_/_/_/ email: Davide.Galli@unimi.it
*****************************************************************
*****************************************************************/

#include <iostream>
#include "system.h"

using namespace std;

int main (int argc, char *argv[]){

  int nconf = 1;
  System SYS;
  SYS.initialize();
  SYS.initialize_properties();
  SYS.block_reset(0);

  int start_block_index = 70; //indice del blocco iniziale da cui partire a misurare 

  for(int i=0; i < SYS.get_nbl(); i++){ //loop over blocks
    for(int j=0; j < SYS.get_nsteps(); j++){ //loop over steps in a block
      SYS.step();
      // if (i >= start_block_index) {
      //   SYS.measure();
      // }
      SYS.measure();
    //   if(i == SYS.get_nbl()-1 && j == 0){
    //     SYS.write_XYZ(nconf); //Write actual configuration in XYZ format //Commented to avoid "filesystem full"! 
    //     nconf++;
    //   } 
    //   if(i == SYS.get_nbl()-1 && j == SYS.get_nsteps()/6){
    //     SYS.write_XYZ(nconf); //Write actual configuration in XYZ format //Commented to avoid "filesystem full"! 
    //     nconf++;
    //   } 
    //   if(i == SYS.get_nbl()-1 && j == SYS.get_nsteps()/4){
    //     SYS.write_XYZ(nconf); //Write actual configuration in XYZ format //Commented to avoid "filesystem full"! 
    //     nconf++;
    //   }
    //   if(i == SYS.get_nbl()-1 && j == SYS.get_nsteps()/2){
    //     SYS.write_XYZ(nconf); //Write actual configuration in XYZ format //Commented to avoid "filesystem full"! 
    //     nconf++;
    //   } 
    }
    // if (i >= start_block_index) {
    //   SYS.averages(i+1-start_block_index);
    //   SYS.block_reset(i+1-start_block_index);
    // }
    SYS.averages(i+1);
    SYS.block_reset(i+1);   
  }
  SYS.finalize();

  return 0;
}

/****************************************************************
*****************************************************************
    _/    _/  _/_/_/  _/       Numerical Simulation Laboratory
   _/_/  _/ _/       _/       Physics Department
  _/  _/_/    _/    _/       Universita' degli Studi di Milano
 _/    _/       _/ _/       Prof. D.E. Galli
_/    _/  _/_/_/  _/_/_/_/ email: Davide.Galli@unimi.it
*****************************************************************
*****************************************************************/
