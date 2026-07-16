/* 
 * \author S. Gliske, July 2012
 *
 * For description, see header.
 *
 */

#include "Pi0Copier.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmc2ParticleCandidate.h"
#include <assert.h>

#include <TClonesArray.h>

#include <cmath>
#include <list>
#include <set>
#include <iostream>
using std::cout;
using std::endl;

Bool_t pi0sort(EEmc2ParticleCandidate_t& pi0a, EEmc2ParticleCandidate_t& pi0b) {
    // I am able to do this because the old code used pointers for this.
    // I believe that the complex stuff with the ternary operator was 
    // there to ensure that there would be no null pointers.
    // However, with the lack of pointers, I can simply compare the objects,
    // because there is no way that they will be null.
    return pi0a.E < pi0b.E;
}


void Pi0Copier::operator() ( const TClonesArray* photonArr, const TClonesArray* pi0Arr, std::list<EEmc2ParticleCandidate_t>& pi0out ) const {

   // clear the pi0out list to write to output with no issues
   pi0out.clear();

   // define pointer to the particle candidate properly
   EEmc2ParticleCandidate_t* pair = 0;

   // push each pair to the pi0out vector
   TIter pairIter1(pi0Arr);
   while ((pair = (EEmc2ParticleCandidate_t*)pairIter1.Next())) {
      pi0out.push_back(*pair);
   }

   // sort the pi0s such that the highest energy candidate is in the first index.
   // it is not entirely needed for this purpose, but the keepHighestpT likely needs it??
   // its interesting to note that not sorting == the same exact positions in Scan()
   pi0out.sort(pi0sort);
}


/*
 * $Id: Pi0Copier.cxx,v 1.4 2012/11/26 20:21:36 sgliske Exp $
 * $Log: Pi0Copier.cxx,v $
 * Revision 1.4  2012/11/26 20:21:36  sgliske
 * fine tuning directory structure
 *
 * Revision 1.3  2012/07/17 20:01:34  sgliske
 * updates
 *
 * Revision 1.2  2012/07/14 18:50:58  sgliske
 * updates
 *
 * Revision 1.1  2012/07/13 21:21:41  sgliske
 * many updates and new things
 *
 * 
 */
