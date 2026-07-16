/* 
 * \author S. Gliske, July 2012
 *
 * For description, see header.
 *
 */

#include "Pi0Merger.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmc2ParticleCandidate.h"
#include <assert.h>

#include <TClonesArray.h>

#include <cmath>
#include <list>
#include <set>
#include <iostream>
using std::cout;
using std::endl;

Bool_t pi0sort( EEmc2ParticleCandidate_t* pi0a, EEmc2ParticleCandidate_t* pi0b ){
   return ( pi0a && pi0b ? pi0a->E < pi0b->E : !(!pi0b) );
};


// input is TClonesArray, output is pi0list
void Pi0Merger::operator() ( const TClonesArray* photonArr, const TClonesArray* pi0Arr, std::list< EEmc2ParticleCandidate_t >& pi0out ) const {

   pi0out.clear();

   // prepare
   std::set< Int_t > hitIndexSet;
   std::set< Int_t >::iterator hitIndexSetIter;
   std::list< EEmc2ParticleCandidate_t* > pi0in, pi0toMerge;
   std::list< EEmc2ParticleCandidate_t* >::iterator pi0iter;

   // copy to list
   EEmc2ParticleCandidate_t *pair = 0;
   TIter pairIter1( pi0Arr );
   while( (pair = (EEmc2ParticleCandidate_t*)pairIter1.Next() ) )
      pi0in.push_back( pair );

   // sort
   pi0in.sort( pi0sort );

   // loop over input
   while( !pi0in.empty() ){
      // get the highest energy pi0 candidate and remove it from the input pool
      pair = pi0in.back();
      pi0in.pop_back();

      // add the highest energy pi0 candidate to the pool of pi0s
      // needed to be merged
      pi0toMerge.clear();
      pi0toMerge.push_back( pair );

      // to count number to merge (faster than pi0toMerge.size())
      Int_t nToMerge = 1;

      // find all that are close
      for( pi0iter = pi0in.begin(); pi0iter != pi0in.end(); ++pi0iter ){
         if( pair->momentum.DeltaR( (*pi0iter)->momentum ) < mThres ){
            pi0toMerge.push_back( *pi0iter );
            pi0iter = pi0in.erase( pi0iter );  // pi0iter set to element after the one erased
            --pi0iter; // but we wanted the element before the one erased
            ++nToMerge;
         };
      };

      // if need to merge, reset the value of the first pi0 to hold
      // the new merged pi0 candidate
      if( nToMerge > 1 ){
         // clear the position, momentum, and energy
         pair->position.SetXYZ(0,0,0);
         pair->momentum.SetXYZ(0,0,0);
         pair->E = 0;

         // gather all the photons
         while( !pi0toMerge.empty() ){
            hitIndexSet.insert( pi0toMerge.back()->hitIdx1 );
            hitIndexSet.insert( pi0toMerge.back()->hitIdx2 );
            pi0toMerge.pop_back();
         };

         // now interate over all the hits/photons
         for( hitIndexSetIter = hitIndexSet.begin(); hitIndexSetIter != hitIndexSet.end(); ++hitIndexSetIter ){
            Int_t idx = *hitIndexSetIter;

            // add various quantities
            EEmcParticleCandidate_t* photon = static_cast< EEmcParticleCandidate_t* >( (*photonArr)[ idx ] );
            pair->momentum += photon->momentum;
            pair->position += photon->position * photon->E;
            pair->E += photon->E;
         };

         // reset some quantites
         pair->position.SetX( pair->position.X() / pair->E );
         pair->position.SetY( pair->position.Y() / pair->E );
         pair->position.SetZ( pair->position.Z() / pair->E );
         pair->PT = pair->momentum.Perp();
         Float_t M = ( pair->E * pair->E - pair->momentum.Mag2() );
         pair->M = ( M < 0 ? -sqrt(-M) : sqrt(M) );

      };

      // add the pi0 candidate to the output list
      pi0out.push_back( EEmc2ParticleCandidate_t( *pair ) );
   };
};


/*
 * $Id: Pi0Merger.cxx,v 1.4 2012/11/26 20:21:36 sgliske Exp $
 * $Log: Pi0Merger.cxx,v $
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
