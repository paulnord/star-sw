/* 
 * \author S. Gliske, July 2012
 *
 * For description, see header.
 *
 */

#include "Pi0TypeSolver.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/McParticle.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmc2ParticleCandidate.h"

#include <TClonesArray.h>
//#include <TIter.h>

#include <list>
#include <set>

void Pi0TypeSolver::solve( const TClonesArray* ancestorArr,
                           const std::list< EEmc2ParticleCandidate_t >& pi0List ){

   // preparation
   mTypeMap.clear();
   TIter mcIter( ancestorArr );
   McParticle_t* mcTrack = 0;
   std::vector< const EEmc2ParticleCandidate_t* > matchingRecPairs;
   std::map< const EEmc2ParticleCandidate_t*, pairType_t >::iterator typeMapIter;
   std::list< EEmc2ParticleCandidate_t >::const_iterator pi0ListIter;


   // iterate over the parent McTracks
   while( ( mcTrack = (McParticle_t*)mcIter.Next() ) ){

      if( mcTrack->gId == 7 || mcTrack->pId == 111 ){
         // found a pi0

         // determine how many reconstruted are near
         matchingRecPairs.clear();

         Int_t pairIdx = 0;
         for( pi0ListIter = pi0List.begin(); pi0ListIter != pi0List.end(); ++pi0ListIter, ++pairIdx )
            if( mcTrack->momentum.DeltaR( pi0ListIter->momentum ) < 0.04 )
               matchingRecPairs.push_back( &(*pi0ListIter) );

         Int_t nMatches = matchingRecPairs.size();
         mMultMap[ mcTrack ] = nMatches;

         pairType_t thisPairType = NUM_PAIR_TYPES;

         if( nMatches == 1 ){
            const EEmc2ParticleCandidate_t* pair = matchingRecPairs[0];
            Float_t deltaPT = TMath::Abs( pair->PT - mcTrack->momentum.Perp() );

            if( deltaPT < mPTthres )
               thisPairType = PI0_GOOD_PT;
            else 
               thisPairType = PI0_BAD_PT;

         } else if( nMatches > 1 ){
            thisPairType = PI0_1_TO_M;
         };

         // store the types in the map
         for( Int_t i=0; i<nMatches; ++i ){
            const EEmc2ParticleCandidate_t* pair = matchingRecPairs[i];

            typeMapIter = mTypeMap.find( pair );
            if( typeMapIter == mTypeMap.end() ){
               mTypeMap[ pair ] = thisPairType;
               mRecGenMap[ pair ] = mcTrack;
            } else if( typeMapIter->second == PI0_GOOD_PT || typeMapIter->second == PI0_BAD_PT || typeMapIter->second == PI0_1_TO_M || PI0_M_TO_A ) {
               mTypeMap[ pair ] = PI0_M_TO_A;
               mMultMap[ mcTrack ]--;            // only count the match for the first one
            };

         };
      } else if ( mcTrack->gId == 1 || mcTrack->pId == 22 ){

         // found a photon
         // determine how many reconstruted are near
         matchingRecPairs.clear();

         Int_t pairIdx = 0;
         for( pi0ListIter = pi0List.begin(); pi0ListIter != pi0List.end(); ++pi0ListIter, ++pairIdx )
            if( mcTrack->momentum.DeltaR( pi0ListIter->momentum ) < 0.04 )
               matchingRecPairs.push_back( &(*pi0ListIter) );

         Int_t nMatches = matchingRecPairs.size();

         // store the types in the map
         for( Int_t i=0; i<nMatches; ++i ){
            const EEmc2ParticleCandidate_t* pair = matchingRecPairs[i];

            mTypeMap[ pair ] = PHOTON_CONV;
            mRecGenMap[ pair ] = mcTrack;
         };
      } else if ( mcTrack->gId == 17 || mcTrack->pId == 221 ){

         // found an eta
         // determine how many reconstruted are near
         matchingRecPairs.clear();

         Int_t pairIdx = 0;
         for( pi0ListIter = pi0List.begin(); pi0ListIter != pi0List.end(); ++pi0ListIter, ++pairIdx )
            if( mcTrack->momentum.DeltaR( pi0ListIter->momentum ) < 0.04 )
               matchingRecPairs.push_back( &(*pi0ListIter) );

         Int_t nMatches = matchingRecPairs.size();

         // store the types in the map
         for( Int_t i=0; i<nMatches; ++i ){
            const EEmc2ParticleCandidate_t* pair = matchingRecPairs[i];

            mTypeMap[ pair ] = ETA;
            mRecGenMap[ pair ] = mcTrack;
         };
      };
   };

   // now fill in the rest of the pi0 candiates as "other"
   for( pi0ListIter = pi0List.begin(); pi0ListIter != pi0List.end(); ++pi0ListIter ){
      const EEmc2ParticleCandidate_t* pair = &(*pi0ListIter);

      typeMapIter = mTypeMap.find( pair );
      if( typeMapIter == mTypeMap.end() )
         mTypeMap[ pair ] = OTHER_PAIR;
   };
};

pairType_t Pi0TypeSolver::getType( const EEmc2ParticleCandidate_t* pi0 ) const {

   // find
   std::map< const EEmc2ParticleCandidate_t*, pairType_t >::const_iterator iter = mTypeMap.find( pi0 );

   // return
   return ( iter == mTypeMap.end() ? NUM_PAIR_TYPES : iter->second );
};

McParticle_t* Pi0TypeSolver::getMcParticle( const EEmc2ParticleCandidate_t* pi0 ) const {
   // find
   std::map< const EEmc2ParticleCandidate_t*, McParticle_t* >::const_iterator iter = mRecGenMap.find( pi0 );

   // return
   return ( iter == mRecGenMap.end() ? 0 : iter->second );
};

Int_t Pi0TypeSolver::getRecMultiplicityForGen( const McParticle_t* mcTrack ) const {
   // find
   std::map< const McParticle_t*, Int_t >::const_iterator iter = mMultMap.find( mcTrack );

   // return
   return ( iter == mMultMap.end() ? 0 : iter->second );
};

/*
 * $Id: Pi0TypeSolver.cxx,v 1.6 2012/11/26 20:21:36 sgliske Exp $
 * $Log: Pi0TypeSolver.cxx,v $
 * Revision 1.6  2012/11/26 20:21:36  sgliske
 * fine tuning directory structure
 *
 * Revision 1.5  2012/11/26 17:37:37  sgliske
 * general updates
 *
 * Revision 1.4  2012/08/01 21:34:22  sgliske
 * update
 *
 * Revision 1.3  2012/07/17 20:01:34  sgliske
 * updates
 *
 * Revision 1.2  2012/07/13 21:56:11  sgliske
 * cleaned up so all compiles nice
 *
 * Revision 1.1  2012/07/13 21:21:41  sgliske
 * many updates and new things
 *
 * 
 */
