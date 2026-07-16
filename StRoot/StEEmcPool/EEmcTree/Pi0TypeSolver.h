/* 
 * \author S. Gliske, July 2012
 *
 * Determine's a MC type for each rec. pi0 candidate
 *
 */

#ifndef _PI0TYPESOLVER_
#define _PI0TYPESOLVER_

class McParticle_t;
class EEmc2ParticleCandidate_t;
class TClonesArray;

#include <Rtypes.h>
#include <list>
#include <map>

// types
enum pairType_t {
   PI0_GOOD_PT,      // One rec. pi0 near gen. pi0, rec pT near gen pT
   PI0_BAD_PT,       // One rec. pi0 near gen. pi0, rec pT near gen pT
   PI0_1_TO_M,       // One gen. pi0 near multiple rec. pi0s
   PI0_M_TO_A,       // Multiple gen. pi0s near any number of rec. pi0
   PHOTON_CONV,      // gamma -> e+ e- conversion
   OTHER_PAIR,       // anything not covered by other types in this list
   ETA,              // eta within delta R of gamma, gamma momentum
   NUM_PAIR_TYPES
};

class Pi0TypeSolver {

 public:
   Pi0TypeSolver( Float_t rThres = 0.04, Float_t pTthres = 1 ) : mRthres( rThres ), mPTthres( pTthres ){ /* */ };

   // note: two inputs and output is available via the getType function
   void solve( const TClonesArray* ancestorArr,
               const std::list< EEmc2ParticleCandidate_t >& pi0list );

   pairType_t getType( const EEmc2ParticleCandidate_t* pi0 ) const;
   McParticle_t* getMcParticle( const EEmc2ParticleCandidate_t* pi0 ) const;
   Int_t getRecMultiplicityForGen( const McParticle_t* mcTrack ) const;

   void clear(){ mTypeMap.clear(); mRecGenMap.clear(); mMultMap.clear(); };

 protected:
   Float_t mRthres, mPTthres;

   std::map< const EEmc2ParticleCandidate_t*, pairType_t > mTypeMap;
   std::map< const EEmc2ParticleCandidate_t*, McParticle_t* > mRecGenMap;
   std::map< const McParticle_t*, Int_t > mMultMap;

};

#endif

/*
 * $Id: Pi0TypeSolver.h,v 1.5 2012/11/26 17:37:37 sgliske Exp $
 * $Log: Pi0TypeSolver.h,v $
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
