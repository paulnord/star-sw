/* 
 * \author S. Gliske, July 2012
 *
 * For pi0s candidates within a Delta R < threshold region, the
 * photons are recombined into a single pi0.  Input is a TClonesArray,
 * output is a std::list
 *
 */

#ifndef _PI0COPIER_
#define _PI0COPIER_

class EEmc2ParticleCandidate_t;
class TClonesArray;
#include <Rtypes.h>
#include <list>

class Pi0Copier {

 public:
   Pi0Copier( Float_t thres = 0.04 ) : mThres( thres ){ /* */ };

      void operator() (
                 const TClonesArray* photonArr,
                 const TClonesArray* pi0Arr,
                 std::list< EEmc2ParticleCandidate_t >& pi0list
                 ) const;

 protected:
   Float_t mThres;

};

#endif

/*
 * $Id: Pi0Copier.h,v 1.2 2012/07/17 20:01:34 sgliske Exp $
 * $Log: Pi0Copier.h,v $
 * Revision 1.2  2012/07/17 20:01:34  sgliske
 * updates
 *
 * Revision 1.1  2012/07/13 21:21:41  sgliske
 * many updates and new things
 *
 * 
 */
