/* 
 * \author S. Gliske, Sept 2012
 *
 * Parent class for selectors wanting to make a cut on a "mockup" of the L2 algorithm.
 *
 */

#ifndef _L2MockUp_H_
#define _L2MockUp_H_

#include <Rtypes.h>
#include <TTree.h>
#include <TBranch.h>
#include <TArrayF.h>

class L2MockUp  {
 public :
   L2MockUp();
   virtual ~L2MockUp();

   void setHTTPthres( Double_t ht, Double_t tp );

 protected:
   void initL2MockUp( TTree* treePart1 );
   Bool_t eventPassesL2MockUp( Long64_t entry );

   TArrayF *mET0ht, *mET0tp;

 private:
   // for reading from the trees
   TBranch *mET0htBranch, *mET0tpBranch;

   // cut values
   Double_t mHTthres, mTPthres;

   ClassDef( L2MockUp, 0 )
};

// inline functions

inline void L2MockUp::setHTTPthres( Double_t ht, Double_t tp ){ mHTthres = ht; mTPthres = tp; };

#endif
