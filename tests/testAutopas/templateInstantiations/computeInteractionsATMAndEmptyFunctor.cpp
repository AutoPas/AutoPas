/**
 * @file computeInteractionsATMAndEmptyFunctor.cpp
 *
 * Contains explicit template instantiations for AutoPas::computeInteractions() with ATMFunctorGlobals and
 * EmptyPairwiseFunctor.
 */

#include "autopas/AutoPasImpl.h"
#include "testingHelpers/EmptyPairwiseFunctor.h"
#include "testingHelpers/commonTypedefs.h"

//! @cond Doxygen_Suppress
template bool autopas::AutoPas<Molecule>::computeInteractions(ATMFunctorGlobals *);
template bool autopas::AutoPas<Molecule>::computeInteractions(EmptyPairwiseFunctor<Molecule> *);
//! @endcond
