/**
 * @file computeInteractionsLJFunctor.cpp
 *
 * Contains an explicit template instantiation for AutoPas::computeInteractions() with LJFunctorType<>.
 */

#include "autopas/AutoPasImpl.h"
#include "testingHelpers/commonTypedefs.h"

//! @cond Doxygen_Suppress
template bool autopas::AutoPas<Molecule>::computeInteractions(LJFunctorType<> *);
//! @endcond
