/**
 * @file computeInteractionsLJFunctorGlobals.cpp
 *
 * Contains an explicit template instantiation for AutoPas::computeInteractions() with LJFunctorGlobals.
 */

#include "autopas/AutoPasImpl.h"
#include "testingHelpers/commonTypedefs.h"

//! @cond Doxygen_Suppress
template bool autopas::AutoPas<Molecule>::computeInteractions(LJFunctorGlobals *);
//! @endcond
