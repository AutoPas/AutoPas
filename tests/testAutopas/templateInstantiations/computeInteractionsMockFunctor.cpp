/**
 * @file computeInteractionsMockFunctor.cpp
 *
 * Contains explicit template instantiations for AutoPas::computeInteractions() with MockPairwiseFunctor.
 */

#include "autopas/AutoPasImpl.h"
#include "testingHelpers/NonConstructibleParticle.h"
#include "testingHelpers/commonTypedefs.h"

//! @cond Doxygen_Suppress
template bool autopas::AutoPas<Molecule>::computeInteractions(MockPairwiseFunctor<Molecule> *);
template bool autopas::AutoPas<NonConstructibleParticle>::computeInteractions(
    MockPairwiseFunctor<NonConstructibleParticle> *);
//! @endcond
