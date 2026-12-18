/**
 * @file AutoPasInstantiations.cpp
 *
 * Contains explicit template instantiations for the main AutoPas classes used across tests so they are not generated on
 * a test-by-test basis. computeInteractions() instantiations are split into separate translation units for parallel
 * compilation.
 */

#include "autopas/AutoPasImpl.h"
#include "testingHelpers/NonConstructibleParticle.h"
#include "testingHelpers/commonTypedefs.h"

//! @cond Doxygen_Suppress
template class autopas::AutoPas<Molecule>;
template class autopas::AutoPas<NonConstructibleParticle>;
//! @endcond
