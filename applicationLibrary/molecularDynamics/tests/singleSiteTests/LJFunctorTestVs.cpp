/**
 * @file LJFunctorTestVs.cpp
 * @author F. Gratl
 * @date 20.03.20
 */

#include "LJFunctorTestVs.h"

TYPED_TEST_SUITE_P(LJFunctorTestVs);

TYPED_TEST_P(LJFunctorTestVs, testSetPropertiesVSPPLSoA) {
  using FunPPL = typename std::tuple_element_t<0, TypeParam>;
  using FunNoPPL = typename std::tuple_element_t<1, TypeParam>;

  FunNoPPL funNoPPL(this->cutoff);
  funNoPPL.setParticleProperties(24 * this->epsilon, this->sigma);
  funNoPPL.setVecPattern(autopas::VectorizationPatternOption::p1xVec);

  ParticlePropertiesLibrary<double, size_t> particlePropertiesLibrary(this->cutoff);
  particlePropertiesLibrary.addSiteType(0, 1);
  particlePropertiesLibrary.addLJParametersToSite(0, this->epsilon, this->sigma);
  particlePropertiesLibrary.calculateMixingCoefficients();
  FunPPL funPPL(this->cutoff, std::ref(particlePropertiesLibrary));
  funPPL.setVecPattern(autopas::VectorizationPatternOption::p1xVec);

  size_t numParticlesPerCell = 9;

  Molecule defaultParticle;
  FMCell cell1NoPPL;
  FMCell cell2NoPPL;
  autopas::generators::UniformGenerator::fillWithParticles(cell1NoPPL, defaultParticle, {0, 0, 0}, {5, 5, 5},
                                                           numParticlesPerCell, 42);
  autopas::generators::UniformGenerator::fillWithParticles(cell2NoPPL, defaultParticle, {0, 0, 0}, {5, 5, 5},
                                                           numParticlesPerCell, 43);

  funNoPPL.initTraversal();
  funPPL.initTraversal();

  funNoPPL.SoALoader(cell1NoPPL, cell1NoPPL._particleSoABuffer, 0, /*skipSoAResize*/ false);
  funNoPPL.SoALoader(cell2NoPPL, cell2NoPPL._particleSoABuffer, 0, /*skipSoAResize*/ false);

  FMCell cell1PPL(cell1NoPPL);
  FMCell cell2PPL(cell2NoPPL);
  funPPL.SoALoader(cell1PPL, cell1PPL._particleSoABuffer, 0, /*skipSoAResize*/ false);
  funPPL.SoALoader(cell2PPL, cell2PPL._particleSoABuffer, 0, /*skipSoAResize*/ false);

  constexpr bool newton3 = true;
  funNoPPL.SoAFunctorPair(cell1NoPPL._particleSoABuffer, cell2NoPPL._particleSoABuffer, newton3);
  funPPL.SoAFunctorPair(cell1PPL._particleSoABuffer, cell2PPL._particleSoABuffer, newton3);

  funPPL.SoAExtractor(cell1PPL, cell1PPL._particleSoABuffer, 0);
  funPPL.SoAExtractor(cell2PPL, cell2PPL._particleSoABuffer, 0);
  funNoPPL.SoAExtractor(cell1NoPPL, cell1NoPPL._particleSoABuffer, 0);
  funNoPPL.SoAExtractor(cell2NoPPL, cell2NoPPL._particleSoABuffer, 0);

  funNoPPL.endTraversal(newton3);
  funPPL.endTraversal(newton3);

  for (size_t i = 0; i < numParticlesPerCell; ++i) {
    for (size_t j = 0; j < 3; ++j) {
      const double tol1 = std::max(1e-12, std::abs(cell1NoPPL[i].getF()[j]) * 1e-12);
      const double tol2 = std::max(1e-12, std::abs(cell2NoPPL[i].getF()[j]) * 1e-12);
      EXPECT_NEAR(cell1NoPPL[i].getF()[j], cell1PPL[i].getF()[j], tol1);
      EXPECT_NEAR(cell2NoPPL[i].getF()[j], cell2PPL[i].getF()[j], tol2);
    }
  }
  EXPECT_NEAR(funNoPPL.getPotentialEnergy(), funPPL.getPotentialEnergy(),
              std::max(1e-12, std::abs(funNoPPL.getPotentialEnergy()) * 1e-12));
  EXPECT_NEAR(funNoPPL.getVirial(), funPPL.getVirial(), std::max(1e-12, std::abs(funNoPPL.getVirial()) * 1e-12));
}

TYPED_TEST_P(LJFunctorTestVs, testSetPropertiesVSPPLAoS) {
  using FunPPL = typename std::tuple_element_t<0, TypeParam>;
  using FunNoPPL = typename std::tuple_element_t<1, TypeParam>;

  FunNoPPL funNoPPL(this->cutoff);
  funNoPPL.setParticleProperties(24 * this->epsilon, this->sigma);
  funNoPPL.setVecPattern(autopas::VectorizationPatternOption::p1xVec);

  ParticlePropertiesLibrary<double, size_t> particlePropertiesLibrary(this->cutoff);
  particlePropertiesLibrary.addSiteType(0, 1);
  particlePropertiesLibrary.addLJParametersToSite(0, this->epsilon, this->sigma);
  particlePropertiesLibrary.calculateMixingCoefficients();
  FunPPL funPPL(this->cutoff, std::ref(particlePropertiesLibrary));
  funPPL.setVecPattern(autopas::VectorizationPatternOption::p1xVec);

  std::vector<Molecule> moleculesNoPPL = {Molecule({0, 0, 0}, {0, 0, 0}, 0, 0), Molecule({0, 0, 1}, {0, 0, 0}, 1, 0)};
  std::vector<Molecule> moleculesPPL(moleculesNoPPL);

  constexpr bool newton3 = false;
  funPPL.initTraversal();
  funNoPPL.initTraversal();
  if (auto msg = this->shouldSkipIfNotImplemented([&]() {
        funPPL.AoSFunctor(moleculesPPL[0], moleculesPPL[1], newton3);
        funNoPPL.AoSFunctor(moleculesNoPPL[0], moleculesNoPPL[1], newton3);
      });
      msg != "") {
    GTEST_SKIP() << msg;
  }
  funPPL.endTraversal(newton3);
  funNoPPL.endTraversal(newton3);

  // sanity check
  ASSERT_GT(moleculesPPL.size(), 0);
  // Molecules should be exactly the same
  EXPECT_THAT(moleculesNoPPL, ::testing::Pointwise(ParticleEq(), moleculesPPL));
  EXPECT_NEAR(funNoPPL.getPotentialEnergy(), funPPL.getPotentialEnergy(),
              std::max(1e-12, std::abs(funNoPPL.getPotentialEnergy()) * 1e-12));
  EXPECT_NEAR(funNoPPL.getVirial(), funPPL.getVirial(), std::max(1e-12, std::abs(funNoPPL.getVirial()) * 1e-12));
}

REGISTER_TYPED_TEST_SUITE_P(LJFunctorTestVs, testSetPropertiesVSPPLSoA, testSetPropertiesVSPPLAoS);

/**
 * Compare:
 * - Mixing vs not mixing (-> using ppl vs not using ppl when only one type of particle exists)
 * - AVX / HWY / SVE vs scalar
 * - combinations of the above
 */
using MyTypes = ::testing::Types<
    // LJFunctor<mixing> VS LJFunctor<not mixing>
    std::tuple<LJFunShiftMixGlob, LJFunShiftNoMixGlob>,
    // LJFunctorHWY<mixing> VS LJFunctorHWY<not mixing>
    std::tuple<LJFunHWYShiftMixGlob, LJFunHWYShiftNoMixGlob>,
    // LJFunctor<mixing> VS LJFunctorHWY<not mixing>
    std::tuple<LJFunShiftMixGlob, LJFunHWYShiftNoMixGlob>,
    // LJFunctorHWY<mixing> VS LJFunctor<not mixing>
    std::tuple<LJFunHWYShiftMixGlob, LJFunShiftNoMixGlob>
#ifdef __AVX__
    ,
    // LJFunctorAVX<mixing> VS LJFunctorAVX<not mixing>
    std::tuple<LJFunAVXShiftMixGlob, LJFunAVXShiftNoMixGlob>,
    // LJFunctor<mixing> VS LJFunctorAVX<not mixing>
    std::tuple<LJFunShiftMixGlob, LJFunAVXShiftNoMixGlob>,
    // LJFunctorAVX<mixing> VS LJFunctor<not mixing>
    std::tuple<LJFunAVXShiftMixGlob, LJFunShiftNoMixGlob>
#endif
#ifdef __ARM_FEATURE_SVE
    ,
    // LJFunctorSVE<mixing> VS LJFunctorSVE<not mixing>
    std::tuple<LJFunSVEShiftMixGlob, LJFunSVEShiftNoMixGlob>,
    // LJFunctor<mixing> VS LJFunctorSVE<not mixing>
    std::tuple<LJFunShiftMixGlob, LJFunSVEShiftNoMixGlob>,
    // LJFunctorSVE<mixing> VS LJFunctor<not mixing>
    std::tuple<LJFunSVEShiftMixGlob, LJFunShiftNoMixGlob>
#endif
    >;

INSTANTIATE_TYPED_TEST_SUITE_P(GeneratedTyped, LJFunctorTestVs, MyTypes);
