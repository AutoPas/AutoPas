/**
 * @file DEMParticlePropertiesLibraryTest.cpp
 * @author AutoPas Developers
 * @date 28.12.2026
 */

#include <gtest/gtest.h>

#include <cmath>
#include <memory>

#include "AutoPasTestBase.h"
#include "dem/demLibrary/DEMParticlePropertiesLibrary.h"

class DEMParticlePropertiesLibraryTest : public AutoPasTestBase {};

/**
 * Tests registering DEM particle site types and retrieving mass, radius, and specific heat.
 * Also verifies that non-consecutive site IDs and out-of-range parameter registration throw exceptions.
 */
TEST_F(DEMParticlePropertiesLibraryTest, SitePropertiesAddingAndGettingTest) {
  const double cutoff = 3.0;
  demLib::DEMParticlePropertiesLibrary<double, unsigned int> ppl(cutoff);

  EXPECT_EQ(ppl.getNumberRegisteredSiteTypes(), 0);
  EXPECT_ANY_THROW(ppl.calculateMixingCoefficients());

  const double mass0 = 1.0;
  const double radius0 = 0.75;
  const double specificHeat0 = 1.5;
  ppl.addSiteType(0, mass0);
  ppl.addDEMParametersToSite(0, radius0, specificHeat0);

  EXPECT_EQ(ppl.getNumberRegisteredSiteTypes(), 1);
  EXPECT_DOUBLE_EQ(ppl.getSiteMass(0), mass0);
  EXPECT_DOUBLE_EQ(ppl.getMolMass(0), mass0);
  EXPECT_DOUBLE_EQ(ppl.getRadius(0), radius0);
  EXPECT_DOUBLE_EQ(ppl.getSpecificHeat(0), specificHeat0);

  // Add second site without immediately adding DEM parameters; should zero-initialize DEM fields.
  const double mass1 = 2.5;
  ppl.addSiteType(1, mass1);
  EXPECT_EQ(ppl.getNumberRegisteredSiteTypes(), 2);
  EXPECT_DOUBLE_EQ(ppl.getSiteMass(1), mass1);
  EXPECT_DOUBLE_EQ(ppl.getRadius(1), 0.0);
  EXPECT_DOUBLE_EQ(ppl.getSpecificHeat(1), 0.0);

  const double radius1 = 1.25;
  const double specificHeat1 = 2.0;
  ppl.addDEMParametersToSite(1, radius1, specificHeat1);
  EXPECT_DOUBLE_EQ(ppl.getRadius(1), radius1);
  EXPECT_DOUBLE_EQ(ppl.getSpecificHeat(1), specificHeat1);

  // Non-consecutive site IDs and unregistered IDs must throw.
  EXPECT_ANY_THROW(ppl.addSiteType(1, 1.0));
  EXPECT_ANY_THROW(ppl.addSiteType(5, 1.0));
  EXPECT_ANY_THROW(ppl.addDEMParametersToSite(2, 1.0, 1.0));
}

/**
 * Tests that DEM mixing coefficients (geometric mean radii) are precomputed accurately for all pairs.
 */
TEST_F(DEMParticlePropertiesLibraryTest, MixingGeometricMeanRadiusTest) {
  const double cutoff = 3.0;
  demLib::DEMParticlePropertiesLibrary<double, unsigned int> ppl(cutoff);

  const double radius0 = 0.5;
  const double radius1 = 2.0;
  const double radius2 = 1.5;

  ppl.addSiteType(0, 1.0);
  ppl.addDEMParametersToSite(0, radius0, 1.0);
  ppl.addSiteType(1, 1.0);
  ppl.addDEMParametersToSite(1, radius1, 1.0);
  ppl.addSiteType(2, 1.0);
  ppl.addDEMParametersToSite(2, radius2, 1.0);

  ppl.calculateMixingCoefficients();

  EXPECT_DOUBLE_EQ(ppl.getMixingGeometricMeanRadius(0, 0), radius0);
  EXPECT_DOUBLE_EQ(ppl.getMixingGeometricMeanRadius(1, 1), radius1);
  EXPECT_DOUBLE_EQ(ppl.getMixingGeometricMeanRadius(2, 2), radius2);
  EXPECT_DOUBLE_EQ(ppl.getMixingGeometricMeanRadius(0, 1), std::sqrt(radius0 * radius1));
  EXPECT_DOUBLE_EQ(ppl.getMixingGeometricMeanRadius(1, 0), std::sqrt(radius0 * radius1));
  EXPECT_DOUBLE_EQ(ppl.getMixingGeometricMeanRadius(0, 2), std::sqrt(radius0 * radius2));
  EXPECT_DOUBLE_EQ(ppl.getMixingGeometricMeanRadius(2, 0), std::sqrt(radius0 * radius2));
  EXPECT_DOUBLE_EQ(ppl.getMixingGeometricMeanRadius(1, 2), std::sqrt(radius1 * radius2));
  EXPECT_DOUBLE_EQ(ppl.getMixingGeometricMeanRadius(2, 1), std::sqrt(radius1 * radius2));
}
