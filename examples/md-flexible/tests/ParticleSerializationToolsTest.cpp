/**
 * @file ParticleSerializationToolsTest.cpp
 * @author J. Körner
 * @date 13.05.2021
 */
#include "ParticleSerializationToolsTest.h"

#include <gtest/gtest.h>

#include "src/ParticleSerializationTools.h"

ParticleSerializationToolsTest::ParticleSerializationToolsTest() : AutoPasTestBase() {
  _molecule.setR({5.0, 6.0, 7.0});
  _molecule.setV({10.0, 20.0, 30.0});
  _molecule.setF({0.05, 0.06, 0.07});
  _molecule.setID(12);
  _molecule.setOwnershipState(autopas::OwnershipState::halo);
  _molecule.setTypeId(5);
  _molecule.setOldF({0.01, 0.02, 0.03});
#if MD_FLEXIBLE_MODE == MULTISITE
  _molecule.setQuaternion({0.2, 0.3, 0.4, 0.5});
  _molecule.setAngularVel({-1., 2., -3.});
  _molecule.setTorque({0.2, -0.5, 0.8});
#elif MD_FLEXIBLE_MODE == DEM
  _molecule.setAngularVel({-1., 2., -3.});
  _molecule.setTorque({0.2, -0.5, 0.8});
  _molecule.setTemperature(325.5);
  _molecule.setHeatFlux(14.25);
#endif
}

TEST_F(ParticleSerializationToolsTest, testSeralizeAndDeserializeParticle) {
  std::vector<char> serializedParticle;
  ParticleSerializationTools::serializeParticle(_molecule, serializedParticle);

  ParticleType deserializedParticle;
  ParticleSerializationTools::deserializeParticle(&serializedParticle[0], deserializedParticle);

  EXPECT_EQ(deserializedParticle.getR(), _molecule.getR());
  EXPECT_EQ(deserializedParticle.getV(), _molecule.getV());
  EXPECT_EQ(deserializedParticle.getF(), _molecule.getF());
  EXPECT_EQ(deserializedParticle.getOldF(), _molecule.getOldF());
  EXPECT_EQ(deserializedParticle.getID(), _molecule.getID());
  EXPECT_EQ(deserializedParticle.getTypeId(), _molecule.getTypeId());
  EXPECT_EQ(deserializedParticle.getOwnershipState(), _molecule.getOwnershipState());
#if MD_FLEXIBLE_MODE == MULTISITE
  EXPECT_EQ(deserializedParticle.getQuaternion(), _molecule.getQuaternion());
  EXPECT_EQ(deserializedParticle.getAngularVel(), _molecule.getAngularVel());
  EXPECT_EQ(deserializedParticle.getTorque(), _molecule.getTorque());
#elif MD_FLEXIBLE_MODE == DEM
  EXPECT_EQ(deserializedParticle.getAngularVel(), _molecule.getAngularVel());
  EXPECT_EQ(deserializedParticle.getTorque(), _molecule.getTorque());
  EXPECT_DOUBLE_EQ(deserializedParticle.getTemperature(), _molecule.getTemperature());
  EXPECT_DOUBLE_EQ(deserializedParticle.getHeatFlux(), _molecule.getHeatFlux());
#endif
}
