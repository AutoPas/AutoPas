/**
 * @file MDFlexConfigTest.cpp
 * @author F. Gratl
 * @date 04/06/2020
 */

#include "MDFlexConfigTest.h"

#include <gmock/gmock-matchers.h>

#include "autopas/utils/WrapMPI.h"
#include "src/ParallelVtkWriter.h"
#include "src/configuration/CLIParser.h"
#include "src/domainDecomposition/RegularGridDecomposition.h"

extern template class autopas::AutoPas<ParticleType>;

using ::testing::ElementsAreArray;

TEST_F(MDFlexConfigTest, GridBoxMinMax) {
  std::vector<std::string> arguments = {"md-flexible", "--yaml-file", std::string(YAMLDIRECTORY) + "cubeGrid.yaml"};

  char *argv[3] = {&arguments[0][0], &arguments[1][0], &arguments[2][0]};

  const MDFlexConfig configuration(3, argv);

  constexpr std::array<double, 3> expectedBoxMin = {5, 5, 5};
  constexpr std::array<double, 3> expectedBoxMax = {10, 10, 10};

  EXPECT_THAT(configuration.boxMin.value, expectedBoxMin);
  EXPECT_THAT(configuration.boxMax.value, expectedBoxMax);
}

TEST_F(MDFlexConfigTest, SphereBoxMinMax) {
  std::vector<std::string> arguments = {"md-flexible", "--yaml-filename", std::string(YAMLDIRECTORY) + "sphere.yaml"};

  char *argv[3] = {&arguments[0][0], &arguments[1][0], &arguments[2][0]};

  const MDFlexConfig configuration(3, argv);

  constexpr std::array<double, 3> expectedBoxMin = {-10, -25, -15};
  constexpr std::array<double, 3> expectedBoxMax = {20, 5, 15};

  EXPECT_THAT(configuration.boxMin.value, expectedBoxMin);
  EXPECT_THAT(configuration.boxMax.value, expectedBoxMax);
}

TEST_F(MDFlexConfigTest, GaussBoxMinMax) {
  std::vector<std::string> arguments = {"md-flexible", "--yaml-filename",
                                        std::string(YAMLDIRECTORY) + "cubeGauss.yaml"};

  char *argv[3] = {&arguments[0][0], &arguments[1][0], &arguments[2][0]};

  const MDFlexConfig configuration(3, argv);

  constexpr std::array<double, 3> expectedBoxMin = {15.0, 0.0, 5.0};
  constexpr std::array<double, 3> expectedBoxMax = {23.0, 8.0, 13.0};

  EXPECT_THAT(configuration.boxMin.value, expectedBoxMin);
  EXPECT_THAT(configuration.boxMax.value, expectedBoxMax);
}

TEST_F(MDFlexConfigTest, UniformBoxMinMax) {
  std::vector<std::string> arguments = {"md-flexible", "--yaml-filename",
                                        std::string(YAMLDIRECTORY) + "cubeUniform.yaml"};

  char *argv[3] = {&arguments[0][0], &arguments[1][0], &arguments[2][0]};

  const MDFlexConfig configuration(3, argv);

  constexpr std::array<double, 3> expectedBoxMin = {0, 0, -15};
  constexpr std::array<double, 3> expectedBoxMax = {10, 10, -5};

  EXPECT_THAT(configuration.boxMin.value, expectedBoxMin);
  EXPECT_THAT(configuration.boxMax.value, expectedBoxMax);
}

TEST_F(MDFlexConfigTest, ClosestPackedBoxMinMax) {
  std::vector<std::string> arguments = {"md-flexible", "--yaml-filename",
                                        std::string(YAMLDIRECTORY) + "cubeClosestPacked.yaml"};

  char *argv[3] = {&arguments[0][0], &arguments[1][0], &arguments[2][0]};

  const MDFlexConfig configuration(3, argv);

  constexpr std::array<double, 3> expectedBoxMin = {0., 0., 20.};
  constexpr std::array<double, 3> expectedBoxMax = {6.5, 7., 27.};

  EXPECT_THAT(configuration.boxMin.value, expectedBoxMin);
  EXPECT_THAT(configuration.boxMax.value, expectedBoxMax);
}

TEST_F(MDFlexConfigTest, calcAutoPasBox) {
  std::vector<std::string> arguments = {"md-flexible", "--yaml-filename",
                                        std::string(YAMLDIRECTORY) + "multipleObjectsWithMultipleTypesTest.yaml"};

  char *argv[3] = {&arguments[0][0], &arguments[1][0], &arguments[2][0]};

  const MDFlexConfig configuration(3, argv);

  constexpr std::array<double, 3> expectedBoxMin = {-10, -25, -15};
  EXPECT_EQ(configuration.boxMin.value, expectedBoxMin);
  constexpr std::array<double, 3> expectedBoxMax = {23, 10, 27};
  EXPECT_EQ(configuration.boxMax.value, expectedBoxMax);
}

TEST_F(MDFlexConfigTest, wrongTypeParsingInput) {
  std::vector<std::string> arguments = {"md-flexible", "--yaml-filename",
                                        std::string(YAMLDIRECTORY) + "incorrectParsingFile.yaml"};

  char *argv[3] = {&arguments[0][0], &arguments[1][0], &arguments[2][0]};

  // If an invalid YAML-file is used, exceptions are caught by YamlParser, MDFlexConfig will then exit with
  // EXIT_FAILURE and write "Error when parsing configuration file." to cerr. YAML-file for this test is in
  // examples/md-flexible/tests/yamlTestFiles/incorrectParsingFile.yaml
  ASSERT_EXIT(MDFlexConfig(3, argv), testing::ExitedWithCode(1), "Error when parsing configuration file.");
}

TEST_F(MDFlexConfigTest, multipleSameObjectParsing) {
  std::vector<std::string> arguments = {"md-flexible", "--yaml-filename",
                                        std::string(YAMLDIRECTORY) + "multipleSimilarObjects.yaml"};

  char *argv[3] = {&arguments[0][0], &arguments[1][0], &arguments[2][0]};

  const MDFlexConfig configuration(3, argv);

  ASSERT_EQ(configuration.getObjectsByType<CubeGrid>().size(), 2);
  ASSERT_EQ(configuration.getObjectsByType<CubeGrid>().at(0)->getTypeId(), 0);
  ASSERT_EQ(configuration.getObjectsByType<CubeGrid>().at(0)->getParticleSpacing(), 0.5);
  ASSERT_EQ(configuration.getObjectsByType<CubeGrid>().at(1)->getTypeId(), 1);
}

TEST_F(MDFlexConfigTest, vtkRelatedProperties) {
  std::vector<std::string> arguments = {"md-flexible", "--yaml-filename",
                                        std::string(YAMLDIRECTORY) + "vtkRelatedProperties.yaml"};

  char *argv[3] = {&arguments[0][0], &arguments[1][0], &arguments[2][0]};

  const MDFlexConfig configuration(3, argv);

  EXPECT_THAT(configuration.vtkOutputFolder.value, "fancyFolderName");
  EXPECT_THAT(configuration.vtkFileName.value, "fancyFileName");
  EXPECT_THAT(configuration.vtkWriteFrequency.value, 42);
}

/**
 * Test for the correct parsing of site types from a .yaml file.
 */
TEST_F(MDFlexConfigTest, correctSiteParsing) {
  // Configure md-flexible using correct yaml file and expect no throw in doing so.
  std::vector<std::string> argumentsTest = {"md-flexible", "--yaml-filename",
                                            std::string(YAMLDIRECTORY) + "siteParsingTest.yaml"};

  char *argv[3] = {&argumentsTest[0][0], &argumentsTest[1][0], &argumentsTest[2][0]};

  MDFlexConfig configuration(3, argv);

  // Test correct site information obtained.
  EXPECT_EQ(configuration.epsilonMap.value.at(0), 1.);
  EXPECT_EQ(configuration.sigmaMap.value.at(0), 1.);
  EXPECT_EQ(configuration.massMap.value.at(0), 1.);
  EXPECT_EQ(configuration.nuMap.value.at(0), 0.);

  EXPECT_EQ(configuration.epsilonMap.value.at(1), 1.2);
  EXPECT_EQ(configuration.sigmaMap.value.at(1), 0.8);
  EXPECT_EQ(configuration.massMap.value.at(1), 0.5);
  EXPECT_EQ(configuration.nuMap.value.at(1), 0.);

  EXPECT_EQ(configuration.epsilonMap.value.at(2), 0.8);
  EXPECT_EQ(configuration.sigmaMap.value.at(2), 1.2);
  EXPECT_EQ(configuration.massMap.value.at(2), 1.);
  EXPECT_EQ(configuration.nuMap.value.at(2), 0.1);

  EXPECT_EQ(configuration.epsilonMap.value.at(3), 0.);
  EXPECT_EQ(configuration.sigmaMap.value.at(3), 0.);
  EXPECT_EQ(configuration.massMap.value.at(3), 2.);
  EXPECT_EQ(configuration.nuMap.value.at(3), 0.2);
}

/**
 * Test for the correct parsing of molecule type from a .yaml file.
 */
TEST_F(MDFlexConfigTest, correctMolParsing) {
  // Skip test if not compiled for multi-site molecules.
#if not MD_FLEXIBLE_MODE == MULTISITE
  GTEST_SKIP() << "correctMolParsing: Skipping as multi-site not compiled";
#endif

  // Configure md-flexible using correct yaml file and expect no throw in doing so.
  std::vector<std::string> argumentsTest = {"md-flexible", "--yaml-filename",
                                            std::string(YAMLDIRECTORY) + "molParsingTest.yaml"};

  char *argv[3] = {&argumentsTest[0][0], &argumentsTest[1][0], &argumentsTest[2][0]};

  MDFlexConfig configuration(3, argv);

  // Expected molecular information
  const std::vector<int> expectedSiteIds0 = {0};
  const std::vector<std::array<double, 3>> expectedSitePositions0 = {{0., 0., 0.}};
  const std::array<double, 3> expectedMoI0 = {1., 1., 1.};
  const std::vector<int> expectedSiteIds1 = {0, 0, 1};
  const std::vector<std::array<double, 3>> expectedSitePositions1 = {
      {0., -0.5, 0.}, {1., 0.1, 0.01}, {-0.2, -0.3, 0.4}};
  const std::array<double, 3> expectedMoI1 = {1., 0.5, 0.25};

  const auto siteIds0 = configuration.molToSiteIdMap.at(0);
  for (int i = 0; i < expectedSiteIds0.size(); i++) {
    EXPECT_EQ(expectedSiteIds0[i], siteIds0[i]);
  }
  const auto sitePositions0 = configuration.molToSitePosMap.at(0);
  for (int i = 0; i < expectedSitePositions0.size(); i++) {
    for (int j = 0; j < 3; j++) {
      EXPECT_EQ(expectedSitePositions0[i][j], sitePositions0[i][j]);
    }
  }
  const auto momentOfInertia0 = configuration.momentOfInertiaMap.at(0);
  for (int i = 0; i < 3; i++) {
    EXPECT_EQ(expectedMoI0[i], momentOfInertia0[i]);
  }

  const auto siteIds1 = configuration.molToSiteIdMap.at(1);
  for (int i = 0; i < expectedSiteIds1.size(); i++) {
    EXPECT_EQ(expectedSiteIds1[i], siteIds1[i]);
  }
  const auto sitePositions1 = configuration.molToSitePosMap.at(1);
  for (int i = 0; i < expectedSitePositions1.size(); i++) {
    for (int j = 0; j < 3; j++) {
      EXPECT_EQ(expectedSitePositions1[i][j], sitePositions1[i][j]);
    }
  }
  const auto momentOfInertia1 = configuration.momentOfInertiaMap.at(1);
  for (int i = 0; i < 3; i++) {
    EXPECT_EQ(expectedMoI1[i], momentOfInertia1[i]);
  }
}

/**
 * Test that user-specified boxMin and boxMax values are preserved after calling calcSimulationBox().
 */
TEST_F(MDFlexConfigTest, UserSpecifiedBoxMinMaxPreserved) {
  MDFlexConfig config;
  config.boxMin.value = {0.0, 0.0, 0.0};
  config.boxMax.value = {10.0, 10.0, 10.0};

  const CubeGrid grid({0., 0., 0.}, 0, {10, 10, 10}, 1.0, {0., 0., 0.});
  config.particleObjects.push_back(std::make_shared<CubeGrid>(grid));

  config.calcSimulationBox();

  constexpr std::array<double, 3> expectedBoxMin = {0.0, 0.0, 0.0};
  constexpr std::array<double, 3> expectedBoxMax = {10.0, 10.0, 10.0};
  EXPECT_EQ(config.boxMin.value, expectedBoxMin);
  EXPECT_EQ(config.boxMax.value, expectedBoxMax);
}

/**
 * Test parsing gravity from CLI arguments.
 */
TEST_F(MDFlexConfigTest, parseGravityCLI) {
  std::vector<std::string> arguments = {"md-flexible", "--gravity", "-9.81"};

  char *argv[3] = {&arguments[0][0], &arguments[1][0], &arguments[2][0]};

  const MDFlexConfig configuration(3, argv);

  constexpr std::array<double, 3> expectedGravity = {0.0, 0.0, -9.81};
  EXPECT_EQ(configuration.gravity.value, expectedGravity);
  EXPECT_FALSE(configuration.gravityIsZero());
}

/**
 * Test parsing gravity from YAML file.
 */
TEST_F(MDFlexConfigTest, parseGravityYaml) {
  std::vector<std::string> argumentsTest = {"md-flexible", "--yaml-filename",
                                            std::string(YAMLDIRECTORY) + "gravityTest.yaml"};

  char *argv[3] = {&argumentsTest[0][0], &argumentsTest[1][0], &argumentsTest[2][0]};

  MDFlexConfig configuration(3, argv);

  constexpr std::array<double, 3> expectedGravity = {1.5, -2.5, 9.81};
  EXPECT_EQ(configuration.gravity.value, expectedGravity);
  EXPECT_FALSE(configuration.gravityIsZero());
}

/**
 * Test that non-zero gravity is printed in configuration output.
 */
TEST_F(MDFlexConfigTest, printGravityOption) {
  MDFlexConfig configuration;
  configuration.gravity.value = {1.0, 2.0, 3.0};
  const std::string configStr = configuration.to_string();
  EXPECT_NE(configStr.find("gravity"), std::string::npos);
}

/**
 * Test parsing --energy-sensor from CLI arguments (including ensuring no fallthrough to rule-filename
 * and safe handling of invalid sensor values).
 */
TEST_F(MDFlexConfigTest, parseEnergySensorCLI) {
  {
    std::vector<std::string> arguments = {"md-flexible", "--energy-sensor", "rapl"};
    char *argv[3] = {arguments[0].data(), arguments[1].data(), arguments[2].data()};
    MDFlexConfig config;
    const auto rc = MDFlexParser::CLIParser::parseInput(3, argv, config);
    EXPECT_EQ(rc, MDFlexParser::exitCodes::success);
    EXPECT_EQ(config.energySensorOption.value, autopas::EnergySensorOption::rapl);
  }
  {
    std::vector<std::string> arguments = {"md-flexible", "--energy-sensor", "likwid"};
    char *argv[3] = {arguments[0].data(), arguments[1].data(), arguments[2].data()};
    MDFlexConfig config;
    const auto rc = MDFlexParser::CLIParser::parseInput(3, argv, config);
    EXPECT_EQ(rc, MDFlexParser::exitCodes::success);
    EXPECT_EQ(config.energySensorOption.value, autopas::EnergySensorOption::likwid);
  }
  {
    std::vector<std::string> arguments = {"md-flexible", "--energy-sensor", "nonexistent_sensor"};
    char *argv[3] = {arguments[0].data(), arguments[1].data(), arguments[2].data()};
    MDFlexConfig config;
    const auto rc = MDFlexParser::CLIParser::parseInput(3, argv, config);
    EXPECT_EQ(rc, MDFlexParser::exitCodes::parsingError);
  }
}

/**
 * Test that a yaml file without objects results in a simulation without particles.
 */
TEST_F(MDFlexConfigTest, noObjectsMeansNoParticles) {
  std::vector<std::string> arguments = {"md-flexible", "--yaml-filename",
                                        std::string(YAMLDIRECTORY) + "noObjects.yaml"};

  char *argv[3] = {&arguments[0][0], &arguments[1][0], &arguments[2][0]};

  const MDFlexConfig configuration(3, argv);

  EXPECT_TRUE(configuration.particleObjects.empty());
  EXPECT_TRUE(configuration.particles.empty());

  constexpr std::array<double, 3> expectedBoxMin = {0.0, 0.0, 0.0};
  constexpr std::array<double, 3> expectedBoxMax = {10.0, 10.0, 10.0};
  EXPECT_EQ(configuration.boxMin.value, expectedBoxMin);
  EXPECT_EQ(configuration.boxMax.value, expectedBoxMax);
}

/**
 * Test that a checkpoint written by a simulation without particles can be loaded again.
 */
TEST_F(MDFlexConfigTest, loadCheckpointWithZeroParticles) {
  std::vector<std::string> arguments = {"md-flexible", "--yaml-filename",
                                        std::string(YAMLDIRECTORY) + "noObjects.yaml"};

  char *argv[3] = {&arguments[0][0], &arguments[1][0], &arguments[2][0]};

  MDFlexConfig configuration(3, argv);

  const RegularGridDecomposition decomposition(configuration);

  autopas::AutoPas<ParticleType> autoPasContainer;
  autoPasContainer.setBoxMin(decomposition.getLocalBoxMin());
  autoPasContainer.setBoxMax(decomposition.getLocalBoxMax());
  autoPasContainer.setCutoff(configuration.cutoff.value);
  autoPasContainer.setVerletSkin(configuration.verletSkinRadius.value);
  autoPasContainer.init();

  // write a checkpoint of the empty container
  const std::string sessionName{"zeroParticlesCheckpoint"};
  const ParallelVtkWriter vtkWriter(sessionName, ".", 1);
  vtkWriter.recordTimestep(0, autoPasContainer, decomposition);
  // all ranks must have written their files before any rank reads them
  autopas::AutoPas_MPI_Barrier(AUTOPAS_MPI_COMM_WORLD);

  configuration.checkpointfile.value = "./" + sessionName + "/" + sessionName + "_Particles_0.pvtu";
  EXPECT_NO_THROW(
      configuration.loadParticlesFromCheckpoint(decomposition.getDomainIndex(), decomposition.getNumberOfSubdomains()));
  EXPECT_TRUE(configuration.particles.empty());
}
