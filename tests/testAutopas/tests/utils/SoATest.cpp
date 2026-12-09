/**
 * @file SoATest.cpp
 * @author seckler
 * @date 08.06.18
 */

#include "SoATest.h"

#include <span>
#include <utility>

/**
 * Tests default construction of SoA<ParticleBaseFP64::SoAArraysType>.
 */
TEST_F(SoATest, testInitialization) { autopas::SoA<autopas::ParticleBaseFP64::SoAArraysType> soa; }

/**
 * Checks at compile time that utils::SoAType produces a tuple of AlignedAllocator-backed std::vectors.
 */
TEST_F(SoATest, SoATypeTest) {
  static_assert(std::is_same<autopas::utils::SoAType<size_t, double, double, double>::Type,
                             std::tuple<std::vector<size_t, autopas::AlignedAllocator<size_t>>,
                                        std::vector<double, autopas::AlignedAllocator<double>>,
                                        std::vector<double, autopas::AlignedAllocator<double>>,
                                        std::vector<double, autopas::AlignedAllocator<double>>>>::value,
                "type must be same");
}

using soatype = autopas::utils::SoAType<size_t, double, double, double>::Type;

/**
 * Tests SoAStorage::get() default empty sizes, independent per-attribute resizing, and pointer element types.
 */
TEST_F(SoATest, SoAStorageTestGet) {
  autopas::utils::SoAStorage<soatype> soAStorage;

  EXPECT_EQ(soAStorage.get<0>().size(), 0);
  EXPECT_EQ(soAStorage.get<1>().size(), 0);
  EXPECT_EQ(soAStorage.get<2>().size(), 0);
  EXPECT_EQ(soAStorage.get<3>().size(), 0);

  soAStorage.get<0>().resize(4);
  soAStorage.get<1>().resize(5);
  soAStorage.get<2>().resize(6);
  soAStorage.get<3>().resize(7);

  EXPECT_EQ(soAStorage.get<0>().size(), 4);
  EXPECT_EQ(soAStorage.get<1>().size(), 5);
  EXPECT_EQ(soAStorage.get<2>().size(), 6);
  EXPECT_EQ(soAStorage.get<3>().size(), 7);

  static_assert(std::is_same<decltype(soAStorage.get<0>().data()), size_t *>::value, "id type must be proper(size_t)");
  static_assert(std::is_same<decltype(soAStorage.get<1>().data()), double *>::value,
                "position type must be proper(double)");
  static_assert(std::is_same<decltype(soAStorage.get<2>().data()), double *>::value,
                "position type must be proper(double)");
  static_assert(std::is_same<decltype(soAStorage.get<3>().data()), double *>::value,
                "position type must be proper(double)");
}

/**
 * Verifies that SoAStorage base vectors remain aligned to autopas::DEFAULT_CACHE_LINE_SIZE before and after resizing.
 */
TEST_F(SoATest, SoAStorageTestAlignment) {
  autopas::utils::SoAStorage<soatype> soAStorage;

  // check alignment to autopas::DEFAULT_CACHE_LINE_SIZE
  EXPECT_EQ(reinterpret_cast<uintptr_t>(soAStorage.get<0>().data()) % autopas::DEFAULT_CACHE_LINE_SIZE, 0);
  EXPECT_EQ(reinterpret_cast<uintptr_t>(soAStorage.get<1>().data()) % autopas::DEFAULT_CACHE_LINE_SIZE, 0);
  EXPECT_EQ(reinterpret_cast<uintptr_t>(soAStorage.get<2>().data()) % autopas::DEFAULT_CACHE_LINE_SIZE, 0);
  EXPECT_EQ(reinterpret_cast<uintptr_t>(soAStorage.get<3>().data()) % autopas::DEFAULT_CACHE_LINE_SIZE, 0);

  soAStorage.get<0>().resize(4);
  soAStorage.get<1>().resize(5);
  soAStorage.get<2>().resize(6);
  soAStorage.get<3>().resize(7);

  // check alignment to autopas::DEFAULT_CACHE_LINE_SIZE
  EXPECT_EQ(reinterpret_cast<uintptr_t>(soAStorage.get<0>().data()) % autopas::DEFAULT_CACHE_LINE_SIZE, 0);
  EXPECT_EQ(reinterpret_cast<uintptr_t>(soAStorage.get<1>().data()) % autopas::DEFAULT_CACHE_LINE_SIZE, 0);
  EXPECT_EQ(reinterpret_cast<uintptr_t>(soAStorage.get<2>().data()) % autopas::DEFAULT_CACHE_LINE_SIZE, 0);
  EXPECT_EQ(reinterpret_cast<uintptr_t>(soAStorage.get<3>().data()) % autopas::DEFAULT_CACHE_LINE_SIZE, 0);
}

/**
 * Tests SoAStorage::apply() applying an operation uniformly across all attribute vectors in the storage tuple.
 */
TEST_F(SoATest, SoAStorageTestApply) {
  autopas::utils::SoAStorage<soatype> soAStorage;

  EXPECT_EQ(soAStorage.get<0>().size(), 0);
  EXPECT_EQ(soAStorage.get<1>().size(), 0);
  EXPECT_EQ(soAStorage.get<2>().size(), 0);
  EXPECT_EQ(soAStorage.get<3>().size(), 0);

  soAStorage.apply([](auto &list) { list.resize(2); });

  EXPECT_EQ(soAStorage.get<0>().size(), 2);
  EXPECT_EQ(soAStorage.get<1>().size(), 2);
  EXPECT_EQ(soAStorage.get<2>().size(), 2);
  EXPECT_EQ(soAStorage.get<3>().size(), 2);
}

/**
 * Tests SoA::push() populating base attributes for a particle and verifies size() and read().
 */
TEST_F(SoATest, SoATestPush) {
  // default soa using autopas::ParticleBaseFP64
  using autopas::ParticleBaseFP64;
  autopas::SoA<ParticleBaseFP64::SoAArraysType> soa;

  EXPECT_EQ(soa.size(), 0);

  soa.push<ParticleBaseFP64::AttributeNames::id>(2);
  soa.push<ParticleBaseFP64::AttributeNames::posX>(0.3);
  soa.push<ParticleBaseFP64::AttributeNames::posY>(0.1);
  soa.push<ParticleBaseFP64::AttributeNames::posZ>(0.5);
  soa.push<ParticleBaseFP64::AttributeNames::forceX>(-0.2);
  soa.push<ParticleBaseFP64::AttributeNames::forceY>(0.7);
  soa.push<ParticleBaseFP64::AttributeNames::forceZ>(0.07);

  EXPECT_EQ(soa.size(), 1);

  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::id>(0), 2);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posX>(0), 0.3);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posY>(0), 0.1);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posZ>(0), 0.5);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceX>(0), -0.2);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceY>(0), 0.7);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceZ>(0), 0.07);
}

/**
 * Tests SoA::append(const SoA &) into both empty and already-populated destination buffers.
 */
TEST_F(SoATest, SoATestAppend) {
  // default soa using autopas::ParticleBaseFP64
  using autopas::ParticleBaseFP64;
  std::array<autopas::SoA<ParticleBaseFP64::SoAArraysType>, 2> soaBuffer;

  soaBuffer[0].push<ParticleBaseFP64::AttributeNames::id>(2);
  soaBuffer[0].push<ParticleBaseFP64::AttributeNames::posX>(0.3);
  soaBuffer[0].push<ParticleBaseFP64::AttributeNames::posY>(0.1);
  soaBuffer[0].push<ParticleBaseFP64::AttributeNames::posZ>(0.5);
  soaBuffer[0].push<ParticleBaseFP64::AttributeNames::forceX>(-0.2);
  soaBuffer[0].push<ParticleBaseFP64::AttributeNames::forceY>(0.7);
  soaBuffer[0].push<ParticleBaseFP64::AttributeNames::forceZ>(0.07);

  EXPECT_EQ(soaBuffer[0].size(), 1);
  EXPECT_EQ(soaBuffer[1].size(), 0);
  // Append to empty buffer
  soaBuffer[1].append(soaBuffer[0]);
  EXPECT_EQ(soaBuffer[0].size(), 1);
  EXPECT_EQ(soaBuffer[1].size(), 1);

  EXPECT_EQ(soaBuffer[1].read<ParticleBaseFP64::AttributeNames::id>(0), 2);
  EXPECT_EQ(soaBuffer[1].read<ParticleBaseFP64::AttributeNames::posX>(0), 0.3);
  EXPECT_EQ(soaBuffer[1].read<ParticleBaseFP64::AttributeNames::posY>(0), 0.1);
  EXPECT_EQ(soaBuffer[1].read<ParticleBaseFP64::AttributeNames::posZ>(0), 0.5);
  EXPECT_EQ(soaBuffer[1].read<ParticleBaseFP64::AttributeNames::forceX>(0), -0.2);
  EXPECT_EQ(soaBuffer[1].read<ParticleBaseFP64::AttributeNames::forceY>(0), 0.7);
  EXPECT_EQ(soaBuffer[1].read<ParticleBaseFP64::AttributeNames::forceZ>(0), 0.07);
  // Append to filled buffer
  soaBuffer[0].append(soaBuffer[1]);
  EXPECT_EQ(soaBuffer[0].size(), 2);
  EXPECT_EQ(soaBuffer[1].size(), 1);
}

/**
 * Tests SoA::swap() exchanging all attribute values between two particle indices.
 */
TEST_F(SoATest, SoATestSwap) {
  // default soa using autopas::ParticleBaseFP64
  using autopas::ParticleBaseFP64;
  autopas::SoA<ParticleBaseFP64::SoAArraysType> soa;

  soa.resizeArrays(2);

  soa.begin<ParticleBaseFP64::AttributeNames::id>()[0] = 3;
  soa.begin<ParticleBaseFP64::AttributeNames::posX>()[0] = 1.3;
  soa.begin<ParticleBaseFP64::AttributeNames::posY>()[0] = 1.1;
  soa.begin<ParticleBaseFP64::AttributeNames::posZ>()[0] = 1.5;
  soa.begin<ParticleBaseFP64::AttributeNames::forceX>()[0] = -1.2;
  soa.begin<ParticleBaseFP64::AttributeNames::forceY>()[0] = 1.7;
  soa.begin<ParticleBaseFP64::AttributeNames::forceZ>()[0] = 1.07;

  soa.begin<ParticleBaseFP64::AttributeNames::id>()[1] = 1;
  soa.begin<ParticleBaseFP64::AttributeNames::posX>()[1] = 10.3;
  soa.begin<ParticleBaseFP64::AttributeNames::posY>()[1] = 10.1;
  soa.begin<ParticleBaseFP64::AttributeNames::posZ>()[1] = 10.5;
  soa.begin<ParticleBaseFP64::AttributeNames::forceX>()[1] = -10.2;
  soa.begin<ParticleBaseFP64::AttributeNames::forceY>()[1] = 10.7;
  soa.begin<ParticleBaseFP64::AttributeNames::forceZ>()[1] = 10.07;

  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::id>(0), 3);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posX>(0), 1.3);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posY>(0), 1.1);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posZ>(0), 1.5);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceX>(0), -1.2);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceY>(0), 1.7);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceZ>(0), 1.07);

  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::id>(1), 1);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posX>(1), 10.3);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posY>(1), 10.1);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posZ>(1), 10.5);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceX>(1), -10.2);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceY>(1), 10.7);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceZ>(1), 10.07);

  soa.swap(0, 1);

  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::id>(1), 3);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posX>(1), 1.3);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posY>(1), 1.1);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posZ>(1), 1.5);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceX>(1), -1.2);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceY>(1), 1.7);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceZ>(1), 1.07);

  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::id>(0), 1);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posX>(0), 10.3);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posY>(0), 10.1);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posZ>(0), 10.5);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceX>(0), -10.2);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceY>(0), 10.7);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceZ>(0), 10.07);
}

/**
 * Tests SoA::writeMultiple() (with initializer-list and std::array inputs) and SoA::readMultiple() on base attributes.
 */
TEST_F(SoATest, SoATestMultiWriteRead) {
  // default soa using autopas::ParticleBaseFP64
  using autopas::ParticleBaseFP64;
  autopas::SoA<ParticleBaseFP64::SoAArraysType> soa;

  soa.resizeArrays(1);

  soa.begin<ParticleBaseFP64::AttributeNames::id>()[0] = 1;

  EXPECT_EQ(soa.size(), 1);

  soa.writeMultiple<ParticleBaseFP64::AttributeNames::posX, ParticleBaseFP64::AttributeNames::posY,
                    ParticleBaseFP64::AttributeNames::posZ>(0, {4., 5., 6.});

  std::array<double, 3> f = {7., 8., 9.};
  soa.writeMultiple<ParticleBaseFP64::AttributeNames::forceX, ParticleBaseFP64::AttributeNames::forceY,
                    ParticleBaseFP64::AttributeNames::forceZ>(0, f);

  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::id>(0), 1);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posX>(0), 4.);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posY>(0), 5.);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posZ>(0), 6.);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceX>(0), 7.);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceY>(0), 8.);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceZ>(0), 9.);

  auto res = soa.readMultiple<ParticleBaseFP64::AttributeNames::forceX, ParticleBaseFP64::AttributeNames::forceY,
                              ParticleBaseFP64::AttributeNames::forceZ>(0);

  static_assert(std::is_same<decltype(res), std::array<double, 3>>::value, "id type must be proper(size_t)");

  EXPECT_EQ(res[0], 7.);
  EXPECT_EQ(res[1], 8.);
  EXPECT_EQ(res[2], 9.);
}

/**
 * Exercises a mixed sequence of push, clear, resizeArrays, begin, swap, pop_back, writeMultiple, and readMultiple
 * to ensure operations do not corrupt internal SoA state.
 */
TEST_F(SoATest, SoATestComplicatedAccess) {
  // default soa using autopas::ParticleBaseFP64
  using autopas::ParticleBaseFP64;
  autopas::SoA<ParticleBaseFP64::SoAArraysType> soa;

  EXPECT_EQ(soa.size(), 0);

  soa.push<ParticleBaseFP64::AttributeNames::id>(2);
  soa.push<ParticleBaseFP64::AttributeNames::posX>(0.3);
  soa.push<ParticleBaseFP64::AttributeNames::posY>(0.1);
  soa.push<ParticleBaseFP64::AttributeNames::posZ>(0.5);
  soa.push<ParticleBaseFP64::AttributeNames::forceX>(-0.2);
  soa.push<ParticleBaseFP64::AttributeNames::forceY>(0.7);
  soa.push<ParticleBaseFP64::AttributeNames::forceZ>(0.07);

  EXPECT_EQ(soa.size(), 1);

  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::id>(0), 2);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posX>(0), 0.3);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posY>(0), 0.1);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posZ>(0), 0.5);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceX>(0), -0.2);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceY>(0), 0.7);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceZ>(0), 0.07);

  soa.clear();

  EXPECT_EQ(soa.size(), 0);

  soa.push<ParticleBaseFP64::AttributeNames::id>(3);
  soa.push<ParticleBaseFP64::AttributeNames::posX>(1.3);
  soa.push<ParticleBaseFP64::AttributeNames::posY>(1.1);
  soa.push<ParticleBaseFP64::AttributeNames::posZ>(1.5);
  soa.push<ParticleBaseFP64::AttributeNames::forceX>(-1.2);
  soa.push<ParticleBaseFP64::AttributeNames::forceY>(1.7);
  soa.push<ParticleBaseFP64::AttributeNames::forceZ>(1.07);

  EXPECT_EQ(soa.size(), 1);

  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::id>(0), 3);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posX>(0), 1.3);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posY>(0), 1.1);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posZ>(0), 1.5);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceX>(0), -1.2);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceY>(0), 1.7);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceZ>(0), 1.07);

  soa.resizeArrays(2);

  soa.begin<ParticleBaseFP64::AttributeNames::id>()[1] = 1;
  soa.begin<ParticleBaseFP64::AttributeNames::posX>()[1] = 10.3;
  soa.begin<ParticleBaseFP64::AttributeNames::posY>()[1] = 10.1;
  soa.begin<ParticleBaseFP64::AttributeNames::posZ>()[1] = 10.5;
  soa.begin<ParticleBaseFP64::AttributeNames::forceX>()[1] = -10.2;
  soa.begin<ParticleBaseFP64::AttributeNames::forceY>()[1] = 10.7;
  soa.begin<ParticleBaseFP64::AttributeNames::forceZ>()[1] = 10.07;

  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::id>(0), 3);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posX>(0), 1.3);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posY>(0), 1.1);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posZ>(0), 1.5);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceX>(0), -1.2);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceY>(0), 1.7);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceZ>(0), 1.07);

  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::id>(1), 1);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posX>(1), 10.3);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posY>(1), 10.1);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posZ>(1), 10.5);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceX>(1), -10.2);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceY>(1), 10.7);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceZ>(1), 10.07);

  soa.swap(0, 1);

  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::id>(1), 3);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posX>(1), 1.3);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posY>(1), 1.1);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posZ>(1), 1.5);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceX>(1), -1.2);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceY>(1), 1.7);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceZ>(1), 1.07);

  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::id>(0), 1);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posX>(0), 10.3);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posY>(0), 10.1);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posZ>(0), 10.5);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceX>(0), -10.2);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceY>(0), 10.7);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceZ>(0), 10.07);

  soa.pop_back();

  EXPECT_EQ(soa.size(), 1);

  soa.writeMultiple<ParticleBaseFP64::AttributeNames::posX, ParticleBaseFP64::AttributeNames::posY,
                    ParticleBaseFP64::AttributeNames::posZ>(0, {4., 5., 6.});

  std::array<double, 3> f = {7., 8., 9.};
  soa.writeMultiple<ParticleBaseFP64::AttributeNames::forceX, ParticleBaseFP64::AttributeNames::forceY,
                    ParticleBaseFP64::AttributeNames::forceZ>(0, f);

  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::id>(0), 1);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posX>(0), 4.);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posY>(0), 5.);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::posZ>(0), 6.);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceX>(0), 7.);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceY>(0), 8.);
  EXPECT_EQ(soa.read<ParticleBaseFP64::AttributeNames::forceZ>(0), 9.);

  auto res = soa.readMultiple<ParticleBaseFP64::AttributeNames::forceX, ParticleBaseFP64::AttributeNames::forceY,
                              ParticleBaseFP64::AttributeNames::forceZ>(0);

  static_assert(std::is_same<decltype(res), std::array<double, 3>>::value, "id type must be proper(size_t)");

  EXPECT_EQ(res[0], 7.);
  EXPECT_EQ(res[1], 8.);
  EXPECT_EQ(res[2], 9.);
}

/**
 * Tests dynamic extra columns across resizeExtraColumns, extraWrite, extraRead, extraBegin, swap, pop_back, extraPush,
 * and clear.
 */
TEST_F(SoATest, SoATestExtraColumns) {
  using autopas::ParticleBaseFP64;
  using SoAType = autopas::SoA<ParticleBaseFP64::SoAArraysType>;

  SoAType soa;
  EXPECT_EQ(soa.size(), 0);

  // Resize for posX, posY, posZ and two double extra columns
  soa.resizeArraysForAttributes<ParticleBaseFP64::AttributeNames::posX, ParticleBaseFP64::AttributeNames::posY,
                                ParticleBaseFP64::AttributeNames::posZ>(3);
  soa.resizeExtraColumns<double, double>(3);

  EXPECT_EQ(soa.size(), 3);

  // Write values to base and extra columns
  soa.write<ParticleBaseFP64::AttributeNames::posX>(0, 1.0);
  soa.extraWrite<double>(0, 0, 10.0);
  soa.extraWrite<double>(1, 0, 20.0);

  soa.write<ParticleBaseFP64::AttributeNames::posX>(1, 2.0);
  soa.extraWrite<double>(0, 1, 30.0);
  soa.extraWrite<double>(1, 1, 40.0);

  soa.write<ParticleBaseFP64::AttributeNames::posX>(2, 3.0);
  soa.extraWrite<double>(0, 2, 50.0);
  soa.extraWrite<double>(1, 2, 60.0);

  // Read via extraRead()
  EXPECT_DOUBLE_EQ(soa.extraRead<double>(0, 0), 10.0);
  EXPECT_DOUBLE_EQ(soa.extraRead<double>(1, 0), 20.0);
  EXPECT_DOUBLE_EQ(soa.extraRead<double>(0, 1), 30.0);
  EXPECT_DOUBLE_EQ(soa.extraRead<double>(1, 1), 40.0);
  EXPECT_DOUBLE_EQ(soa.extraRead<double>(0, 2), 50.0);
  EXPECT_DOUBLE_EQ(soa.extraRead<double>(1, 2), 60.0);

  // Test pointer access via extraBegin()
  auto *extra0Ptr = soa.extraBegin<double, 0>();
  auto *extra1Ptr = soa.extraBegin<double, 1>();
  EXPECT_DOUBLE_EQ(extra0Ptr[0], 10.0);
  EXPECT_DOUBLE_EQ(extra1Ptr[0], 20.0);
  EXPECT_DOUBLE_EQ(extra0Ptr[1], 30.0);
  EXPECT_DOUBLE_EQ(extra1Ptr[1], 40.0);

  // Test swap
  soa.swap(0, 1);
  EXPECT_DOUBLE_EQ(soa.read<ParticleBaseFP64::AttributeNames::posX>(0), 2.0);
  EXPECT_DOUBLE_EQ(soa.extraRead<double>(0, 0), 30.0);
  EXPECT_DOUBLE_EQ(soa.extraRead<double>(1, 0), 40.0);
  EXPECT_DOUBLE_EQ(soa.read<ParticleBaseFP64::AttributeNames::posX>(1), 1.0);
  EXPECT_DOUBLE_EQ(soa.extraRead<double>(0, 1), 10.0);
  EXPECT_DOUBLE_EQ(soa.extraRead<double>(1, 1), 20.0);

  // Test pop_back
  soa.pop_back();
  EXPECT_EQ(soa.size(), 2);

  // Test push to extra column
  soa.extraPush<double>(0, 70.0);
  EXPECT_EQ(soa.size(), 3);
  EXPECT_DOUBLE_EQ(soa.extraRead<double>(0, 2), 70.0);

  // Test clear
  soa.clear();
  EXPECT_EQ(soa.size(), 0);
}

/**
 * Tests selective attribute resizing via resizeArraysForAttributes() + resizeExtraColumns() followed by
 * SoA::append(const SoA &).
 */
TEST_F(SoATest, SoATestSelectiveResizingAndAppend) {
  using autopas::ParticleBaseFP64;
  using SoAType = autopas::SoA<ParticleBaseFP64::SoAArraysType>;

  SoAType soa1;
  soa1.resizeArraysForAttributes<ParticleBaseFP64::AttributeNames::posX>(2);
  soa1.resizeExtraColumns<double>(2);
  EXPECT_EQ(soa1.size(), 2);

  soa1.write<ParticleBaseFP64::AttributeNames::posX>(0, 1.5);
  soa1.extraWrite<double>(0, 0, 3.5);
  soa1.write<ParticleBaseFP64::AttributeNames::posX>(1, 2.5);
  soa1.extraWrite<double>(0, 1, 4.5);

  SoAType soa2;
  soa2.resizeArraysForAttributes<ParticleBaseFP64::AttributeNames::posX>(1);
  soa2.resizeExtraColumns<double>(1);
  soa2.write<ParticleBaseFP64::AttributeNames::posX>(0, 5.5);
  soa2.extraWrite<double>(0, 0, 6.5);

  soa1.append(soa2);
  EXPECT_EQ(soa1.size(), 3);
  EXPECT_DOUBLE_EQ(soa1.read<ParticleBaseFP64::AttributeNames::posX>(2), 5.5);
  EXPECT_DOUBLE_EQ(soa1.extraRead<double>(0, 2), 6.5);
}

/**
 * Tests SoAView::size<attribute>() on partially resized columns and SoA::append(const SoAView &) without reading
 * unresized columns.
 */
TEST_F(SoATest, SoATestSelectiveResizingAndViewAppend) {
  using autopas::ParticleBaseFP64;
  using SoAType = autopas::SoA<ParticleBaseFP64::SoAArraysType>;
  constexpr size_t Extra0 = SoAType::NumBaseAttrs + 0;

  SoAType soa1;
  soa1.resizeArraysForAttributes<ParticleBaseFP64::AttributeNames::posX>(2);
  soa1.resizeExtraColumns<double>(2);
  EXPECT_EQ(soa1.size(), 2);

  soa1.write<ParticleBaseFP64::AttributeNames::posX>(0, 1.5);
  soa1.extraWrite<double>(0, 0, 3.5);
  soa1.write<ParticleBaseFP64::AttributeNames::posX>(1, 2.5);
  soa1.extraWrite<double>(0, 1, 4.5);

  SoAType soa2;
  soa2.resizeArraysForAttributes<ParticleBaseFP64::AttributeNames::posX>(2);
  soa2.resizeExtraColumns<double>(2);
  soa2.write<ParticleBaseFP64::AttributeNames::posX>(0, 5.5);
  soa2.extraWrite<double>(0, 0, 6.5);
  soa2.write<ParticleBaseFP64::AttributeNames::posX>(1, 7.5);
  soa2.extraWrite<double>(0, 1, 8.5);

  auto view = soa2.constructView(0, 1);
  EXPECT_EQ(view.size(), 1);
  EXPECT_EQ(view.size<ParticleBaseFP64::AttributeNames::posX>(), 1);
  EXPECT_EQ(view.size<ParticleBaseFP64::AttributeNames::posY>(), 0);
  EXPECT_EQ(view.size<Extra0>(), 1);
  EXPECT_EQ(view.extraSize(0), 1);

  // Appending the view must not read from unresized columns (e.g. posY, ptr)
  soa1.append(view);
  EXPECT_EQ(soa1.size(), 3);
  EXPECT_DOUBLE_EQ(soa1.read<ParticleBaseFP64::AttributeNames::posX>(2), 5.5);
  EXPECT_DOUBLE_EQ(soa1.extraRead<double>(0, 2), 6.5);
}

/**
 * Verifies that extraRead() and extraWrite() throw AutoPasException for unallocated or untyped extra columns.
 */
TEST_F(SoATest, SoATestUnallocatedExtraColumnAccessThrows) {
  using autopas::ParticleBaseFP64;
  using AutoPasException = autopas::utils::ExceptionHandler::AutoPasException;
  using SoAType = autopas::SoA<ParticleBaseFP64::SoAArraysType>;

  SoAType soa;
  soa.resizeArrays(2);

  // Extra columns were not allocated, extraRead and extraWrite must throw AutoPasException
  EXPECT_THROW((void)soa.extraRead<double>(0, 0), AutoPasException);
  EXPECT_THROW(soa.extraWrite<double>(0, 0, 1.0), AutoPasException);

  // Allocating column 1 leaves column 0 untyped (gap) and column 2 out of range.
  soa.resizeExtraColumn<double>(1, 2);
  EXPECT_NO_THROW(soa.extraWrite<double>(1, 0, 2.5));
  EXPECT_DOUBLE_EQ(soa.extraRead<double>(1, 0), 2.5);

  EXPECT_THROW((void)soa.extraRead<double>(0, 0), AutoPasException);
  EXPECT_THROW(soa.extraWrite<double>(0, 0, 1.5), AutoPasException);
  EXPECT_THROW((void)soa.extraRead<double>(2, 0), AutoPasException);
  EXPECT_THROW(soa.extraWrite<double>(2, 0, 3.5), AutoPasException);
}

/**
 * Tests std::span, alignment, and const/non-const extraBegin() accessors on sparsely allocated extra columns.
 */
TEST_F(SoATest, SoATestExtraColumnAccessors) {
  using autopas::ParticleBaseFP64;
  using SoAType = autopas::SoA<ParticleBaseFP64::SoAArraysType>;

  SoAType soa;
  EXPECT_EQ(soa.numExtraColumns(), 0);
  EXPECT_TRUE(soa.extraColumn<double>(0).empty());

  // Allocating extra column 1 leaves extra column 0 empty/untyped while growing numExtraColumns() to 2.
  soa.resizeExtraColumn<double>(1, 3);
  EXPECT_EQ(soa.numExtraColumns(), 2);

  EXPECT_TRUE(soa.extraColumn<double>(0).empty());
  EXPECT_EQ(soa.extraColumn<double>(1).size(), 3);
  ASSERT_NE((soa.extraBegin<double, 1>()), nullptr);
  EXPECT_EQ(reinterpret_cast<uintptr_t>(soa.extraBegin<double, 1>()) % autopas::DEFAULT_CACHE_LINE_SIZE, 0);

  // Out-of-bounds extra-column index must safely return an empty span.
  EXPECT_TRUE(soa.extraColumn<double>(2).empty());

  double *mutCol = soa.extraBegin<double, 1>();
  mutCol[0] = 10.5;
  mutCol[1] = 20.5;
  mutCol[2] = 30.5;

  const auto constSpan = std::as_const(soa).extraColumn<double>(1);
  ASSERT_EQ(constSpan.size(), 3);
  EXPECT_DOUBLE_EQ(constSpan[0], 10.5);
  EXPECT_DOUBLE_EQ(constSpan[1], 20.5);
  EXPECT_DOUBLE_EQ(constSpan[2], 30.5);
  EXPECT_EQ((std::as_const(soa).extraBegin<double, 1>()), constSpan.data());

  auto view = soa.constructView();
  EXPECT_EQ(view.numExtraColumns(), 2);
  EXPECT_TRUE(view.extraColumn<double>(0).empty());

  // Non-const extraBegin() on a view must mutate the underlying SoA storage.
  view.extraBegin<double, 1>()[1] = 25.5;
  const auto viewSpan = std::as_const(view).extraColumn<double>(1);
  ASSERT_EQ(viewSpan.size(), 3);
  EXPECT_DOUBLE_EQ(viewSpan[1], 25.5);
  EXPECT_EQ((std::as_const(view).extraBegin<double, 1>()), viewSpan.data());
  EXPECT_DOUBLE_EQ(soa.extraRead<double>(1, 1), 25.5);
}

/**
 * Tests SoAView extra-column slicing with default views, non-zero start indices, partial columns, and append(view).
 */
TEST_F(SoATest, SoATestViewExtraColumnSlicing) {
  using autopas::ParticleBaseFP64;
  using SoAType = autopas::SoA<ParticleBaseFP64::SoAArraysType>;
  constexpr size_t Extra2 = SoAType::NumBaseAttrs + 2;

  const autopas::SoAView<ParticleBaseFP64::SoAArraysType> defaultView;
  EXPECT_EQ(defaultView.numExtraColumns(), 0);
  EXPECT_TRUE(defaultView.extraColumn<double>(0).empty());

  SoAType src;
  src.resizeArraysForAttributes<ParticleBaseFP64::AttributeNames::posX>(4);
  src.resizeExtraColumn<double>(1, 4);
  for (size_t i = 0; i < 4; ++i) {
    src.write<ParticleBaseFP64::AttributeNames::posX>(i, static_cast<double>(i + 1));
    src.extraWrite<double>(1, i, static_cast<double>((i + 1) * 10));
  }
  src.extraPush<double>(2, 100.0);
  src.extraPush<double>(2, 200.0);

  // Subslice [1, 3) has non-zero startIndex and overlaps partial column 2 (length 2).
  auto view = src.constructView(1, 3);
  EXPECT_EQ(view.size(), 2);
  EXPECT_TRUE(view.extraColumn<double>(0).empty());

  const auto col1Span = view.extraColumn<double>(1);
  ASSERT_EQ(col1Span.size(), 2);
  EXPECT_DOUBLE_EQ(col1Span[0], 20.0);
  EXPECT_DOUBLE_EQ(col1Span[1], 30.0);
  EXPECT_EQ((view.extraBegin<double, 1>()), col1Span.data());
  EXPECT_EQ((std::as_const(view).extraBegin<double, 1>()), col1Span.data());

  const auto col2Span = view.extraColumn<double>(2);
  ASSERT_EQ(col2Span.size(), 1);
  EXPECT_DOUBLE_EQ(col2Span[0], 200.0);
  EXPECT_EQ(view.size<Extra2>(), 1);
  EXPECT_EQ(view.extraSize(2), 1);

  // Slice starting past extra column 2's allocated size must expose an empty span.
  auto tailView = src.constructView(2, 4);
  EXPECT_EQ(tailView.size<Extra2>(), 0);
  EXPECT_TRUE(tailView.extraColumn<double>(2).empty());
  ASSERT_EQ(tailView.extraColumn<double>(1).size(), 2);
  EXPECT_DOUBLE_EQ(tailView.extraColumn<double>(1)[0], 30.0);
  EXPECT_DOUBLE_EQ(tailView.extraColumn<double>(1)[1], 40.0);

  // Zero-length slice at non-zero index must yield empty extra-column spans.
  auto emptySlice = src.constructView(2, 2);
  EXPECT_EQ(emptySlice.size(), 0);
  EXPECT_TRUE(emptySlice.extraColumn<double>(1).empty());

  SoAType dst;
  dst.resizeArraysForAttributes<ParticleBaseFP64::AttributeNames::posX>(1);
  dst.resizeExtraColumn<double>(1, 1);
  dst.write<ParticleBaseFP64::AttributeNames::posX>(0, 9.0);
  dst.extraWrite<double>(1, 0, 5.0);

  dst.append(defaultView);
  dst.append(emptySlice);
  EXPECT_EQ(dst.size(), 1);
  EXPECT_EQ(dst.numExtraColumns(), 2);

  // Appending [1, 3) grows dst._extraColumns for col 2 while skipping untyped col 0.
  dst.append(view);
  EXPECT_EQ(dst.size(), 3);
  EXPECT_EQ(dst.numExtraColumns(), 3);
  EXPECT_DOUBLE_EQ(dst.read<ParticleBaseFP64::AttributeNames::posX>(0), 9.0);
  EXPECT_DOUBLE_EQ(dst.read<ParticleBaseFP64::AttributeNames::posX>(1), 2.0);
  EXPECT_DOUBLE_EQ(dst.read<ParticleBaseFP64::AttributeNames::posX>(2), 3.0);
  EXPECT_TRUE(dst.extraColumn<double>(0).empty());
  ASSERT_EQ(dst.extraColumn<double>(1).size(), 3);
  EXPECT_DOUBLE_EQ(dst.extraRead<double>(1, 0), 5.0);
  EXPECT_DOUBLE_EQ(dst.extraRead<double>(1, 1), 20.0);
  EXPECT_DOUBLE_EQ(dst.extraRead<double>(1, 2), 30.0);
  ASSERT_EQ(dst.extraColumn<double>(2).size(), 2);
  EXPECT_DOUBLE_EQ(dst.extraRead<double>(2, 0), 0.0);
  EXPECT_DOUBLE_EQ(dst.extraRead<double>(2, 1), 200.0);
}

/**
 * Tests templated append<attributes...>() on SoA and SoAView sources (exercising appendSingleArray), including
 * count == 0.
 */
TEST_F(SoATest, SoATestTemplatedAppendExtraColumns) {
  using autopas::ParticleBaseFP64;
  using SoAType = autopas::SoA<ParticleBaseFP64::SoAArraysType>;
  constexpr size_t NumBase = SoAType::NumBaseAttrs;
  constexpr size_t Extra0 = NumBase + 0;
  constexpr size_t Extra1 = NumBase + 1;

  SoAType src;
  src.resizeArraysForAttributes<ParticleBaseFP64::AttributeNames::posX>(3);
  src.resizeExtraColumn<double>(1, 3);
  src.write<ParticleBaseFP64::AttributeNames::posX>(0, 2.0);
  src.write<ParticleBaseFP64::AttributeNames::posX>(1, 3.0);
  src.write<ParticleBaseFP64::AttributeNames::posX>(2, 4.0);
  src.extraWrite<double>(1, 0, 22.0);
  src.extraWrite<double>(1, 1, 33.0);
  src.extraWrite<double>(1, 2, 44.0);

  SoAType dstFromSoA;
  dstFromSoA.resizeArraysForAttributes<ParticleBaseFP64::AttributeNames::posX>(1);
  dstFromSoA.resizeExtraColumn<double>(1, 1);
  dstFromSoA.write<ParticleBaseFP64::AttributeNames::posX>(0, 1.0);
  dstFromSoA.extraWrite<double>(1, 0, 11.0);

  // Extra0 has size 0 in src, so append<..., Extra0, ...> must skip it cleanly.
  dstFromSoA.append<ParticleBaseFP64::AttributeNames::posX, Extra0, Extra1>(src);
  EXPECT_EQ(dstFromSoA.size(), 4);
  EXPECT_EQ(dstFromSoA.size<Extra0>(), 0);
  EXPECT_TRUE(dstFromSoA.extraColumn<double>(0).empty());
  ASSERT_EQ(dstFromSoA.size<ParticleBaseFP64::AttributeNames::posX>(), 4);
  ASSERT_EQ(dstFromSoA.size<Extra1>(), 4);
  EXPECT_DOUBLE_EQ(dstFromSoA.read<ParticleBaseFP64::AttributeNames::posX>(0), 1.0);
  EXPECT_DOUBLE_EQ(dstFromSoA.read<ParticleBaseFP64::AttributeNames::posX>(3), 4.0);
  EXPECT_DOUBLE_EQ(dstFromSoA.extraRead<double>(1, 0), 11.0);
  EXPECT_DOUBLE_EQ(dstFromSoA.extraRead<double>(1, 3), 44.0);

  SoAType dstFromView;
  dstFromView.resizeArraysForAttributes<ParticleBaseFP64::AttributeNames::posX>(1);
  dstFromView.write<ParticleBaseFP64::AttributeNames::posX>(0, 5.0);

  auto srcView = src.constructView(1, 3);
  dstFromView.append<ParticleBaseFP64::AttributeNames::posX, Extra0, Extra1>(srcView);
  EXPECT_EQ(dstFromView.size(), 3);
  EXPECT_EQ(dstFromView.size<Extra0>(), 0);
  EXPECT_TRUE(dstFromView.extraColumn<double>(0).empty());
  EXPECT_DOUBLE_EQ(dstFromView.read<ParticleBaseFP64::AttributeNames::posX>(0), 5.0);
  EXPECT_DOUBLE_EQ(dstFromView.read<ParticleBaseFP64::AttributeNames::posX>(1), 3.0);
  EXPECT_DOUBLE_EQ(dstFromView.read<ParticleBaseFP64::AttributeNames::posX>(2), 4.0);
  ASSERT_EQ(dstFromView.size<Extra1>(), 3);
  EXPECT_DOUBLE_EQ(dstFromView.extraRead<double>(1, 0), 0.0);
  EXPECT_DOUBLE_EQ(dstFromView.extraRead<double>(1, 1), 33.0);
  EXPECT_DOUBLE_EQ(dstFromView.extraRead<double>(1, 2), 44.0);

  // Empty view must leave destination untouched.
  dstFromView.append<ParticleBaseFP64::AttributeNames::posX, Extra1>(src.constructView(1, 1));
  EXPECT_EQ(dstFromView.size(), 3);
  EXPECT_EQ(dstFromView.size<Extra1>(), 3);

  // Empty attribute pack append<> updates size without appending any columns.
  SoAType dstEmptyPack;
  dstEmptyPack.append<>(src);
  EXPECT_EQ(dstEmptyPack.size(), 3);
  EXPECT_EQ(dstEmptyPack.size<ParticleBaseFP64::AttributeNames::posX>(), 0);
  EXPECT_EQ(dstEmptyPack.numExtraColumns(), 0);
}

/**
 * Tests extraPush, resizeExtraColumn, resizeArrays, clear, and empty-pack resize on extra columns.
 */
TEST_F(SoATest, SoATestExtraColumnLifecycle) {
  using autopas::ParticleBaseFP64;
  using SoAType = autopas::SoA<ParticleBaseFP64::SoAArraysType>;
  constexpr size_t NumBase = SoAType::NumBaseAttrs;
  constexpr size_t Extra0 = NumBase + 0;
  constexpr size_t Extra1 = NumBase + 1;
  constexpr size_t Extra2 = NumBase + 2;

  SoAType soa;
  soa.extraPush<double>(1, 12.5);
  EXPECT_EQ(soa.size(), 1);
  EXPECT_EQ(soa.numExtraColumns(), 2);
  EXPECT_EQ(soa.size<Extra0>(), 0);
  EXPECT_EQ(soa.size<Extra1>(), 1);
  EXPECT_DOUBLE_EQ(soa.extraRead<double>(1, 0), 12.5);

  soa.resizeExtraColumn<double>(2, 2);
  EXPECT_EQ(soa.size(), 2);
  EXPECT_EQ(soa.numExtraColumns(), 3);
  EXPECT_EQ(soa.size<Extra2>(), 2);

  // resizeArrays resizes base storage and all already-typed extra columns while leaving untyped gaps empty.
  soa.resizeArrays(3);
  EXPECT_EQ(soa.size(), 3);
  EXPECT_EQ(soa.size<Extra0>(), 0);
  EXPECT_EQ(soa.size<Extra1>(), 3);
  EXPECT_EQ(soa.size<Extra2>(), 3);
  EXPECT_DOUBLE_EQ(soa.extraRead<double>(1, 0), 12.5);

  soa.clear();
  EXPECT_EQ(soa.size(), 0);
  EXPECT_EQ(soa.size<Extra0>(), 0);
  EXPECT_EQ(soa.size<Extra1>(), 0);
  EXPECT_EQ(soa.size<Extra2>(), 0);

  const size_t prevExtraCols = soa.numExtraColumns();
  soa.resizeArraysForAttributes<>(4);
  EXPECT_EQ(soa.size(), 4);
  EXPECT_EQ(soa.numExtraColumns(), prevExtraCols);
}

/**
 * Tests that shrinking an SoA selectively via resizeArraysForAttributes clamps stale column tails across size<attr>(),
 * extraColumn(), read()/extraRead()/write()/extraWrite(), append(), and pop_back().
 */
TEST_F(SoATest, SoATestStaleColumnTailClamping) {
  using autopas::ParticleBaseFP64;
  using SoAType = autopas::SoA<ParticleBaseFP64::SoAArraysType>;
  constexpr size_t Extra0 = SoAType::NumBaseAttrs + 0;

  SoAType soa;
  soa.resizeArraysForAttributes<ParticleBaseFP64::AttributeNames::posX, ParticleBaseFP64::AttributeNames::forceX>(5);
  soa.resizeExtraColumns<double>(5);
  for (size_t i = 0; i < 5; ++i) {
    soa.write<ParticleBaseFP64::AttributeNames::posX>(i, static_cast<double>(i + 1));
    soa.write<ParticleBaseFP64::AttributeNames::forceX>(i, static_cast<double>((i + 1) * 10));
    soa.extraWrite<double>(0, i, static_cast<double>((i + 1) * 100));
  }

  // Simulate switching to a functor that only needs posX and shrinks the SoA to 2 particles.
  soa.resizeArraysForAttributes<ParticleBaseFP64::AttributeNames::posX>(2);
  EXPECT_EQ(soa.size(), 2);
  EXPECT_EQ(soa.size<ParticleBaseFP64::AttributeNames::posX>(), 2);
  EXPECT_EQ(soa.size<ParticleBaseFP64::AttributeNames::forceX>(), 2);
  EXPECT_EQ(soa.size<Extra0>(), 2);
  EXPECT_EQ(soa.extraColumn<double>(0).size(), 2);

  // Access past logical size() must throw even on columns that retained a larger backing vector.
  using AutoPasException = autopas::utils::ExceptionHandler::AutoPasException;
  EXPECT_THROW(soa.read<ParticleBaseFP64::AttributeNames::forceX>(2), AutoPasException);
  EXPECT_THROW((void)soa.extraRead<double>(0, 2), AutoPasException);
  EXPECT_THROW(soa.write<ParticleBaseFP64::AttributeNames::forceX>(2, 0.0), AutoPasException);
  EXPECT_THROW(soa.extraWrite<double>(0, 2, 0.0), AutoPasException);

  // Appending soa into a destination must copy only the logical 2 particles, not the 5-element stale tail.
  SoAType dst;
  dst.resizeArraysForAttributes<ParticleBaseFP64::AttributeNames::posX, ParticleBaseFP64::AttributeNames::forceX>(1);
  dst.resizeExtraColumns<double>(1);
  dst.write<ParticleBaseFP64::AttributeNames::posX>(0, 9.0);
  dst.write<ParticleBaseFP64::AttributeNames::forceX>(0, 90.0);
  dst.extraWrite<double>(0, 0, 900.0);

  dst.append(soa);
  EXPECT_EQ(dst.size(), 3);
  EXPECT_EQ(dst.size<ParticleBaseFP64::AttributeNames::posX>(), 3);
  EXPECT_EQ(dst.size<ParticleBaseFP64::AttributeNames::forceX>(), 3);
  EXPECT_EQ(dst.size<Extra0>(), 3);
  EXPECT_DOUBLE_EQ(dst.read<ParticleBaseFP64::AttributeNames::forceX>(0), 90.0);
  EXPECT_DOUBLE_EQ(dst.read<ParticleBaseFP64::AttributeNames::forceX>(1), 10.0);
  EXPECT_DOUBLE_EQ(dst.read<ParticleBaseFP64::AttributeNames::forceX>(2), 20.0);
  EXPECT_DOUBLE_EQ(dst.extraRead<double>(0, 0), 900.0);
  EXPECT_DOUBLE_EQ(dst.extraRead<double>(0, 1), 100.0);
  EXPECT_DOUBLE_EQ(dst.extraRead<double>(0, 2), 200.0);

  // pop_back() on an SoA with stale tails must trim them down to the new size.
  soa.pop_back();
  EXPECT_EQ(soa.size(), 1);
  EXPECT_EQ(soa.size<ParticleBaseFP64::AttributeNames::forceX>(), 1);
  EXPECT_EQ(soa.size<Extra0>(), 1);
}

/**
 * Tests swap() and pop_back() on partially sized SoAs without out-of-bounds access or popping unintended elements.
 */
TEST_F(SoATest, SoATestPartialColumnSwapAndPopBack) {
  using autopas::ParticleBaseFP64;
  using SoAType = autopas::SoA<ParticleBaseFP64::SoAArraysType>;
  constexpr size_t Extra0 = SoAType::NumBaseAttrs + 0;

  // Partial column (length 2) inside a size-4 SoA: swap(0, 3) must not access Extra0 out of bounds,
  // and pop_back() must not pop element 1 from Extra0.
  SoAType soa;
  soa.resizeArraysForAttributes<ParticleBaseFP64::AttributeNames::posX>(4);
  for (size_t i = 0; i < 4; ++i) {
    soa.write<ParticleBaseFP64::AttributeNames::posX>(i, static_cast<double>(i + 1));
  }
  soa.extraPush<double>(0, 10.0);
  soa.extraPush<double>(0, 20.0);

  soa.swap(0, 3);
  EXPECT_DOUBLE_EQ(soa.read<ParticleBaseFP64::AttributeNames::posX>(0), 4.0);
  EXPECT_DOUBLE_EQ(soa.read<ParticleBaseFP64::AttributeNames::posX>(3), 1.0);
  EXPECT_DOUBLE_EQ(soa.extraRead<double>(0, 0), 10.0);
  EXPECT_DOUBLE_EQ(soa.extraRead<double>(0, 1), 20.0);

  // Swapping within the partial column range swaps both posX and Extra0.
  soa.swap(0, 1);
  EXPECT_DOUBLE_EQ(soa.read<ParticleBaseFP64::AttributeNames::posX>(0), 2.0);
  EXPECT_DOUBLE_EQ(soa.read<ParticleBaseFP64::AttributeNames::posX>(1), 4.0);
  EXPECT_DOUBLE_EQ(soa.extraRead<double>(0, 0), 20.0);
  EXPECT_DOUBLE_EQ(soa.extraRead<double>(0, 1), 10.0);

  // pop_back drops particle 3; Extra0 (length 2) must stay intact.
  soa.pop_back();
  EXPECT_EQ(soa.size(), 3);
  EXPECT_EQ(soa.size<Extra0>(), 2);
  EXPECT_DOUBLE_EQ(soa.extraRead<double>(0, 1), 10.0);

  // pop_back on an empty SoA is a safe no-op.
  SoAType emptySoa;
  emptySoa.pop_back();
  EXPECT_EQ(emptySoa.size(), 0);
}

/**
 * Tests multi-step heterogeneous append() alignment and self-append on both SoA and SoAView.
 */
TEST_F(SoATest, SoATestHeterogeneousAndSelfAppend) {
  using autopas::ParticleBaseFP64;
  using SoAType = autopas::SoA<ParticleBaseFP64::SoAArraysType>;
  constexpr size_t Extra0 = SoAType::NumBaseAttrs + 0;

  SoAType a;
  a.resizeArraysForAttributes<ParticleBaseFP64::AttributeNames::posX>(2);
  a.resizeExtraColumns<double>(2);
  a.write<ParticleBaseFP64::AttributeNames::posX>(0, 1.0);
  a.write<ParticleBaseFP64::AttributeNames::posX>(1, 2.0);
  a.extraWrite<double>(0, 0, 10.0);
  a.extraWrite<double>(0, 1, 20.0);

  // b lacks Extra0.
  SoAType b;
  b.resizeArraysForAttributes<ParticleBaseFP64::AttributeNames::posX>(2);
  b.write<ParticleBaseFP64::AttributeNames::posX>(0, 3.0);
  b.write<ParticleBaseFP64::AttributeNames::posX>(1, 4.0);

  // c has Extra0 again.
  SoAType c;
  c.resizeArraysForAttributes<ParticleBaseFP64::AttributeNames::posX>(1);
  c.resizeExtraColumns<double>(1);
  c.write<ParticleBaseFP64::AttributeNames::posX>(0, 5.0);
  c.extraWrite<double>(0, 0, 50.0);

  a.append(b);
  a.append(c);
  ASSERT_EQ(a.size(), 5);
  ASSERT_EQ(a.size<ParticleBaseFP64::AttributeNames::posX>(), 5);
  ASSERT_EQ(a.size<Extra0>(), 5);
  EXPECT_DOUBLE_EQ(a.extraRead<double>(0, 0), 10.0);
  EXPECT_DOUBLE_EQ(a.extraRead<double>(0, 1), 20.0);
  EXPECT_DOUBLE_EQ(a.extraRead<double>(0, 2), 0.0);
  EXPECT_DOUBLE_EQ(a.extraRead<double>(0, 3), 0.0);
  EXPECT_DOUBLE_EQ(a.extraRead<double>(0, 4), 50.0);

  // Self-append (SoA and SoAView) must not suffer iterator invalidation or corruption.
  c.append(c);
  ASSERT_EQ(c.size(), 2);
  EXPECT_DOUBLE_EQ(c.read<ParticleBaseFP64::AttributeNames::posX>(0), 5.0);
  EXPECT_DOUBLE_EQ(c.read<ParticleBaseFP64::AttributeNames::posX>(1), 5.0);
  EXPECT_DOUBLE_EQ(c.extraRead<double>(0, 0), 50.0);
  EXPECT_DOUBLE_EQ(c.extraRead<double>(0, 1), 50.0);

  c.write<ParticleBaseFP64::AttributeNames::posX>(1, 6.0);
  c.extraWrite<double>(0, 1, 60.0);
  c.append(c.constructView(1, 2));
  ASSERT_EQ(c.size(), 3);
  EXPECT_DOUBLE_EQ(c.read<ParticleBaseFP64::AttributeNames::posX>(2), 6.0);
  EXPECT_DOUBLE_EQ(c.extraRead<double>(0, 2), 60.0);
}

/**
 * Tests heterogeneous extra column types (float, int32_t, uint64_t, uint8_t, int64_t, uint32_t) across alignment,
 * copy/move, swap, pop_back, SoAView slicing, and both all-columns and selective append.
 */
TEST_F(SoATest, SoATestHeterogeneousExtraColumnTypes) {
  using autopas::ParticleBaseFP64;
  using SoAType = autopas::SoA<ParticleBaseFP64::SoAArraysType>;
  constexpr size_t Extra0 = SoAType::NumBaseAttrs + 0;
  constexpr size_t Extra1 = SoAType::NumBaseAttrs + 1;

  SoAType soa;
  soa.resizeArraysForAttributes<ParticleBaseFP64::AttributeNames::posX>(3);
  soa.resizeExtraColumns<float, int32_t, uint64_t, uint8_t, int64_t, uint32_t>(3);

  // Verify 64-byte cache-line alignment for every extra column type.
  EXPECT_EQ(reinterpret_cast<uintptr_t>(soa.extraBegin<float, 0>()) % autopas::DEFAULT_CACHE_LINE_SIZE, 0);
  EXPECT_EQ(reinterpret_cast<uintptr_t>(soa.extraBegin<int32_t, 1>()) % autopas::DEFAULT_CACHE_LINE_SIZE, 0);
  EXPECT_EQ(reinterpret_cast<uintptr_t>(soa.extraBegin<uint64_t, 2>()) % autopas::DEFAULT_CACHE_LINE_SIZE, 0);
  EXPECT_EQ(reinterpret_cast<uintptr_t>(soa.extraBegin<uint8_t, 3>()) % autopas::DEFAULT_CACHE_LINE_SIZE, 0);
  EXPECT_EQ(reinterpret_cast<uintptr_t>(soa.extraBegin<int64_t, 4>()) % autopas::DEFAULT_CACHE_LINE_SIZE, 0);
  EXPECT_EQ(reinterpret_cast<uintptr_t>(soa.extraBegin<uint32_t, 5>()) % autopas::DEFAULT_CACHE_LINE_SIZE, 0);

  for (size_t i = 0; i < 3; ++i) {
    soa.write<ParticleBaseFP64::AttributeNames::posX>(i, static_cast<double>(i));
    soa.extraWrite<float>(0, i, static_cast<float>(i) + 0.5f);
    soa.extraWrite<int32_t>(1, i, -10 * static_cast<int32_t>(i + 1));
    soa.extraWrite<uint64_t>(2, i, 1'000'000'000'000ULL + i);
    soa.extraWrite<uint8_t>(3, i, static_cast<uint8_t>(i + 1));
    soa.extraWrite<int64_t>(4, i, -1'000'000'000'000LL - static_cast<int64_t>(i));
    soa.extraWrite<uint32_t>(5, i, 100U + static_cast<uint32_t>(i));
  }

  // Test copy and move semantics of ExtraSoAColumn via SoA copy/move.
  SoAType copied(soa);
  SoAType moved(std::move(copied));
  ASSERT_EQ(moved.size(), 3);
  EXPECT_FLOAT_EQ(moved.extraRead<float>(0, 2), 2.5f);
  EXPECT_EQ(moved.extraRead<int32_t>(1, 2), -30);
  EXPECT_EQ(moved.extraRead<uint64_t>(2, 2), 1'000'000'000'002ULL);
  EXPECT_EQ(moved.extraRead<uint8_t>(3, 2), 3);
  EXPECT_EQ(moved.extraRead<int64_t>(4, 2), -1'000'000'000'002LL);
  EXPECT_EQ(moved.extraRead<uint32_t>(5, 2), 102U);

  // Test type-agnostic swap and pop_back.
  moved.swap(0, 2);
  EXPECT_FLOAT_EQ(moved.extraRead<float>(0, 0), 2.5f);
  EXPECT_EQ(moved.extraRead<int32_t>(1, 0), -30);
  EXPECT_EQ(moved.extraRead<uint64_t>(2, 0), 1'000'000'000'002ULL);
  EXPECT_EQ(moved.extraRead<uint8_t>(3, 0), 3);
  EXPECT_EQ(moved.extraRead<int64_t>(4, 0), -1'000'000'000'002LL);
  EXPECT_EQ(moved.extraRead<uint32_t>(5, 0), 102U);

  moved.pop_back();
  ASSERT_EQ(moved.size(), 2);
  EXPECT_EQ(moved.extraSize(0), 2);
  EXPECT_EQ(moved.extraSize(1), 2);
  EXPECT_EQ(moved.extraSize(4), 2);
  EXPECT_EQ(moved.extraSize(5), 2);

  // Test SoAView slicing and type-agnostic append (both all-columns and selective).
  auto subView = soa.constructView(1, 3);
  EXPECT_FLOAT_EQ((subView.extraBegin<float, 0>())[0], 1.5f);
  EXPECT_EQ((subView.extraBegin<int32_t, 1>())[1], -30);
  EXPECT_EQ(subView.extraColumn<uint64_t>(2)[0], 1'000'000'000'001ULL);
  EXPECT_EQ(subView.extraColumn<uint8_t>(3)[1], 3);
  EXPECT_EQ(subView.extraColumn<int64_t>(4)[0], -1'000'000'000'001LL);
  EXPECT_EQ(subView.extraColumn<uint32_t>(5)[1], 102U);

  SoAType appendedAll;
  appendedAll.append(subView);
  ASSERT_EQ(appendedAll.size(), 2);
  EXPECT_FLOAT_EQ(appendedAll.extraRead<float>(0, 0), 1.5f);
  EXPECT_EQ(appendedAll.extraRead<int32_t>(1, 1), -30);
  EXPECT_EQ(appendedAll.extraRead<uint64_t>(2, 0), 1'000'000'000'001ULL);
  EXPECT_EQ(appendedAll.extraRead<uint8_t>(3, 1), 3);
  EXPECT_EQ(appendedAll.extraRead<int64_t>(4, 0), -1'000'000'000'001LL);
  EXPECT_EQ(appendedAll.extraRead<uint32_t>(5, 1), 102U);

  SoAType appendedSelective;
  appendedSelective.append<ParticleBaseFP64::AttributeNames::posX, Extra0, Extra1>(subView);
  ASSERT_EQ(appendedSelective.size(), 2);
  EXPECT_FLOAT_EQ(appendedSelective.extraRead<float>(0, 1), 2.5f);
  EXPECT_EQ(appendedSelective.extraRead<int32_t>(1, 0), -20);
  EXPECT_EQ(appendedSelective.numExtraColumns(), 2);
}

/**
 * Tests runtime type-mismatch detection on extra columns and clean type rebinding across functor switches.
 */
TEST_F(SoATest, SoATestExtraColumnTypeMismatchAndRebind) {
  using autopas::ParticleBaseFP64;
  using SoAType = autopas::SoA<ParticleBaseFP64::SoAArraysType>;

  SoAType soaFloat;
  soaFloat.resizeExtraColumns<float>(2);
  soaFloat.extraWrite<float>(0, 0, 1.25f);
  soaFloat.extraWrite<float>(0, 1, 2.25f);

  // Accessing a float column as double or int must throw.
  EXPECT_THROW((void)soaFloat.extraRead<double>(0, 0), autopas::utils::ExceptionHandler::AutoPasException);
  EXPECT_THROW(soaFloat.extraWrite<int>(0, 0, 42), autopas::utils::ExceptionHandler::AutoPasException);
  EXPECT_THROW(soaFloat.extraPush<double>(0, 3.0), autopas::utils::ExceptionHandler::AutoPasException);
  EXPECT_THROW((void)soaFloat.extraColumn<int>(0), autopas::utils::ExceptionHandler::AutoPasException);

  // Appending a double column into a non-empty float column must throw.
  SoAType soaDouble;
  soaDouble.resizeExtraColumns<double>(1);
  soaDouble.extraWrite<double>(0, 0, 9.5);
  EXPECT_THROW(soaFloat.append(soaDouble), autopas::utils::ExceptionHandler::AutoPasException);

  // After clear(), appending a different type cleanly rebinds the empty column (e.g. LCC01Traversal functor switch).
  soaFloat.clear();
  EXPECT_NO_THROW(soaFloat.append(soaDouble));
  ASSERT_EQ(soaFloat.size(), 1);
  EXPECT_DOUBLE_EQ(soaFloat.extraRead<double>(0, 0), 9.5);

  // Calling resizeExtraColumn<int32_t>() directly rebinds an existing double column to int32_t.
  soaFloat.resizeExtraColumn<int32_t>(0, 2);
  soaFloat.extraWrite<int32_t>(0, 0, -7);
  soaFloat.extraWrite<int32_t>(0, 1, 13);
  EXPECT_EQ(soaFloat.extraRead<int32_t>(0, 0), -7);
  EXPECT_EQ(soaFloat.extraRead<int32_t>(0, 1), 13);
}
