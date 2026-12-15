/**
 * @file SoATest.cpp
 * @author seckler
 * @date 08.06.18
 */

#include "SoATest.h"

TEST_F(SoATest, testInitialization) { autopas::SoA<autopas::ParticleBaseFP64::SoAArraysType> soa; }

TEST_F(SoATest, SoATypeTest) {
  static_assert(std::is_same<autopas::utils::SoAType<size_t, double, double, double>::Type,
                             std::tuple<std::vector<size_t, autopas::AlignedAllocator<size_t>>,
                                        std::vector<double, autopas::AlignedAllocator<double>>,
                                        std::vector<double, autopas::AlignedAllocator<double>>,
                                        std::vector<double, autopas::AlignedAllocator<double>>>>::value,
                "type must be same");
}

using soatype = autopas::utils::SoAType<size_t, double, double, double>::Type;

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

// this test makes certain that methods don't destroy the inner state of the test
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
TEST_F(SoATest, paddingIsStorageOnly) {
  using A = autopas::ParticleBaseFP64::AttributeNames;
  autopas::SoA<autopas::ParticleBaseFP64::SoAArraysType> soa;
  soa.resizeArrays(9);
  auto full = soa.constructView();
  ASSERT_TRUE((full.hasPaddedTail<A::ownershipState, A::forceX>(8)));
  const auto lanes = hwy::HWY_NAMESPACE::Lanes(hwy::HWY_NAMESPACE::ScalableTag<int64_t>{});
  EXPECT_FALSE(full.hasPaddedTail<A::forceX>(std::max<size_t>(16, lanes) + 1));
  EXPECT_FALSE(soa.constructView(0, 7).hasPaddedTail<A::forceX>(8));
  EXPECT_TRUE(soa.constructView(8, 9).hasPaddedTail<A::forceX>(8));
  for (size_t i = 9; i < 16; ++i) {
    EXPECT_EQ(soa.begin<A::ownershipState>()[i], autopas::OwnershipState::dummy);
    EXPECT_EQ(soa.begin<A::forceX>()[i], 0.);
  }
  soa.begin<A::forceX>()[9] = 123.;  // Simulate a SIMD write into padding.
  EXPECT_THROW(soa.read<A::forceX>(9), std::out_of_range);
  EXPECT_THROW(soa.write<A::forceX>(9, 1.), std::out_of_range);
  soa.resizeArrays(10);
  EXPECT_DOUBLE_EQ(soa.read<A::forceX>(9), 0.);
  soa.write<A::ownershipState>(9, autopas::OwnershipState::owned);
  soa.pop_back();
  EXPECT_EQ(soa.begin<A::ownershipState>()[9], autopas::OwnershipState::dummy);
  EXPECT_EQ(soa.size(), 9);
  soa.clear();
  EXPECT_EQ(soa.size(), 0);
}

TEST_F(SoATest, paddingCoversActiveSimdWidth) {
  using A = autopas::ParticleBaseFP64::AttributeNames;
  autopas::SoA<autopas::ParticleBaseFP64::SoAArraysType> soa;
  const auto lanes = hwy::HWY_NAMESPACE::Lanes(hwy::HWY_NAMESPACE::ScalableTag<int64_t>{});
  for (size_t size = 1; size <= 2 * lanes + 1; ++size) {
    soa.resizeArrays(size);
    EXPECT_EQ(soa.size(), size);
    EXPECT_TRUE((soa.constructView().hasPaddedTail<A::ownershipState, A::forceX>(lanes))) << size;
  }
}

TEST_F(SoATest, appendAndPushUseLogicalAttributeSizes) {
  autopas::SoA<soatype> soa;
  soa.push<0>(11);
  soa.push<0>(22);
  soa.push<1>(3.);
  EXPECT_FALSE((soa.constructView().hasPaddedTail<0, 1>(8)));
  soa.append(soa);
  EXPECT_EQ(soa.size(), 4);
  EXPECT_EQ(soa.read<0>(2), 11);
  EXPECT_EQ(soa.read<1>(1), 3.);
  EXPECT_THROW(soa.read<1>(2), std::out_of_range);
  soa.resizeArrays(4);
  soa.append(soa.constructView(1, 3));
  EXPECT_EQ(soa.size(), 6);
  EXPECT_EQ(soa.read<0>(4), 22);
  EXPECT_EQ(soa.read<0>(5), 11);
  autopas::SoA<soatype> selected;
  selected.append<1>(soa);
  EXPECT_EQ(selected.size(), 6);
  EXPECT_EQ(selected.read<0>(0), 0);
  EXPECT_EQ(selected.read<1>(0), 3.);
}
