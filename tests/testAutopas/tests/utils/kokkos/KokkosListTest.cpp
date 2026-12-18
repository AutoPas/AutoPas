/**
 * @file KokkosListTest.cpp
 * @author Luis Gall
 * @date 30.10.2026
 *
 * Currently covered methods of KokkosList: operator<useDeviceView>()(index), addParticle(Particle), resize(size),
 * syncAll<Space>(), modifyAll<Space>(), sync<Space, Attribute>(), modify<Space, Attribute>(), clear(), reset(),
 * convertTo<Space, useDeviceView>(DataLayoutOption)
 */

#ifdef AUTOPAS_ENABLE_KOKKOS

#include "KokkosListTest.h"

#include "KokkosTestUtils.h"

using namespace kokkosTestUtils;

namespace {

using List = autopas::utils::kokkos::KokkosList<TestParticleFP32>;

/**
 * Adds the particles with the indices [first, last) to the list.
 * @param list
 * @param first
 * @param last
 */
void addParticles(List &list, size_t first, size_t last) {
  for (size_t i = first; i < last; ++i) {
    list.addParticle(makeParticle(i));
  }
}

/**
 * Checks the raw device storage of the active data layout for the particles [0, numParticles).
 * The inactive data layout is not checked since only the active one is allocated.
 * @param list
 * @param numParticles
 */
void expectDeviceStorage(const List &list, size_t numParticles, float offset = 0.f) {
  if (list.getActiveDataLayout() == autopas::DataLayoutOption::soa) {
    kokkosTestUtils::expectDeviceStorage(list.getSoA(), numParticles, offset);
  } else {
    kokkosTestUtils::expectDeviceStorage(list.getAoS(), numParticles, offset);
  }
}

/**
 * Checks that the device views of the active data layout have the given extent.
 * The inactive data layout is not checked since only the active one is allocated.
 * @param list
 * @param extent
 */
void expectDeviceExtents(const List &list, size_t extent) {
  if (list.getActiveDataLayout() == autopas::DataLayoutOption::soa) {
    EXPECT_EQ(list.getSoA().template getView<Attr::id>().view_device().extent(0), extent);
    EXPECT_EQ(list.getSoA().template getView<Attr::ownershipState>().view_device().extent(0), extent);
  } else {
    EXPECT_EQ(list.getAoS().getView().view_device().extent(0), extent);
  }
}

/**
 * Adds a single particle to an empty list and checks it on the device.
 * @param layout
 */
void testAddParticleDevice(autopas::DataLayoutOption layout) {
  List list{layout, 0};

  addParticles(list, 0, 1);
  EXPECT_EQ(list.size(), 1u);
  EXPECT_EQ(list.getCapacity(), 2u);

  // addParticle() already handles the host side, so only the sync to the device is left to do.
  list.syncAll<DeviceExecSpace>();

  expectDeviceStorage(list, 1);
  EXPECT_EQ(countDeviceMismatches(list, 0, 1), 0);
}

/**
 * Adds more particles than fit into the initial capacity, which reallocates the views several times.
 * @param layout
 */
void testAddParticleGrowthDevice(autopas::DataLayoutOption layout) {
  List list{layout, 0};

  addParticles(list, 0, 5);
  EXPECT_EQ(list.size(), 5u);
  EXPECT_EQ(list.getCapacity(), 8u);

  list.syncAll<DeviceExecSpace>();

  expectDeviceExtents(list, 8);
  expectDeviceStorage(list, 5);
  EXPECT_EQ(countDeviceMismatches(list, 0, 5), 0);
}

/**
 * Shrinks a filled list and checks that the remaining particles are still correct on the device.
 * DualView::resize() takes a different code path depending on which side holds the newest data, so both are tested.
 * @param layout
 * @param syncBeforeResize If true the device is up to date before the resize, otherwise the host holds the newest data.
 */
void testResizeFilledDevice(autopas::DataLayoutOption layout, bool syncBeforeResize) {
  List list{layout, 16};
  addParticles(list, 0, 8);

  if (syncBeforeResize) {
    list.syncAll<DeviceExecSpace>();
  }

  list.resize(8);
  list.syncAll<DeviceExecSpace>();

  EXPECT_EQ(list.size(), 8);
  EXPECT_EQ(list.getCapacity(), 8);
  expectDeviceExtents(list, 8);
  expectDeviceStorage(list, 8);
  EXPECT_EQ(countDeviceMismatches(list, 0, 8), 0);
}

/**
 * Modifies particles on the device, then adds a particle on the host which forces the views to grow.
 * The modifications and the new particle have to be available on both sides afterwards.
 * @param layout
 */
void testDeviceRoundTrip(autopas::DataLayoutOption layout) {
  const float offset = 1000.f;

  List list{layout, 0};
  addParticles(list, 0, 2);
  EXPECT_EQ(list.getCapacity(), 2u);

  // The device has to be up to date before it may be marked as modified. Otherwise, DualView::modify() aborts.
  list.syncAll<DeviceExecSpace>();
  overwriteOnDevice(list, 2, offset);
  list.modifyAll<DeviceExecSpace>();
  expectDeviceStorage(list, 2, offset);
  EXPECT_EQ(countDeviceMismatches(list, 0, 2., offset), 0);

  // addParticle() syncs the modifications back to the host before writing to it.
  addParticles(list, 2, 3);
  EXPECT_EQ(list.size(), 3u);
  EXPECT_EQ(list.getCapacity(), 4u);

  expectOnHost(list, 0, offset);
  expectOnHost(list, 1, offset);
  expectOnHost(list, 2);

  list.syncAll<DeviceExecSpace>();

  EXPECT_EQ(countDeviceMismatches(list, 0, 2, offset), 0);
  EXPECT_EQ(countDeviceMismatches(list, 2, 3), 0);
}

/**
 * Clears a filled list on the host and checks that the capacity and the allocations are kept while the contents are
 * logically gone. Refills the list afterwards, reusing the existing capacity.
 * @param layout
 */
void testClearHost(autopas::DataLayoutOption layout) {
  List list{layout, 4};
  addParticles(list, 0, 3);
  ASSERT_EQ(list.size(), 3u);
  ASSERT_EQ(list.getCapacity(), 4u);

  list.clear();

  EXPECT_EQ(list.size(), 0u);
  EXPECT_EQ(list.getCapacity(), 4u);
  // clear() must not deallocate anything.
  expectDeviceExtents(list, 4);

  // The list has to be usable afterwards, reusing the existing capacity.
  addParticles(list, 0, 2);
  EXPECT_EQ(list.size(), 2u);
  EXPECT_EQ(list.getCapacity(), 4u);

  expectOnHost(list, 0);
  expectOnHost(list, 1);
}

/**
 * Clears a list whose device side was modified with stale data. The following addParticle() syncs this stale data to
 * the host before overwriting the slots it reuses, so no stale data may leak into the list's contents.
 * @param layout
 */
void testClearAfterDeviceModification(autopas::DataLayoutOption layout) {
  const float offset = 1000.f;

  List list{layout, 0};
  addParticles(list, 0, 2);

  // The device has to be up to date before it may be marked as modified. Otherwise, DualView::modify() aborts.
  list.syncAll<DeviceExecSpace>();
  overwriteOnDevice(list, 2, offset);
  list.modifyAll<DeviceExecSpace>();

  list.clear();

  addParticles(list, 0, 1);
  EXPECT_EQ(list.size(), 1u);
  EXPECT_EQ(list.getCapacity(), 2u);

  // Slot 0 was overwritten, so it must not hold the device's stale data.
  expectOnHost(list, 0);

  list.syncAll<DeviceExecSpace>();

  expectDeviceStorage(list, 1);
  EXPECT_EQ(countDeviceMismatches(list, 0, 1), 0);
}

/**
 * Resets a filled list and checks that all views of the active data layout are deallocated and the list is usable
 * afterwards.
 * @param layout
 */
void testResetHost(autopas::DataLayoutOption layout) {
  List list{layout, 4};
  addParticles(list, 0, 3);
  ASSERT_EQ(list.size(), 3u);
  ASSERT_EQ(list.getCapacity(), 4u);

  list.reset();

  EXPECT_EQ(list.size(), 0u);
  EXPECT_EQ(list.getCapacity(), 0u);
  expectDeviceExtents(list, 0);

  // The list has to be usable afterwards, starting with an empty capacity.
  addParticles(list, 0, 2);
  EXPECT_EQ(list.size(), 2u);
  EXPECT_EQ(list.getCapacity(), 2u);

  expectOnHost(list, 0);
  expectOnHost(list, 1);

  list.syncAll<DeviceExecSpace>();

  expectDeviceStorage(list, 2);
  EXPECT_EQ(countDeviceMismatches(list, 0, 2), 0);
}

/**
 * Resets a list that was filled and synced to the device. Afterwards, the list is refilled and synced to the device
 * again, which exercises the DualView's growth code path on both sides.
 * @param layout
 */
void testResetDevice(autopas::DataLayoutOption layout) {
  List list{layout, 2};
  addParticles(list, 0, 2);
  list.syncAll<DeviceExecSpace>();
  ASSERT_EQ(list.size(), 2u);

  list.reset();

  EXPECT_EQ(list.size(), 0u);
  EXPECT_EQ(list.getCapacity(), 0u);
  expectDeviceExtents(list, 0);

  addParticles(list, 0, 3);
  EXPECT_EQ(list.size(), 3u);
  EXPECT_EQ(list.getCapacity(), 4u);

  list.syncAll<DeviceExecSpace>();

  expectDeviceExtents(list, 4);
  expectDeviceStorage(list, 3);
  EXPECT_EQ(countDeviceMismatches(list, 0, 3), 0);
}

/**
 * Verifies that syncAll() and modifyAll() only touch the currently active data layout. The inactive layout is never
 * allocated nor written by any operation of KokkosList, so it has to stay unflagged: marking it as modified would leave
 * a stale flag that no sync can ever clear, which would break any future layout conversion.
 * @param layout
 */
void testSyncAndModifyAllOnlyActiveLayout(autopas::DataLayoutOption layout) {
  if constexpr (hostAndDeviceShareMemory) {
    GTEST_SKIP() << "Host and device share memory, so DualView sync flags are no-ops.";
  }

  List list{layout, 0};
  addParticles(list, 0, 3);

  // addParticle() internally calls syncAll<Host>() and modifyAll<Host>(), which must only affect the active layout.
  // Otherwise, the inactive layout would carry a modified flag although it was never written.
  if (layout == autopas::DataLayoutOption::soa) {
    EXPECT_EQ(list.getAoS().getView().extent(0), 0);
    EXPECT_FALSE(list.getAoS().getView().need_sync_device());
    EXPECT_FALSE(list.getAoS().getView().need_sync_host());
  } else {
    EXPECT_EQ(list.getSoA().template getView<Attr::id>().extent(0), 0);
    EXPECT_FALSE(list.getSoA().template getView<Attr::id>().need_sync_device());
    EXPECT_FALSE(list.getSoA().template getView<Attr::id>().need_sync_host());
  }

  list.syncAll<DeviceExecSpace>();

  // The active layout is synced correctly ...
  expectDeviceStorage(list, 3);
  EXPECT_EQ(countDeviceMismatches(list, 0, 3), 0);

  // ... while the inactive layout still carries no sync flags.
  if (layout == autopas::DataLayoutOption::soa) {
    EXPECT_FALSE(list.getAoS().getView().need_sync_device());
    EXPECT_FALSE(list.getAoS().getView().need_sync_host());
  } else {
    EXPECT_FALSE(list.getSoA().template getView<Attr::id>().need_sync_device());
    EXPECT_FALSE(list.getSoA().template getView<Attr::id>().need_sync_host());
  }
}

/**
 * Adds a particle by reference from the list's own AoS host storage while the list has to reallocate
 * (_size == _capacity). The aliased particle is copied before resize() reallocates the storage, so its values survive.
 * @param deviceNewest If true, all particles are first overwritten on the device. The host storage - and therefore p -
 *                     is then outdated, so addParticle() has to sync the device data to the host before creating the
 *                     copy. Otherwise, the outdated values would be inserted for the new particle.
 */
void testAddParticleAliasingAoSOnResize(bool deviceNewest) {
  const float offset = 1000.f;
  const float storedOffset = deviceNewest ? offset : 0.f;

  List list{autopas::DataLayoutOption::aos, 2};
  addParticles(list, 0, 2);
  ASSERT_EQ(list.size(), 2u);
  ASSERT_EQ(list.getCapacity(), 2u);

  if (deviceNewest) {
    // The device has to be up to date before it may be marked as modified. Otherwise, DualView::modify() aborts.
    list.syncAll<DeviceExecSpace>();
    overwriteOnDevice(list, 2, offset);
    list.modifyAll<DeviceExecSpace>();

    if constexpr (!hostAndDeviceShareMemory) {
      // The precondition of this test case: the aliased particle is outdated on the host.
      ASSERT_TRUE(list.getAoS().getView().need_sync_host());
    }
  }

  // p aliases _aos host storage, which resize() reallocates before copying p into slot 2.
  list.addParticle(list.getAoS().getView().view_host()(0));

  EXPECT_EQ(list.size(), 3u);
  EXPECT_EQ(list.getCapacity(), 4u);

  expectOnHost(list, 0, storedOffset);
  expectOnHost(list, 1, storedOffset);

  const auto expected = expectedAt(0, storedOffset);
  EXPECT_EQ((list.operator()<Attr::id, false>(2)), expected.id);
  EXPECT_EQ((list.operator()<Attr::posX, false>(2)), expected.x);
  EXPECT_EQ((list.operator()<Attr::posY, false>(2)), expected.y);
  EXPECT_EQ((list.operator()<Attr::posZ, false>(2)), expected.z);
  EXPECT_EQ((list.operator()<Attr::velX, false>(2)), expected.vx);
  EXPECT_EQ((list.operator()<Attr::velY, false>(2)), expected.vy);
  EXPECT_EQ((list.operator()<Attr::velZ, false>(2)), expected.vz);
  EXPECT_EQ((list.operator()<Attr::forceX, false>(2)), expected.fx);
  EXPECT_EQ((list.operator()<Attr::forceY, false>(2)), expected.fy);
  EXPECT_EQ((list.operator()<Attr::forceZ, false>(2)), expected.fz);
  EXPECT_EQ((list.operator()<Attr::ownershipState, false>(2)), expected.state);

  // The inserted particle is a copy of the aliased particle, so it has to hold the values of particle 0 on the device.
  list.syncAll<DeviceExecSpace>();
  expectDeviceStorage(list, 2, storedOffset);
  EXPECT_EQ(countDeviceMismatches(list, 0, 2, storedOffset), 0);

  const auto deviceParticles =
      Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace{}, list.getAoS().getView().view_device());
  const auto expectedInserted = expectedAt(0, storedOffset);
  EXPECT_EQ(deviceParticles(2).operator()<Attr::id>(), expectedInserted.id);
  EXPECT_EQ(deviceParticles(2).operator()<Attr::posX>(), expectedInserted.x);
  EXPECT_EQ(deviceParticles(2).operator()<Attr::posY>(), expectedInserted.y);
  EXPECT_EQ(deviceParticles(2).operator()<Attr::posZ>(), expectedInserted.z);
  EXPECT_EQ(deviceParticles(2).operator()<Attr::velX>(), expectedInserted.vx);
  EXPECT_EQ(deviceParticles(2).operator()<Attr::velY>(), expectedInserted.vy);
  EXPECT_EQ(deviceParticles(2).operator()<Attr::velZ>(), expectedInserted.vz);
  EXPECT_EQ(deviceParticles(2).operator()<Attr::forceX>(), expectedInserted.fx);
  EXPECT_EQ(deviceParticles(2).operator()<Attr::forceY>(), expectedInserted.fy);
  EXPECT_EQ(deviceParticles(2).operator()<Attr::forceZ>(), expectedInserted.fz);
  EXPECT_EQ(deviceParticles(2).operator()<Attr::ownershipState>(), expectedInserted.state);
}

/**
 * Converts a filled list from one data layout to the other and checks that all particles survive the conversion on
 * the device and on the host. The list's capacity is larger than its size, so the conversion's resize of the target
 * layout is observable: the target is resized to the capacity, which is kept.
 * @param from Data layout the list starts with.
 * @param to Data layout to convert to.
 */
void testConvertFilledDevice(autopas::DataLayoutOption from, autopas::DataLayoutOption to) {
  List list{from, 8};
  addParticles(list, 0, 4);
  ASSERT_EQ(list.size(), 4u);
  ASSERT_EQ(list.getCapacity(), 8u);

  list.syncAll<DeviceExecSpace>();

  list.convertTo<DeviceExecSpace>(to);

  EXPECT_EQ(list.getActiveDataLayout(), to);
  // The target layout is resized to the capacity, so the capacity is preserved across the conversion. Only the
  // particles [0, size) are converted; the slots [size, capacity) are uninitialized.
  EXPECT_EQ(list.getCapacity(), 8u);
  expectDeviceExtents(list, 8);

  expectDeviceStorage(list, 4);
  EXPECT_EQ(countDeviceMismatches(list, 0, 4), 0);

  list.syncAll<HostExecSpace>();
  for (size_t i = 0; i < 4; ++i) {
    expectOnHost(list, i);
  }
}

/**
 * Converts a list whose device side holds the newest data. The conversion has to pick up the device modifications
 * via its pre-conversion syncs, otherwise the stale host values would be converted.
 * @param from Data layout the list starts with.
 * @param to Data layout to convert to.
 */
void testConvertDeviceNewest(autopas::DataLayoutOption from, autopas::DataLayoutOption to) {
  const float offset = 1000.f;

  List list{from, 4};
  addParticles(list, 0, 4);

  // The device has to be up to date before it may be marked as modified. Otherwise, DualView::modify() aborts.
  list.syncAll<DeviceExecSpace>();
  overwriteOnDevice(list, 4, offset);
  list.modifyAll<DeviceExecSpace>();

  list.convertTo<DeviceExecSpace>(to);

  EXPECT_EQ(list.getActiveDataLayout(), to);

  expectDeviceStorage(list, 4, offset);
  EXPECT_EQ(countDeviceMismatches(list, 0, 4, offset), 0);

  list.syncAll<HostExecSpace>();
  for (size_t i = 0; i < 4; ++i) {
    expectOnHost(list, i, offset);
  }
}

/**
 * Converts a list on the host with useDeviceView = false, so the conversion kernel reads and writes the host views.
 * @param from Data layout the list starts with.
 * @param to Data layout to convert to.
 * @param deviceNewest If true, all particles are first overwritten on the device, so the pre-conversion sync has to
 *                     pull the device data to the host before the conversion kernel reads it.
 */
void testConvertHostSide(autopas::DataLayoutOption from, autopas::DataLayoutOption to, bool deviceNewest) {
  const float offset = 1000.f;
  const float storedOffset = deviceNewest ? offset : 0.f;

  List list{from, 4};
  addParticles(list, 0, 4);

  if (deviceNewest) {
    // The device has to be up to date before it may be marked as modified. Otherwise, DualView::modify() aborts.
    list.syncAll<DeviceExecSpace>();
    overwriteOnDevice(list, 4, offset);
    list.modifyAll<DeviceExecSpace>();
  }

  list.convertTo<HostExecSpace, false>(to);

  EXPECT_EQ(list.getActiveDataLayout(), to);

  for (size_t i = 0; i < 4; ++i) {
    expectOnHost(list, i, storedOffset);
  }

  list.syncAll<DeviceExecSpace>();
  expectDeviceStorage(list, 4, storedOffset);
  EXPECT_EQ(countDeviceMismatches(list, 0, 4, storedOffset), 0);
}

/**
 * Converts a list to the other layout and back again, checking the data after each hop. Between the conversions,
 * particles are added, which grow the newly active layout.
 * @param first Data layout the list starts with.
 * @param second Data layout of the first conversion.
 */
void testConvertRoundTrip(autopas::DataLayoutOption first, autopas::DataLayoutOption second) {
  List list{first, 4};
  addParticles(list, 0, 4);
  list.syncAll<DeviceExecSpace>();

  list.convertTo<DeviceExecSpace>(second);
  EXPECT_EQ(list.getActiveDataLayout(), second);
  expectDeviceStorage(list, 4);
  EXPECT_EQ(countDeviceMismatches(list, 0, 4), 0);

  // The list has to be usable afterwards: addParticle() grows the newly active layout.
  addParticles(list, 4, 6);
  EXPECT_EQ(list.size(), 6u);

  list.syncAll<DeviceExecSpace>();
  expectDeviceStorage(list, 6);
  EXPECT_EQ(countDeviceMismatches(list, 0, 6), 0);

  list.convertTo<DeviceExecSpace>(first);
  EXPECT_EQ(list.getActiveDataLayout(), first);
  expectDeviceStorage(list, 6);
  EXPECT_EQ(countDeviceMismatches(list, 0, 6), 0);
}

/**
 * Checks the DualView sync flags after a conversion. The new active layout has to be marked as modified on the device,
 * so that exactly one sync to the host picks up the converted data. The old layout was only read, so it must not carry
 * any flags: a stale flag would be cleared by a sync that never happens or would trigger spurious syncs.
 * @param from Data layout the list starts with.
 * @param to Data layout to convert to.
 */
void testConvertFlags(autopas::DataLayoutOption from, autopas::DataLayoutOption to) {
  if constexpr (hostAndDeviceShareMemory) {
    GTEST_SKIP() << "Host and device share memory, so DualView sync flags are no-ops.";
  }

  List list{from, 4};
  addParticles(list, 0, 4);
  list.syncAll<DeviceExecSpace>();

  list.convertTo<DeviceExecSpace>(to);

  // The new active layout was written on the device, so it is modified on the device.
  if (to == autopas::DataLayoutOption::soa) {
    EXPECT_TRUE(list.getSoA().template getView<Attr::id>().need_sync_host());
    EXPECT_FALSE(list.getSoA().template getView<Attr::id>().need_sync_device());
  } else {
    EXPECT_TRUE(list.getAoS().getView().need_sync_host());
    EXPECT_FALSE(list.getAoS().getView().need_sync_device());
  }

  // The old layout was only read during the conversion, so it must not carry any flags.
  if (from == autopas::DataLayoutOption::soa) {
    EXPECT_FALSE(list.getSoA().template getView<Attr::id>().need_sync_host());
    EXPECT_FALSE(list.getSoA().template getView<Attr::id>().need_sync_device());
  } else {
    EXPECT_FALSE(list.getAoS().getView().need_sync_host());
    EXPECT_FALSE(list.getAoS().getView().need_sync_device());
  }

  // Exactly one sync to the host has to clear all flags of the new active layout.
  list.syncAll<HostExecSpace>();

  if (to == autopas::DataLayoutOption::soa) {
    EXPECT_FALSE(list.getSoA().template getView<Attr::id>().need_sync_host());
    EXPECT_FALSE(list.getSoA().template getView<Attr::id>().need_sync_device());
  } else {
    EXPECT_FALSE(list.getAoS().getView().need_sync_host());
    EXPECT_FALSE(list.getAoS().getView().need_sync_device());
  }
}

}  // namespace

/**
 * Tests if the initialization of an empty KokkosList works with the default constructor
 */
TEST_F(KokkosListTest, testInitialization) { List kokkosList{}; }

/**
 * Tests if the initialization of a allocated KokkosList works with the custom constructor
 */
TEST_F(KokkosListTest, testConstructor) {
  List kokkosList{autopas::DataLayoutOption::soa, 42};

  auto activeLayout = kokkosList.getActiveDataLayout();
  auto size = kokkosList.size();
  auto capacity = kokkosList.getCapacity();

  EXPECT_EQ(activeLayout, autopas::DataLayoutOption::soa);
  EXPECT_EQ(size, 0);
  EXPECT_EQ(capacity, 42);
  expectDeviceExtents(kokkosList, 42);

  // Only the active data layout is allocated.
  auto soa = kokkosList.getSoA();
  auto aos = kokkosList.getAoS();
  EXPECT_EQ(soa.getView<Attr::id>().extent(0), 42);
  EXPECT_EQ(aos.getView().extent(0), 0);
}

/**
 * A default-constructed DataLayoutOption is invalid. The constructor's resize() has to reject it instead of silently
 * allocating nothing.
 */
TEST_F(KokkosListTest, testConstructorInvalidLayout) {
  // Other tests change the global behavior, so make sure that exceptions are thrown.
  autopas::utils::ExceptionHandler::setBehavior(autopas::utils::ExceptionBehavior::throwException);

  EXPECT_THROW((List{autopas::DataLayoutOption{}, 4}), autopas::utils::ExceptionHandler::AutoPasException);
}

/**
 * Tests multiple resize cases, e.g. increasing or decreasing size for an empty KokkosList
 */
TEST_F(KokkosListTest, testResizeEmpty) {
  List kokkosList{autopas::DataLayoutOption::soa, 42};

  // Case 1: downsize the list
  kokkosList.resize(16);

  auto sizeA = kokkosList.size();
  auto capacityA = kokkosList.getCapacity();

  EXPECT_EQ(sizeA, 0);
  EXPECT_EQ(capacityA, 16);
  expectDeviceExtents(kokkosList, 16);

  // Case 2: increase size of the list
  kokkosList.resize(32);

  auto sizeB = kokkosList.size();
  auto capacityB = kokkosList.getCapacity();

  EXPECT_EQ(sizeB, 0);
  EXPECT_EQ(capacityB, 32);
  expectDeviceExtents(kokkosList, 32);
}

/**
 * Tests multiple resize cases, e.g. increasing or decreasing size for a filled KokkosList and if the stored data
 * survives the resize
 */
TEST_F(KokkosListTest, testResizeFilled) {
  List kokkosList{autopas::DataLayoutOption::soa, 16};

  addParticles(kokkosList, 0, 8);

  size_t sizeA = kokkosList.size();
  size_t capacityA = kokkosList.getCapacity();
  EXPECT_EQ(sizeA, 8);
  EXPECT_EQ(capacityA, 16);
  expectDeviceExtents(kokkosList, 16);

  kokkosList.resize(8);
  kokkosList.syncAll<DeviceExecSpace>();
  expectDeviceStorage(kokkosList, 8);
  EXPECT_EQ(countDeviceMismatches(kokkosList, 0, 8), 0);

  size_t sizeB = kokkosList.size();
  size_t capacityB = kokkosList.getCapacity();
  EXPECT_EQ(sizeB, 8);
  EXPECT_EQ(capacityB, 8);
  expectDeviceExtents(kokkosList, 8);
}

/**
 * Tests multiple resize cases, e.g. increasing or decreasing size for an full KokkosList and if the stored data
 * survives the resize
 */
TEST_F(KokkosListTest, testResizeFull) {
  // The EXPECT_THROW below requires throwing behavior, which other tests may have changed globally.
  autopas::utils::ExceptionHandler::setBehavior(autopas::utils::ExceptionBehavior::throwException);

  List kokkosList{autopas::DataLayoutOption::soa, 8};

  addParticles(kokkosList, 0, 8);

  size_t sizeA = kokkosList.size();
  size_t capacityA = kokkosList.getCapacity();
  EXPECT_EQ(sizeA, 8);
  EXPECT_EQ(capacityA, 8);
  expectDeviceExtents(kokkosList, 8);

  EXPECT_THROW(kokkosList.resize(4), autopas::utils::ExceptionHandler::AutoPasException);
}

/**
 * Tests if a particle is correctly added to the KokkosList on the Host with SoA as the active storage format
 */
TEST_F(KokkosListTest, testAddParticleSoAHost) {
  List kokkosList{autopas::DataLayoutOption::soa, 0};

  TestParticleFP32 particle{};

  signed int id = 42;
  const std::array<float, 3> position{1.f, 2.f, 3.f};
  const std::array<float, 3> force{0.5f, 0.4f, 0.3f};
  const std::array<float, 3> velocity{0.123f, 0.456f, 0.789f};
  autopas::OwnershipState ownershipState{autopas::OwnershipState::halo};

  particle.setID(id);
  particle.setR(position);
  particle.setF(force);
  particle.setV(velocity);
  particle.setOwnershipState(ownershipState);

  // Adding a particle into an empty KokkosStorage object should increase the size
  kokkosList.addParticle(particle);

  size_t sizeA = kokkosList.size();
  size_t capacityA = kokkosList.getCapacity();

  EXPECT_EQ(sizeA, 1);
  EXPECT_EQ(capacityA, 2);

  // Test if the stored particle is correctly added to the SoA views of the storage object
  auto soa = kokkosList.getSoA();

  auto storedIdSoA = soa.template operator()<TestParticleFP32::AttributeNames::id, false>(0);
  auto storedXSoA = soa.template operator()<TestParticleFP32::AttributeNames::posX, false>(0);
  auto storedYSoA = soa.template operator()<TestParticleFP32::AttributeNames::posY, false>(0);
  auto storedZSoA = soa.template operator()<TestParticleFP32::AttributeNames::posZ, false>(0);
  auto storedVxSoA = soa.template operator()<TestParticleFP32::AttributeNames::velX, false>(0);
  auto storedVySoA = soa.template operator()<TestParticleFP32::AttributeNames::velY, false>(0);
  auto storedVzSoA = soa.template operator()<TestParticleFP32::AttributeNames::velZ, false>(0);
  auto storedFxSoA = soa.template operator()<TestParticleFP32::AttributeNames::forceX, false>(0);
  auto storedFySoA = soa.template operator()<TestParticleFP32::AttributeNames::forceY, false>(0);
  auto storedFzSoA = soa.template operator()<TestParticleFP32::AttributeNames::forceZ, false>(0);
  auto storedStateSoA = soa.template operator()<TestParticleFP32::AttributeNames::ownershipState, false>(0);

  EXPECT_EQ(storedIdSoA, id);
  EXPECT_EQ(storedXSoA, position[0]);
  EXPECT_EQ(storedYSoA, position[1]);
  EXPECT_EQ(storedZSoA, position[2]);
  EXPECT_EQ(storedVxSoA, velocity[0]);
  EXPECT_EQ(storedVySoA, velocity[1]);
  EXPECT_EQ(storedVzSoA, velocity[2]);
  EXPECT_EQ(storedFxSoA, force[0]);
  EXPECT_EQ(storedFySoA, force[1]);
  EXPECT_EQ(storedFzSoA, force[2]);
  EXPECT_EQ(storedStateSoA, ownershipState);

  // Test if the view's operator() correctly accesses the right particle data
  auto storedIdList = kokkosList.template operator()<TestParticleFP32::AttributeNames::id, false>(0);
  auto storedXList = kokkosList.template operator()<TestParticleFP32::AttributeNames::posX, false>(0);
  auto storedYList = kokkosList.template operator()<TestParticleFP32::AttributeNames::posY, false>(0);
  auto storedZList = kokkosList.template operator()<TestParticleFP32::AttributeNames::posZ, false>(0);
  auto storedVxList = kokkosList.template operator()<TestParticleFP32::AttributeNames::velX, false>(0);
  auto storedVyList = kokkosList.template operator()<TestParticleFP32::AttributeNames::velY, false>(0);
  auto storedVzList = kokkosList.template operator()<TestParticleFP32::AttributeNames::velZ, false>(0);
  auto storedFxList = kokkosList.template operator()<TestParticleFP32::AttributeNames::forceX, false>(0);
  auto storedFyList = kokkosList.template operator()<TestParticleFP32::AttributeNames::forceY, false>(0);
  auto storedFzList = kokkosList.template operator()<TestParticleFP32::AttributeNames::forceZ, false>(0);
  auto storedStateList = kokkosList.template operator()<TestParticleFP32::AttributeNames::ownershipState, false>(0);

  EXPECT_EQ(storedIdList, id);
  EXPECT_EQ(storedXList, position[0]);
  EXPECT_EQ(storedYList, position[1]);
  EXPECT_EQ(storedZList, position[2]);
  EXPECT_EQ(storedVxList, velocity[0]);
  EXPECT_EQ(storedVyList, velocity[1]);
  EXPECT_EQ(storedVzList, velocity[2]);
  EXPECT_EQ(storedFxList, force[0]);
  EXPECT_EQ(storedFyList, force[1]);
  EXPECT_EQ(storedFzList, force[2]);
  EXPECT_EQ(storedStateList, ownershipState);
}

/**
 * Tests if a particle is correctly added to the KokkosList on the Host with AoS as the active storage format
 */
TEST_F(KokkosListTest, testAddParticleAoSHost) {
  List kokkosList{autopas::DataLayoutOption::aos, 0};

  TestParticleFP32 particle{};

  signed int id = 42;
  const std::array<float, 3> position{1.f, 2.f, 3.f};
  const std::array<float, 3> force{0.5f, 0.4f, 0.3f};
  const std::array<float, 3> velocity{0.123f, 0.456f, 0.789f};
  autopas::OwnershipState ownershipState{autopas::OwnershipState::halo};

  particle.setID(id);
  particle.setR(position);
  particle.setF(force);
  particle.setV(velocity);
  particle.setOwnershipState(ownershipState);

  // Adding a particle into an empty KokkosStorage object should increase the size
  kokkosList.addParticle(particle);

  size_t sizeA = kokkosList.size();
  size_t capacityA = kokkosList.getCapacity();

  EXPECT_EQ(sizeA, 1);
  EXPECT_EQ(capacityA, 2);

  // Test if the stored particle is correctly added to the SoA views of the storage object
  auto aos = kokkosList.getAoS();

  auto storedIdAoS = aos.template operator()<TestParticleFP32::AttributeNames::id, false>(0);
  auto storedXAoS = aos.template operator()<TestParticleFP32::AttributeNames::posX, false>(0);
  auto storedYAoS = aos.template operator()<TestParticleFP32::AttributeNames::posY, false>(0);
  auto storedZAoS = aos.template operator()<TestParticleFP32::AttributeNames::posZ, false>(0);
  auto storedVxAoS = aos.template operator()<TestParticleFP32::AttributeNames::velX, false>(0);
  auto storedVyAoS = aos.template operator()<TestParticleFP32::AttributeNames::velY, false>(0);
  auto storedVzAoS = aos.template operator()<TestParticleFP32::AttributeNames::velZ, false>(0);
  auto storedFxAoS = aos.template operator()<TestParticleFP32::AttributeNames::forceX, false>(0);
  auto storedFyAoS = aos.template operator()<TestParticleFP32::AttributeNames::forceY, false>(0);
  auto storedFzAoS = aos.template operator()<TestParticleFP32::AttributeNames::forceZ, false>(0);
  auto storedStateAoS = aos.template operator()<TestParticleFP32::AttributeNames::ownershipState, false>(0);

  EXPECT_EQ(storedIdAoS, id);
  EXPECT_EQ(storedXAoS, position[0]);
  EXPECT_EQ(storedYAoS, position[1]);
  EXPECT_EQ(storedZAoS, position[2]);
  EXPECT_EQ(storedVxAoS, velocity[0]);
  EXPECT_EQ(storedVyAoS, velocity[1]);
  EXPECT_EQ(storedVzAoS, velocity[2]);
  EXPECT_EQ(storedFxAoS, force[0]);
  EXPECT_EQ(storedFyAoS, force[1]);
  EXPECT_EQ(storedFzAoS, force[2]);
  EXPECT_EQ(storedStateAoS, ownershipState);

  // Test if the view's operator() correctly accesses the right particle data
  auto storedIdList = kokkosList.template operator()<TestParticleFP32::AttributeNames::id, false>(0);
  auto storedXList = kokkosList.template operator()<TestParticleFP32::AttributeNames::posX, false>(0);
  auto storedYList = kokkosList.template operator()<TestParticleFP32::AttributeNames::posY, false>(0);
  auto storedZList = kokkosList.template operator()<TestParticleFP32::AttributeNames::posZ, false>(0);
  auto storedVxList = kokkosList.template operator()<TestParticleFP32::AttributeNames::velX, false>(0);
  auto storedVyList = kokkosList.template operator()<TestParticleFP32::AttributeNames::velY, false>(0);
  auto storedVzList = kokkosList.template operator()<TestParticleFP32::AttributeNames::velZ, false>(0);
  auto storedFxList = kokkosList.template operator()<TestParticleFP32::AttributeNames::forceX, false>(0);
  auto storedFyList = kokkosList.template operator()<TestParticleFP32::AttributeNames::forceY, false>(0);
  auto storedFzList = kokkosList.template operator()<TestParticleFP32::AttributeNames::forceZ, false>(0);
  auto storedStateList = kokkosList.template operator()<TestParticleFP32::AttributeNames::ownershipState, false>(0);

  EXPECT_EQ(storedIdList, id);
  EXPECT_EQ(storedXList, position[0]);
  EXPECT_EQ(storedYList, position[1]);
  EXPECT_EQ(storedZList, position[2]);
  EXPECT_EQ(storedVxList, velocity[0]);
  EXPECT_EQ(storedVyList, velocity[1]);
  EXPECT_EQ(storedVzList, velocity[2]);
  EXPECT_EQ(storedFxList, force[0]);
  EXPECT_EQ(storedFyList, force[1]);
  EXPECT_EQ(storedFzList, force[2]);
  EXPECT_EQ(storedStateList, ownershipState);
}

/**
 * Tests if the sync<Attribute>() function only syncs the respective attribute and no other Views
 */
TEST_F(KokkosListTest, testPerAttributeSyncSoA) {
  if constexpr (hostAndDeviceShareMemory) {
    GTEST_SKIP() << "Host and device share memory, so DualView sync flags are no-ops.";
  }

  const float newValue = -1.f;
  List list{autopas::DataLayoutOption::soa, 0};
  addParticles(list, 0, 2);

  list.syncAll<DeviceExecSpace>();

  // Both attributes change on the device, but only posX is marked as modified.
  writePositionsXYOnDevice(list, 2, newValue);
  list.modify<DeviceExecSpace, Attr::posX>();

  EXPECT_TRUE(list.getSoA().getView<Attr::posX>().need_sync_host());
  EXPECT_FALSE(list.getSoA().getView<Attr::posY>().need_sync_host());

  list.sync<HostExecSpace, Attr::posX>();

  EXPECT_FALSE(list.getSoA().getView<Attr::posX>().need_sync_host());

  for (size_t i = 0; i < 2; ++i) {
    SCOPED_TRACE("Particle " + std::to_string(i));
    EXPECT_EQ((list.operator()<Attr::posX, false>(i)), newValue);
    EXPECT_EQ((list.operator()<Attr::posY, false>(i)), expectedAt(i).y);
  }
}

/**
 * Adds particles to a default-constructed list. Its DualViews have no modified flags until the first resize, so the
 * first addParticle() has to mark the host as modified only after growing the views. Otherwise, the device is marked as
 * modified, and the next addParticle() overwrites the first particle on the host with uninitialized device memory.
 */
TEST_F(KokkosListTest, testAddParticleDefaultConstructedDevice) {
  List list{};

  addParticles(list, 0, 3);
  EXPECT_EQ(list.size(), 3u);
  EXPECT_EQ(list.getCapacity(), 4u);

  for (size_t i = 0; i < 3; ++i) {
    expectOnHost(list, i);
  }

  list.syncAll<DeviceExecSpace>();

  expectDeviceStorage(list, 3);
  EXPECT_EQ(countDeviceMismatches(list, 0, 3), 0);
}

/**
 * Tests that adding a particle by reference from the list's own AoS storage works even when addParticle() has to
 * reallocate (_size == _capacity).
 */
TEST_F(KokkosListTest, testAddParticleAliasingAoSOnResize) { testAddParticleAliasingAoSOnResize(false); }

/**
 * Same as testAddParticleAliasingAoSOnResize, but the device contains the most recent data. The host storage - which
 * the added particle aliases - is outdated, so addParticle() has to sync the device data to the host before copying
 * the particle. Otherwise, the outdated values would be inserted.
 */
TEST_F(KokkosListTest, testAddParticleAliasingAoSOnResizeDeviceNewest) { testAddParticleAliasingAoSOnResize(true); }

/* The following tests are described in the respective test functions in separate comments */

TEST_F(KokkosListTest, testResizeFilledSoADevice) {
  testResizeFilledDevice(autopas::DataLayoutOption::soa, true);
  testResizeFilledDevice(autopas::DataLayoutOption::soa, false);
}

TEST_F(KokkosListTest, testResizeFullAoSDevice) {
  testResizeFilledDevice(autopas::DataLayoutOption::aos, true);
  testResizeFilledDevice(autopas::DataLayoutOption::aos, false);
}

TEST_F(KokkosListTest, testAddParticleSoADevice) { testAddParticleDevice(autopas::DataLayoutOption::soa); }

TEST_F(KokkosListTest, testAddParticleAoSDevice) { testAddParticleDevice(autopas::DataLayoutOption::aos); }

TEST_F(KokkosListTest, testAddParticleGrowthSoADevice) { testAddParticleGrowthDevice(autopas::DataLayoutOption::soa); }

TEST_F(KokkosListTest, testAddParticleGrowthAoSDevice) { testAddParticleGrowthDevice(autopas::DataLayoutOption::aos); }

TEST_F(KokkosListTest, testDeviceRoundTripSoA) { testDeviceRoundTrip(autopas::DataLayoutOption::soa); }

TEST_F(KokkosListTest, testDeviceRoundTripAoS) { testDeviceRoundTrip(autopas::DataLayoutOption::aos); }

TEST_F(KokkosListTest, testSyncAndModifyAllOnlyActiveLayoutSoA) {
  testSyncAndModifyAllOnlyActiveLayout(autopas::DataLayoutOption::soa);
}

TEST_F(KokkosListTest, testSyncAndModifyAllOnlyActiveLayoutAoS) {
  testSyncAndModifyAllOnlyActiveLayout(autopas::DataLayoutOption::aos);
}

/**
 * Tests if clear() on an empty KokkosList keeps the capacity
 */
TEST_F(KokkosListTest, testClearEmpty) {
  List kokkosList{autopas::DataLayoutOption::soa, 8};

  kokkosList.clear();

  EXPECT_EQ(kokkosList.size(), 0u);
  EXPECT_EQ(kokkosList.getCapacity(), 8u);
  expectDeviceExtents(kokkosList, 8);
}

/**
 * Tests if clear() on a default-constructed KokkosList works
 */
TEST_F(KokkosListTest, testClearDefaultConstructed) {
  List kokkosList{};

  kokkosList.clear();

  EXPECT_EQ(kokkosList.size(), 0u);
  EXPECT_EQ(kokkosList.getCapacity(), 0u);
}

/**
 * Tests if clear() removes all particles on the host while keeping the capacity, for both data layouts
 */
TEST_F(KokkosListTest, testClearSoAHost) { testClearHost(autopas::DataLayoutOption::soa); }

TEST_F(KokkosListTest, testClearAoSHost) { testClearHost(autopas::DataLayoutOption::aos); }

/**
 * Tests if clear() also works when the device holds newer (stale) data, for both data layouts
 */
TEST_F(KokkosListTest, testClearAfterDeviceModificationSoA) {
  testClearAfterDeviceModification(autopas::DataLayoutOption::soa);
}

TEST_F(KokkosListTest, testClearAfterDeviceModificationAoS) {
  testClearAfterDeviceModification(autopas::DataLayoutOption::aos);
}

/**
 * Tests if reset() removes all particles and deallocates the views on the host, for both data layouts
 */
TEST_F(KokkosListTest, testResetSoAHost) { testResetHost(autopas::DataLayoutOption::soa); }

TEST_F(KokkosListTest, testResetAoSHost) { testResetHost(autopas::DataLayoutOption::aos); }

/**
 * Tests if reset() also works when the views were already synced to the device, for both data layouts
 */
TEST_F(KokkosListTest, testResetSoADevice) { testResetDevice(autopas::DataLayoutOption::soa); }

TEST_F(KokkosListTest, testResetAoSDevice) { testResetDevice(autopas::DataLayoutOption::aos); }

/* The following tests cover the conversion between the data layouts */

/**
 * Tests that convertTo() with the currently active data layout is a no-op: no data, size, or capacity changes.
 */
TEST_F(KokkosListTest, testConvertSameLayoutSoA) {
  List list{autopas::DataLayoutOption::soa, 4};
  addParticles(list, 0, 4);
  list.syncAll<DeviceExecSpace>();

  list.convertTo<DeviceExecSpace>(autopas::DataLayoutOption::soa);

  EXPECT_EQ(list.getActiveDataLayout(), autopas::DataLayoutOption::soa);
  EXPECT_EQ(list.size(), 4u);
  EXPECT_EQ(list.getCapacity(), 4u);
  expectDeviceStorage(list, 4);
  EXPECT_EQ(countDeviceMismatches(list, 0, 4), 0);
}

TEST_F(KokkosListTest, testConvertSameLayoutAoS) {
  List list{autopas::DataLayoutOption::aos, 4};
  addParticles(list, 0, 4);
  list.syncAll<DeviceExecSpace>();

  list.convertTo<DeviceExecSpace>(autopas::DataLayoutOption::aos);

  EXPECT_EQ(list.getActiveDataLayout(), autopas::DataLayoutOption::aos);
  EXPECT_EQ(list.size(), 4u);
  EXPECT_EQ(list.getCapacity(), 4u);
  expectDeviceStorage(list, 4);
  EXPECT_EQ(countDeviceMismatches(list, 0, 4), 0);
}

/**
 * Tests that a conversion from SoA to AoS transfers all particles to the device views of the AoS layout.
 */
TEST_F(KokkosListTest, testConvertSoAToAoSDevice) {
  testConvertFilledDevice(autopas::DataLayoutOption::soa, autopas::DataLayoutOption::aos);
}

/**
 * Tests that a conversion from AoS to SoA transfers all particles to the device views of the SoA layout.
 */
TEST_F(KokkosListTest, testConvertAoSToSoADevice) {
  testConvertFilledDevice(autopas::DataLayoutOption::aos, autopas::DataLayoutOption::soa);
}

/**
 * Tests that a conversion picks up modifications that were only made on the device, for both directions. Otherwise,
 * the stale host values would be converted.
 */
TEST_F(KokkosListTest, testConvertSoAToAoSDeviceNewest) {
  testConvertDeviceNewest(autopas::DataLayoutOption::soa, autopas::DataLayoutOption::aos);
}

TEST_F(KokkosListTest, testConvertAoSToSoADeviceNewest) {
  testConvertDeviceNewest(autopas::DataLayoutOption::aos, autopas::DataLayoutOption::soa);
}

/**
 * Tests a host-side conversion with useDeviceView = false, for both directions.
 */
TEST_F(KokkosListTest, testConvertSoAToAoSHost) {
  testConvertHostSide(autopas::DataLayoutOption::soa, autopas::DataLayoutOption::aos, false);
}

TEST_F(KokkosListTest, testConvertAoSToSoAHost) {
  testConvertHostSide(autopas::DataLayoutOption::aos, autopas::DataLayoutOption::soa, false);
}

/**
 * Same as the host-side conversions above, but the device holds the newest data, which the pre-conversion sync has to
 * pull to the host before the conversion kernel reads it.
 */
TEST_F(KokkosListTest, testConvertSoAToAoSHostDeviceNewest) {
  testConvertHostSide(autopas::DataLayoutOption::soa, autopas::DataLayoutOption::aos, true);
}

TEST_F(KokkosListTest, testConvertAoSToSoAHostDeviceNewest) {
  testConvertHostSide(autopas::DataLayoutOption::aos, autopas::DataLayoutOption::soa, true);
}

/**
 * Tests round trips SoA -> AoS -> SoA and AoS -> SoA -> AoS, including adding particles to the newly active layout
 * in between.
 */
TEST_F(KokkosListTest, testConvertRoundTripSoAToAoSToSoA) {
  testConvertRoundTrip(autopas::DataLayoutOption::soa, autopas::DataLayoutOption::aos);
}

TEST_F(KokkosListTest, testConvertRoundTripAoSToSoAToAoS) {
  testConvertRoundTrip(autopas::DataLayoutOption::aos, autopas::DataLayoutOption::soa);
}

/**
 * Tests that converting an empty list works and that the list is usable in the new layout afterwards.
 */
TEST_F(KokkosListTest, testConvertEmpty) {
  List list{autopas::DataLayoutOption::soa, 0};

  list.convertTo<DeviceExecSpace>(autopas::DataLayoutOption::aos);

  EXPECT_EQ(list.getActiveDataLayout(), autopas::DataLayoutOption::aos);
  EXPECT_EQ(list.size(), 0u);
  EXPECT_EQ(list.getCapacity(), 0u);
  expectDeviceExtents(list, 0);

  addParticles(list, 0, 2);
  EXPECT_EQ(list.size(), 2u);
  EXPECT_EQ(list.getCapacity(), 2u);

  list.syncAll<DeviceExecSpace>();
  expectDeviceStorage(list, 2);
  EXPECT_EQ(countDeviceMismatches(list, 0, 2), 0);
}

/**
 * Tests the DualView sync flags after a conversion, for both directions.
 */
TEST_F(KokkosListTest, testConvertFlagsSoAToAoS) {
  testConvertFlags(autopas::DataLayoutOption::soa, autopas::DataLayoutOption::aos);
}

TEST_F(KokkosListTest, testConvertFlagsAoSToSoA) {
  testConvertFlags(autopas::DataLayoutOption::aos, autopas::DataLayoutOption::soa);
}

/**
 * An invalid DataLayoutOption has to be rejected by convertTo() without changing the list.
 */
TEST_F(KokkosListTest, testConvertInvalidLayout) {
  // The EXPECT_THROW below requires throwing behavior, which other tests may have changed globally.
  autopas::utils::ExceptionHandler::setBehavior(autopas::utils::ExceptionBehavior::throwException);

  List list{autopas::DataLayoutOption::soa, 4};
  addParticles(list, 0, 2);

  EXPECT_THROW(list.convertTo<DeviceExecSpace>(autopas::DataLayoutOption{}),
               autopas::utils::ExceptionHandler::AutoPasException);

  // The list is unchanged.
  EXPECT_EQ(list.getActiveDataLayout(), autopas::DataLayoutOption::soa);
  EXPECT_EQ(list.size(), 2u);
  EXPECT_EQ(list.getCapacity(), 4u);
}

/**
 * Tests that reset() after a conversion deallocates the views of the newly active layout and that the list is usable
 * in this layout afterwards.
 */
TEST_F(KokkosListTest, testConvertThenReset) {
  List list{autopas::DataLayoutOption::soa, 4};
  addParticles(list, 0, 2);
  list.syncAll<DeviceExecSpace>();

  list.convertTo<DeviceExecSpace>(autopas::DataLayoutOption::aos);
  ASSERT_EQ(list.getActiveDataLayout(), autopas::DataLayoutOption::aos);

  list.reset();

  EXPECT_EQ(list.size(), 0u);
  EXPECT_EQ(list.getCapacity(), 0u);
  expectDeviceExtents(list, 0);

  addParticles(list, 0, 3);
  EXPECT_EQ(list.size(), 3u);

  list.syncAll<DeviceExecSpace>();
  expectDeviceStorage(list, 3);
  EXPECT_EQ(countDeviceMismatches(list, 0, 3), 0);
}

#endif