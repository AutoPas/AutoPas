/**
 * @file KokkosParticleContainerInterface.h
 * @date 17.12.2026
 * @author Luis Gall
 */

#pragma once

namespace autopas {

class KokkosParticleContainerInterface {
 public:
  virtual ~KokkosParticleContainerInterface() = default;

  virtual void initiateContainerLayoutConversion() = 0;
};

}  // namespace autopas