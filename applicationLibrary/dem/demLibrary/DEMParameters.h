/**
 * @file DEMParameters.h
 * @author Joon Kim
 * @date 27/03/2025
 */

#pragma once

namespace demLib {

/**
 * A class that contains all parameters used in DEM functor.
 *
 * Additionally, this class provides getters and setters for the parameters.
 */
class DEMParameters {
 public:
  /**
   * Constructor of the DEMParameters class.
   * Initializes all DEM-specific parameters.
   * @param elasticStiffness Elastic stiffness used in the normal force model.
   * @param normalViscosity Normal viscosity used in the normal force model.
   * @param frictionViscosity Friction viscosity used in the tangential force model.
   * @param rollingViscosity Rolling viscosity used in the rolling resistance model.
   * @param torsionViscosity Torsion viscosity used in the torsion resistance model.
   * @param staticFrictionCoeff Static friction coefficient.
   * @param dynamicFrictionCoeff Dynamic friction coefficient.
   * @param rollingFrictionCoeff Rolling friction coefficient.
   * @param torsionFrictionCoeff Torsion friction coefficient.
   * @param heatConductivity Thermal conductivity for conductive heat transfer.
   * @param heatGenerationFactor Factor governing heat generation from tangential friction.
   */
  DEMParameters(double elasticStiffness, double normalViscosity, double frictionViscosity, double rollingViscosity,
                double torsionViscosity, double staticFrictionCoeff, double dynamicFrictionCoeff,
                double rollingFrictionCoeff, double torsionFrictionCoeff, double heatConductivity,
                double heatGenerationFactor)
      : _elasticStiffness(elasticStiffness),
        _normalViscosity(normalViscosity),
        _frictionViscosity(frictionViscosity),
        _rollingViscosity(rollingViscosity),
        _torsionViscosity(torsionViscosity),
        _staticFrictionCoeff(staticFrictionCoeff),
        _dynamicFrictionCoeff(dynamicFrictionCoeff),
        _rollingFrictionCoeff(rollingFrictionCoeff),
        _torsionFrictionCoeff(torsionFrictionCoeff),
        _heatConductivity(heatConductivity),
        _heatGenerationFactor(heatGenerationFactor) {}

  /**
   * Destructor of the DEMParameters class.
   */
  ~DEMParameters() = default;

  /**
   * Getter for elastic stiffness.
   * @return Elastic stiffness.
   */
  [[nodiscard]] double getElasticStiffness() const { return _elasticStiffness; }

  /**
   * Getter for normal viscosity.
   * @return Normal viscosity.
   */
  [[nodiscard]] double getNormalViscosity() const { return _normalViscosity; }

  /**
   * Getter for friction viscosity.
   * @return Friction viscosity.
   */
  [[nodiscard]] double getFrictionViscosity() const { return _frictionViscosity; }

  /**
   * Getter for rolling viscosity.
   * @return Rolling viscosity.
   */
  [[nodiscard]] double getRollingViscosity() const { return _rollingViscosity; }

  /**
   * Getter for torsion viscosity.
   * @return Torsion viscosity.
   */
  [[nodiscard]] double getTorsionViscosity() const { return _torsionViscosity; }

  /**
   * Getter for static friction coefficient.
   * @return Static friction coefficient.
   */
  [[nodiscard]] double getStaticFrictionCoeff() const { return _staticFrictionCoeff; }

  /**
   * Getter for dynamic friction coefficient.
   * @return Dynamic friction coefficient.
   */
  [[nodiscard]] double getDynamicFrictionCoeff() const { return _dynamicFrictionCoeff; }

  /**
   * Getter for rolling friction coefficient.
   * @return Rolling friction coefficient.
   */
  [[nodiscard]] double getRollingFrictionCoeff() const { return _rollingFrictionCoeff; }

  /**
   * Getter for torsion friction coefficient.
   * @return Torsion friction coefficient.
   */
  [[nodiscard]] double getTorsionFrictionCoeff() const { return _torsionFrictionCoeff; }

  /**
   * Getter for heat conductivity.
   * @return Heat conductivity.
   */
  [[nodiscard]] double getHeatConductivity() const { return _heatConductivity; }

  /**
   * Getter for heat generation factor.
   * @return Heat generation factor.
   */
  [[nodiscard]] double getHeatGenerationFactor() const { return _heatGenerationFactor; }

 private:
  /**
   * Following attributes are DEM (Discrete Element Method) specific parameters.
   *
   * For detailed explanation of the parameters see: https://mediatum.ub.tum.de/doc/1773224/1773224.pdf
   *
   */
  const double _elasticStiffness;
  const double _normalViscosity;
  const double _frictionViscosity;
  const double _rollingViscosity;
  const double _torsionViscosity;
  const double _staticFrictionCoeff;
  const double _dynamicFrictionCoeff;
  const double _rollingFrictionCoeff;
  const double _torsionFrictionCoeff;
  const double _heatConductivity;
  const double _heatGenerationFactor;
};

}  // namespace demLib