//* This file is part of the MOOSE framework
//* https://www.mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#include "ButlerVolmerFluxBC.h"

registerMooseObject("PhaseFieldApp", ButlerVolmerFluxBC);

InputParameters
ButlerVolmerFluxBC::validParams()
{
  InputParameters params = IntegratedBC::validParams();
  params.addClassDescription(
      "Butler-Volmer reaction flux at a fixed interfacial voltage on the dimensionless "
      "chemical potential variable of the split Cahn-Hilliard equation.");
  params.addRequiredRangeCheckedParam<Real>(
      "alpha", "alpha > 0 & alpha < 1", "Charge-transfer coefficient");
  params.addRequiredParam<Real>("interfacial_voltage",
                                "Interfacial voltage Delta Phi relative to the reference (V)");
  params.addRequiredParam<Real>("exchange_current_density",
                                "Exchange current density I_0 (A m^-2)");
  params.addRequiredRangeCheckedParam<Real>(
      "faraday_constant", "faraday_constant > 0", "Faraday constant F (C mol^-1)");
  params.addRequiredRangeCheckedParam<Real>(
      "gas_constant", "gas_constant > 0", "Universal gas constant R (J mol^-1 K^-1)");
  params.addRequiredRangeCheckedParam<Real>(
      "temperature", "temperature > 0", "Absolute temperature T (K)");
  params.addRequiredRangeCheckedParam<Real>(
      "energy_density_scale",
      "energy_density_scale > 0",
      "Energy density scale H that makes the chemical potential dimensionless (J m^-3)");
  params.addRequiredRangeCheckedParam<Real>(
      "max_concentration", "max_concentration > 0", "Maximum concentration c_max (mol m^-3)");
  params.addRequiredRangeCheckedParam<Real>(
      "flux_scale", "flux_scale > 0", "Molar flux scale j_scale = c_max D / L (mol m^-2 s^-1)");
  return params;
}

ButlerVolmerFluxBC::ButlerVolmerFluxBC(const InputParameters & parameters)
  : IntegratedBC(parameters),
    _alpha(getParam<Real>("alpha")),
    _deta_dmu(getParam<Real>("energy_density_scale") /
              (getParam<Real>("max_concentration") * getParam<Real>("gas_constant") *
               getParam<Real>("temperature"))),
    _eta0(getParam<Real>("faraday_constant") * getParam<Real>("interfacial_voltage") /
          (getParam<Real>("gas_constant") * getParam<Real>("temperature"))),
    _flux_prefactor(getParam<Real>("exchange_current_density") /
                    (getParam<Real>("flux_scale") * getParam<Real>("faraday_constant")))
{
}

Real
ButlerVolmerFluxBC::computeQpResidual()
{
  // Eq. (54): eta_hat = ((H / c_max) mu_hat + F DeltaPhi) / (R T)
  const Real eta = _deta_dmu * _u[_qp] + _eta0;
  // Eq. (57): dimensionless outward flux j_hat_out
  const Real j_out =
      _flux_prefactor * (std::exp((1.0 - _alpha) * eta) - std::exp(-_alpha * eta));
  // Boundary term of Eq. (70): + test * j_hat_out
  return _test[_i][_qp] * j_out;
}

Real
ButlerVolmerFluxBC::computeQpJacobian()
{
  // Eq. (54)
  const Real eta = _deta_dmu * _u[_qp] + _eta0;
  // Eq. (59): d j_hat_out / d mu_hat
  const Real dj_out_dmu =
      _flux_prefactor * _deta_dmu *
      ((1.0 - _alpha) * std::exp((1.0 - _alpha) * eta) + _alpha * std::exp(-_alpha * eta));
  return _test[_i][_qp] * _phi[_j][_qp] * dj_out_dmu;
}
