//* This file is part of the MOOSE framework
//* https://www.mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#include "MarcusHushChidseyFluxBC.h"

registerMooseObject("PhaseFieldApp", MarcusHushChidseyFluxBC);

InputParameters
MarcusHushChidseyFluxBC::validParams()
{
  InputParameters params = IntegratedBC::validParams();
  params.addClassDescription(
      "Marcus-Hush-Chidsey reaction flux at a fixed interfacial voltage on the dimensionless "
      "chemical potential variable of the split Cahn-Hilliard equation.");
  params.addRequiredRangeCheckedParam<Real>(
      "reorganization_energy",
      "reorganization_energy > 0",
      "Reorganization energy in units of R T, lambda_hat = lambda / (R T)");
  params.addRequiredParam<Real>("interfacial_voltage",
                                "Interfacial voltage Delta Phi relative to the reference (V)");
  params.addRequiredRangeCheckedParam<Real>("kinetic_prefactor",
                                            "kinetic_prefactor > 0",
                                            "Kinetic current-density prefactor I_pref (A m^-2)");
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

MarcusHushChidseyFluxBC::MarcusHushChidseyFluxBC(const InputParameters & parameters)
  : IntegratedBC(parameters),
    _lambda(getParam<Real>("reorganization_energy")),
    _sqrt_lambda(std::sqrt(_lambda)),
    _sqrt_pi_lambda(std::sqrt(libMesh::pi * _lambda)),
    _deta_dmu(getParam<Real>("energy_density_scale") /
              (getParam<Real>("max_concentration") * getParam<Real>("gas_constant") *
               getParam<Real>("temperature"))),
    _eta0(getParam<Real>("faraday_constant") * getParam<Real>("interfacial_voltage") /
          (getParam<Real>("gas_constant") * getParam<Real>("temperature"))),
    _flux_prefactor(getParam<Real>("kinetic_prefactor") /
                    (getParam<Real>("flux_scale") * getParam<Real>("faraday_constant")))
{
}

Real
MarcusHushChidseyFluxBC::computeQpResidual()
{
  // Eq. (54): eta_hat = ((H / c_max) mu_hat + F DeltaPhi) / (R T)
  const Real eta = _deta_dmu * _u[_qp] + _eta0;
  const Real s = std::sqrt(1.0 + _sqrt_lambda + eta * eta);
  const Real B = (_lambda - s) / (2.0 * _sqrt_lambda);
  // Eq. (61): dimensionless outward flux j_hat_out
  const Real j_out = _flux_prefactor * _sqrt_pi_lambda * std::tanh(0.5 * eta) * std::erfc(B);
  // Boundary term of Eq. (70): + test * j_hat_out
  return _test[_i][_qp] * j_out;
}

Real
MarcusHushChidseyFluxBC::computeQpJacobian()
{
  // Eq. (54)
  const Real eta = _deta_dmu * _u[_qp] + _eta0;
  const Real s = std::sqrt(1.0 + _sqrt_lambda + eta * eta);
  const Real B = (_lambda - s) / (2.0 * _sqrt_lambda);
  const Real cosh_half_eta = std::cosh(0.5 * eta);
  // Eq. (63): d j_hat_out / d mu_hat
  const Real dj_out_dmu = _flux_prefactor * _deta_dmu *
                          (_sqrt_pi_lambda / (2.0 * cosh_half_eta * cosh_half_eta) * std::erfc(B) +
                           eta / s * std::tanh(0.5 * eta) * std::exp(-B * B));
  return _test[_i][_qp] * _phi[_j][_qp] * dj_out_dmu;
}
