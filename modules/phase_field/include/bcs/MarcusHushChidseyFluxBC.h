//* This file is part of the MOOSE framework
//* https://www.mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#pragma once

#include "IntegratedBC.h"

/**
 * Marcus-Hush-Chidsey surface reaction flux at a fixed interfacial voltage, in the
 * approximation of Zeng et al., applied to the dimensionless chemical potential variable
 * mu = mu_phys / H of the split Cahn-Hilliard equation. Adds test * j_out to the residual,
 * where
 *   eta   = ((H / c_max) * mu + F * DeltaPhi) / (R * T)
 *   s     = sqrt(1 + sqrt(lambda) + eta^2)
 *   B     = (lambda - s) / (2 * sqrt(lambda))
 *   j_out = I_pref / (j_scale * F) * sqrt(pi * lambda) * tanh(eta / 2) * erfc(B)
 * is the dimensionless outward molar flux and lambda the reorganization energy in units of
 * R T. eta < 0 drives insertion (j_out < 0) and eta > 0 drives extraction (j_out > 0).
 */
class MarcusHushChidseyFluxBC : public IntegratedBC
{
public:
  static InputParameters validParams();

  MarcusHushChidseyFluxBC(const InputParameters & parameters);

protected:
  virtual Real computeQpResidual() override;
  virtual Real computeQpJacobian() override;

  /// Dimensionless reorganization energy lambda_hat = lambda / (R T)
  const Real _lambda;
  /// sqrt(lambda_hat)
  const Real _sqrt_lambda;
  /// sqrt(pi lambda_hat)
  const Real _sqrt_pi_lambda;
  /// Eq. (58): d eta_hat / d mu_hat = H / (c_max R T)
  const Real _deta_dmu;
  /// Constant part of Eq. (54): F DeltaPhi / (R T)
  const Real _eta0;
  /// Prefactor of Eqs. (61) and (63): I_pref / (j_scale F)
  const Real _flux_prefactor;
};
