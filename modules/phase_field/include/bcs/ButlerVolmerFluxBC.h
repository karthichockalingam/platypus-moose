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
 * Butler-Volmer surface reaction flux at a fixed interfacial voltage, applied to the
 * dimensionless chemical potential variable mu = mu_phys / H of the split Cahn-Hilliard
 * equation. Adds test * j_out to the residual, where
 *   eta   = ((H / c_max) * mu + F * DeltaPhi) / (R * T)
 *   j_out = I_0 / (j_scale * F) * (exp((1 - alpha) * eta) - exp(-alpha * eta))
 * is the dimensionless outward molar flux. eta < 0 drives insertion (j_out < 0) and
 * eta > 0 drives extraction (j_out > 0).
 */
class ButlerVolmerFluxBC : public IntegratedBC
{
public:
  static InputParameters validParams();

  ButlerVolmerFluxBC(const InputParameters & parameters);

protected:
  virtual Real computeQpResidual() override;
  virtual Real computeQpJacobian() override;

  /// Charge-transfer coefficient
  const Real _alpha;
  /// Eq. (58): d eta_hat / d mu_hat = H / (c_max R T)
  const Real _deta_dmu;
  /// Constant part of Eq. (54): F DeltaPhi / (R T)
  const Real _eta0;
  /// Prefactor of Eqs. (57) and (59): I_0 / (j_scale F)
  const Real _flux_prefactor;
};
