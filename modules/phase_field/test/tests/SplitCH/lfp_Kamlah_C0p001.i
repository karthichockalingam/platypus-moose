# Zhang & Kamlah (2018), Eq. 4, 5, 47, Table VI; Zhang thesis Table 5.1.
# Pure diffusion LiFPO; no mechanics. Default matches thesis Ch. 7.2 radius/rate.
# Override R0=5e-7 for notes Section C; R0=15e-6 is a separate size in notes Section V.
# C_rate = 0.001 case with a fixed time-step cap (see dtmax_hat) and output at
# fixed states of charge (see [Times]).
R0 = 2e-7
D = 1e-14
#cmax = 22900
#R = 8.314462618
Tref = 298
T = 298
alpha1 = 4.5
alpha2 = -9
lambda = 8.8e-18
C_rate = 0.001
t_ref = 3600
c_init = 0.01
c_sat = 0.99
eps = 1e-6
# About 8 elements across the interface (width 0.016 in r, independent of C_rate);
# nx = 500, 1000 and 2000 give the same front positions at C_rate = 0.01.
nx = 500
theta = ${fparse T/Tref}
tau = ${fparse R0^2/D}
kappa_hat = ${fparse lambda/R0^2}
jout_hat = ${fparse -C_rate*tau/(3*t_ref)}
end_time_hat = ${fparse t_ref/(C_rate*tau)}
# Fixed cap in dimensionless time, independent of C_rate. Backward Euler damps
# the spinodal instability when the step is too large: dtmax_hat = 90 (the
# 1e-2*end_time_hat rule at C_rate = 0.1) gave spurious layered shells, while
# dtmax_hat = 9, 3 and 0.9 and nx = 1000 and 2000 all give the same single
# surface shell.
dtmax_hat = 9
# Initial chemical potential uses derivative of the regularized entropy at c=0.
mu_init = ${fparse alpha1+alpha2*c_init+theta*(log(max(c_init,eps))+min(c_init-eps,0)/eps-log(max(1-c_init,eps))-min(1-c_init-eps,0)/eps)}

[Mesh]
  type = GeneratedMesh
  dim = 1
  nx = ${nx}
  xmin = 0
  xmax = 1
  coord_type = RSPHERICAL
[]
[Variables]
  [c]
    family = LAGRANGE
    order = FIRST
  []
  [mu]
    # Initial guess for chemical potential; algebraic equation solved at first step.
    initial_condition = ${mu_init}
    family = LAGRANGE
    order = FIRST
  []
[]
[ICs]
  [c_ic]
    type = ConstantIC
    variable = c
    value = ${c_init}
  []
[]
[Kernels]
  [chemical_potential]
    type = SplitCHParsed
    variable = c
    w = mu
    f_name = fbulk
    kappa_name = kappa_c
  []
  [transport]
    type = SplitCHWRes
    variable = mu
    mob_name = M
    coupled_variables = c
  []
  [time]
    type = CoupledTimeDerivative
    variable = mu
    v = c
  []
[]
[Materials]

  [free_energy]
    type = DerivativeParsedMaterial
    property_name = fbulk
    coupled_variables = c
    derivative_order = 2
    constant_names = 'alpha1 alpha2 theta eps'
    constant_expressions = '${alpha1} ${alpha2} ${theta} ${eps}'
     #  expression = 'alpha1*c+alpha2*c^2/2+theta*(if(c<eps,eps*log(eps)+(log(eps)+1)*(c-eps)+(c-eps)^2/(2*eps),c*log(c))+if(1-c<eps,eps*log(eps)+(log(eps)+1)*(1-c-eps)+(1-c-eps)^2/(2*eps),(1-c)*log(1-c)))'
    expression = 'alpha1*c+alpha2*c^2/2+theta*(c*log(c)+(1-c)*log(1-c))'
  []
  [mobility]
    type = DerivativeParsedMaterial
    property_name = M
    coupled_variables = c
    derivative_order = 1
    # Positive floor only affects endpoint/out-of-range iterates.
    expression = 'max(c*(1-c),1e-10)'
  []
  [gradient]
    type = GenericConstantMaterial
    prop_names = kappa_c
    prop_values = ${kappa_hat}
  []
  [surface_flux]
    type = ADParsedMaterial
    property_name = outward_flux
    coupled_variables = mu
    boundary = right
    expression = '${jout_hat}+0*mu'
  []
[]
[BCs]
  [insertion]
    type = NeumannBC
    variable = mu
    boundary = right
    # NeumannBC residual = -test*value; Eq. 70 requires +test*jout_hat.
    value = ${fparse -jout_hat}
  []
[]
# Natural zero-gradient conditions for c at the surface and regularity at r=0.
[AuxVariables]
  [energy_density]
    family = MONOMIAL
    order = CONSTANT
  []
[]
[AuxKernels]
  [total_energy_density]
    type = TotalFreeEnergy
    variable = energy_density
    f_name = fbulk
    interfacial_vars = c
    kappa_names = kappa_c
    execute_on = 'INITIAL TIMESTEP_END'
  []
[]
[Postprocessors]
  [total_energy]
    type = ElementIntegralVariablePostprocessor
    variable = energy_density
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [mean_c]
    type = ElementAverageValue
    variable = c
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [min_c]
    type = NodalExtremeValue
    variable = c
    value_type = min
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [max_c]
    type = NodalExtremeValue
    variable = c
    value_type = max
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [inventory]
    type = ElementIntegralVariablePostprocessor
    variable = c
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [flux_out]
    type = ADSideIntegralMaterialProperty
    # Integrated over the spherical outer surface (coordinate-weighted).
    boundary = right
    property = outward_flux
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [surface_c]
    type = SideAverageValue
    variable = c
    boundary = right
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [bulk_energy]
    type = ElementIntegralMaterialProperty
    mat_prop = fbulk
    execute_on = 'INITIAL TIMESTEP_END'
  []
[]
[UserObjects]
  [stop_at_saturation]
    type = Terminator
    expression = 'surface_c >= ${c_sat}'
    execute_on = TIMESTEP_END
  []
[]
[Preconditioning]
  [smp]
    type = SMP
    full = true
  []
[]
[Executioner]
  type = Transient
  # Backward Euler simplifies the discrete inventory/flux check.
  scheme = implicit-euler
  solve_type = NEWTON
  petsc_options_iname = '-ksp_type -pc_type -sub_pc_type'
  petsc_options_value = 'gmres asm lu'
  l_max_its = 300
  l_tol = 1e-8
  nl_rel_tol = 1e-9
  nl_abs_tol = 1e-10
  nl_max_its = 30
  start_time = 0
  end_time = ${end_time_hat}
  dtmax = ${dtmax_hat}
  dtmin = 1e-9
  # Round-off can leave the time one ulp (about 4e-12 at t = 1.7e4) short of a
  # snapshot time; the default 1e-12 then forces a ~1e-12 step that fails.
  # 1e-6 covers the round-off at t up to 1e6 and is negligible against dtmax_hat.
  timestep_tolerance = 1e-6
  [Predictor]
    type = SimplePredictor
    scale = 1.0
  []
  [TimeStepper]
    type = IterationAdaptiveDT
    dt = 0.001
    optimal_iterations = 7
    growth_factor = 1.25
    cutback_factor = 0.5
  []
[]
[Times]
  [snapshots]
    type = TimeIntervalTimes
    # mean_c = c_init + t/end_time_hat, so 100 equal intervals of end_time_hat
    # put the snapshots at mean_c = 0.01, 0.02, ... for any C_rate.
    time_interval = ${fparse end_time_hat/100}
  []
[]
# No CSV: it rewrites the whole file every output, so its cost grows with the
# square of the step count. Postprocessors are stored in the Exodus file as
# global variables at every frame.
[Outputs]
  [checkpoint]
    type = Checkpoint
    time_step_interval = 1000
    num_files = 2
    execute_on = 'TIMESTEP_END FINAL'
  []
  [fields]
    type = Exodus
    # The time stepper lands exactly on the snapshot times; output only there
    # and at the final (saturated) state.
    sync_times_object = snapshots
    sync_only = true
    # Match timestep_tolerance so a time one ulp off a snapshot is still written.
    time_tolerance = 1e-6
    execute_on = 'INITIAL TIMESTEP_END FINAL'
  []
[]


