# Hammadi et al. test case (notes Section C, Figure 7): potentiostatic delithiation of
# a fully lithiated 128 x 64 nm LiFePO4 particle, from Hammadi et al., J. Mater. Chem. A
# 14 (2026) 348, Supplementary Information (SI) Section 5, Figure 5 (regular-solution
# curves, no coherency strain, k/k0 = 1e4). Parameters follow notes Table III.
# MarcusHushChidseyFluxBC extracts lithium through the bottom face y = 0 at
# DeltaPhi = +0.1 V; the top face is closed and x is periodic. The Terminator ends the
# run when mean_c reaches c_end (281.3 s). About 100 min on 8 MPI processes.
# With a uniform initial state and flux the solution stays uniform in x, so its 1D
# reduction along y (the same equations on a 64 L column) gives the same mean_c,
# current and voltage; the resolution and time-step choices below were checked on it.

# Material and thermodynamic parameters (SI Table 1).
Vm = 4.38e-5
Omega = 12e3
T = 298
R = 8.3145
D = 1e-15
sigma = 0.072
# Applied interfacial voltage (SI Table 1, SI Eq. (15)).
DeltaPhi = 0.1
# Surface reaction (SI Table 1 and SI Eq. (14), one electron transferred).
F = 96485.33
NA = 6.0221e23
# Rate constant of SI Table 1 (their code uses 2.035e-4).
k0 = 2.062e-4
# Rate multiplier k/k0 of SI Figure 5.
k_ratio = 1e4
# MHC parameters (SI Table 1, SI Eq. (13)): lambda = 8.3 R T and correction factor tau_c.
lambda_hat = 8.3
tau_c = 3.358
# Length scale of 1 nm (SI Table 1); the domain is 128 x 64 nm (SI Figure 5).
L = 1e-9
Lx = 128e-9
Ly = 64e-9
# Their code starts from c = 1 with ln regularised below 1e-3; notes Eq. (130) option.
c0 = 0.999
# Their stop criterion: mean c < 2e-4.
c_end = 2e-4
# Li reference potential (SI Eq. (16)).
E_Li = -3.04
# The run reaches c_end at 281.3 s; t_end only has to lie past that and spaces the
# frames.
t_end = 300000
# 1 s between frames, in units of L^2/D = 1 ms.
frame_dt = 1000
# 2 elements per L: in the 1D reduction, 2, 4 and 8 elements per L reach every mean_c
# level from 0.9 to 2e-4 within 0.05 % of the same time.
el_per_L = 2
# Time-step cap in units of L^2/D, as in the 1D reduction.
dtmax_hat = 100
# Reference for reporting the current as a C-rate (1C empties the particle in 1 h).
t_ref = 3600

cmax = ${fparse 1/Vm}
# Energy density scale H = sigma/L (SI Sec. 3).
H = ${fparse sigma/L}
HVm = ${fparse H*Vm}
# Gradient-energy coefficient kappa_tilde = sigma*L, as in the code of Hammadi et al.
kappa_tilde = ${fparse sigma*L}
# Exchange current density j0 = F k0 (k/k0) / (NA L^2) (SI Eq. (14)).
j0 = ${fparse F*k0*k_ratio/(NA*L^2)}
jscale = ${fparse cmax*D/L}
# Chemical potential of the uniform initial state, Eq. (143) at c0 (the gradient term
# vanishes for a uniform state).
mu0 = ${fparse R*T/HVm*log(c0/(1-c0))+Omega/HVm*(1-2*c0)}
# Eq. (54), for the current postprocessor.
deta_dmu = ${fparse HVm/(R*T)}
eta0 = ${fparse F*DeltaPhi/(R*T)}
# Eq. (131): I_pref = tau_c j0; prefactor of Eq. (61).
I_pref = ${fparse tau_c*j0}
prefactor = ${fparse I_pref/(jscale*F)}
sqrt_lam = ${fparse sqrt(lambda_hat)}
sqrt_pi_lam = ${fparse sqrt(pi*lambda_hat)}
# Dimensionless 1C extraction flux magnitude, Eq. (133) with C = 1.
j1C_hat = ${fparse Ly*L/(t_ref*D)}

[Mesh]
  type = GeneratedMesh
  dim = 2
  nx = ${fparse el_per_L*Lx/L}
  ny = ${fparse el_per_L*Ly/L}
  xmax = ${fparse Lx/L}
  ymax = ${fparse Ly/L}
[]

[Variables]
  [c]
  []
  [mu]
    initial_condition = ${mu0}
  []
[]

[ICs]
  [c_ic]
    type = ConstantIC
    variable = c
    value = ${c0}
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
    constant_names = 'R T HVm Omega'
    constant_expressions = '${R} ${T} ${HVm} ${Omega}'
    # Eq. (142): regular-solution free energy divided by H.
    expression = 'R*T/HVm*(c*log(c)+(1-c)*log(1-c))+Omega/HVm*c*(1-c)'
  []
  [mobility]
    type = DerivativeParsedMaterial
    property_name = M
    coupled_variables = c
    derivative_order = 1
    constant_names = 'R T HVm'
    constant_expressions = '${R} ${T} ${HVm}'
    # Eq. (141).
    expression = 'HVm/(R*T)*c*(1-c)'
  []
  [gradient]
    type = GenericConstantMaterial
    prop_names = kappa_c
    # Eq. (144): kappa_hat = kappa_tilde/(H*L^2), which is 1 since H = sigma/L.
    prop_values = ${fparse kappa_tilde/(H*L^2)}
  []
[]

[BCs]
  # Eq. (129).
  [Periodic]
    [x]
      variable = 'c mu'
      auto_direction = x
    []
  []
  # Eq. (128) with the MHC flux of Eq. (61); the top face is closed by the natural BC.
  [reaction]
    type = MarcusHushChidseyFluxBC
    variable = mu
    boundary = bottom
    reorganization_energy = ${lambda_hat}
    interfacial_voltage = ${DeltaPhi}
    kinetic_prefactor = ${I_pref}
    faraday_constant = ${F}
    gas_constant = ${R}
    temperature = ${T}
    energy_density_scale = ${H}
    max_concentration = ${cmax}
    flux_scale = ${jscale}
  []
[]

[Postprocessors]
  [mean_c]
    type = ElementAverageValue
    variable = c
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [mean_mu]
    type = ElementAverageValue
    variable = mu
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [surface_c_min]
    type = SideExtremeValue
    variable = c
    boundary = bottom
    value_type = min
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [surface_c_max]
    type = SideExtremeValue
    variable = c
    boundary = bottom
    value_type = max
    execute_on = 'INITIAL TIMESTEP_END'
  []
  # Mean extraction flux over the bottom face, Eq. (61) evaluated at each quadrature
  # point (their "current" I/F/N_A, which is in units of 1/tau).
  [j_hat_integral]
    type = ADSideIntegralFunctorPostprocessor
    functor = j_out
    functor_argument = qp
    boundary = bottom
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [j_hat]
    type = ParsedPostprocessor
    pp_names = 'j_hat_integral'
    expression = 'j_hat_integral/${fparse Lx/L}'
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [charge_C]
    type = ParsedPostprocessor
    pp_names = 'j_hat'
    expression = 'j_hat/${j1C_hat}'
    execute_on = 'INITIAL TIMESTEP_END'
  []
  # SI Eq. (16) (notes Eq. (149)): E_cell = (H Vm / F) mean_mu + DeltaPhi - E_Li.
  # SI Figure 5b lies 0.099 V below this along the whole curve, consistent with their
  # plot_voltage.py, which uses DeltaPhi = 1 mV in this formula.
  [E_cell]
    type = ParsedPostprocessor
    pp_names = 'mean_mu'
    expression = '${fparse HVm/F}*mean_mu+${DeltaPhi}-(${E_Li})'
    execute_on = 'INITIAL TIMESTEP_END'
  []
[]

[FunctorMaterials]
  # Eq. (61) as a functor of the local mu, for the surface-flux postprocessor.
  [j_out]
    type = ADParsedFunctorMaterial
    property_name = j_out
    functor_names = 'mu'
    expression = '${prefactor}*${sqrt_pi_lam}*tanh(0.5*(${deta_dmu}*mu+${eta0}))*(1-erf((${lambda_hat}-sqrt(1+${sqrt_lam}+(${deta_dmu}*mu+${eta0})^2))/(2*${sqrt_lam})))'
  []
[]

[UserObjects]
  [stop_at_c_end]
    type = Terminator
    expression = 'mean_c <= ${c_end}'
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
  scheme = implicit-euler
  solve_type = NEWTON
  line_search = none
  # Block-LU additive Schwarz: on 8 ranks, 6x faster per step than parallel LU (MUMPS)
  # with the same Newton iteration count over the first 10 steps.
  petsc_options_iname = '-pc_type -sub_pc_type -ksp_gmres_restart'
  petsc_options_value = 'asm lu 100'
  nl_rel_tol = 1e-10
  nl_abs_tol = 1e-12
  nl_max_its = 20
  end_time = ${t_end}
  dtmax = ${dtmax_hat}
  dtmin = 1e-9
  timestep_tolerance = 1e-6
  [TimeStepper]
    type = IterationAdaptiveDT
    dt = 0.01
    # Grow dt after steps of up to 5 Newton iterations (the window is 2). With 6, growth
    # needs 3 iterations, which the inexact ASM solve rarely gives, so dt stalled near 6.
    optimal_iterations = 8
    growth_factor = 1.5
    cutback_factor = 0.5
  []
[]

[Times]
  [frames]
    type = TimeIntervalTimes
    time_interval = ${frame_dt}
  []
[]

# Postprocessors are stored in the Exodus file as global variables at every frame.
[Outputs]
  [fields]
    type = Exodus
    sync_times_object = frames
    sync_only = true
    # Match timestep_tolerance so a time one ulp off a frame is still written.
    time_tolerance = 1e-6
    execute_on = 'INITIAL TIMESTEP_END FINAL'
  []
[]
