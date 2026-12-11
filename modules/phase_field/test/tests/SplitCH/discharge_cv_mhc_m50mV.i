# Potentiostatic discharge (lithium insertion) of a LiFePO4 particle at
# DeltaPhi = -50 mV from c0 = 0.01 with Marcus-Hush-Chidsey (MHC) kinetics, using the
# regular-solution and MHC parameters of Hammadi et al., J. Mater. Chem. A 14 (2026)
# 348, Supplementary Information (SI) Table 1. Apart from the kinetics and t_end, this
# is discharge_cv_bv_m50mV.i.
# Their particle is 128 x 64 nm and periodic in x; a uniform initial state stays
# uniform in x, so the particle is reduced here to 1D along its 64 nm depth.
# MarcusHushChidseyFluxBC drives the flux on the right face (x = Ly/L); the left face
# (x = 0) is closed. The Terminator ends the run when mean_c reaches c_end.
# DeltaPhi must stay below -43 mV, the voltage of the spinodal peak of mu (mu_hat =
# 1.327), or the surface never reaches the spinodal and the particle stops filling.

# Material and thermodynamic parameters (SI Table 1).
Vm = 4.38e-5
Omega = 12e3
T = 298
R = 8.3145
D = 1e-15
sigma = 0.072
# Interfacial voltage, below the -43 mV limit above.
DeltaPhi = -0.05
# Surface reaction (SI Table 1 and SI Eq. (14), one electron transferred).
F = 96485.33
NA = 6.0221e23
k0 = 2.062e-4
# Rate multiplier k/k0 of the main case (SI Sec. 5).
k_ratio = 1e4
# MHC reorganization energy lambda = 8.3 R T and correction factor tau_c (SI Table 1,
# SI Eq. (13)).
lambda_hat = 8.3
tau_c = 3.358
# Length scale of 1 nm, which makes the 64 nm depth 64 in units of L.
L = 1e-9
Ly = 64e-9
# Near the delithiated state c = 0, where ln(c) is singular.
c0 = 0.01
# State-of-charge cutoff; c_eq at eta = 0 is about 0.9998, next to the ln(1 - c)
# singularity, so the run stops well before it.
c_end = 0.98
# Just past the time at which mean_c reaches c_end (463800, about 464 s, found with
# t_end = 940000), so the Terminator still ends the run; t_end spaces the 500 frames.
t_end = 464000
# 8 elements per L: the regular-solution interface is about 1 L wide here; nx = 1024
# gave the same results in a 1C run of this slab.
nx = 512
# Time-step cap in units of L^2/D = 1 ms. At DeltaPhi = -0.1 V, dtmax_hat = 10 gives
# the same mean_c and current to 9e-5 (median relative difference).
dtmax_hat = 100
# Reacting face, used by the BC and the surface postprocessors.
face = right
# Reference for reporting the current as a C-rate (1C fills the slab in 1 h).
t_ref = 3600

cmax = ${fparse 1/Vm}
# Energy density scale H = sigma/L (SI Eq. (7)).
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
# Kinetic current-density prefactor I_pref = tau_c j0 (Eq. (131)).
I_pref = ${fparse tau_c*j0}
# Eq. (54) and the prefactor of Eq. (61), for the current postprocessor.
deta_dmu = ${fparse HVm/(R*T)}
eta0 = ${fparse F*DeltaPhi/(R*T)}
prefactor = ${fparse I_pref/(jscale*F)}
sqrt_lam = ${fparse sqrt(lambda_hat)}
sqrt_pi_lam = ${fparse sqrt(pi*lambda_hat)}
# Dimensionless 1C insertion flux magnitude, Ly*L/(t_ref*D).
j1C_hat = ${fparse Ly*L/(t_ref*D)}

[Mesh]
  type = GeneratedMesh
  dim = 1
  nx = ${nx}
  xmin = 0
  xmax = ${fparse Ly/L}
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
  [reaction]
    type = MarcusHushChidseyFluxBC
    variable = mu
    boundary = ${face}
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
  [surface_c]
    type = SideAverageValue
    variable = c
    boundary = ${face}
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [surface_mu]
    type = SideAverageValue
    variable = mu
    boundary = ${face}
    execute_on = 'INITIAL TIMESTEP_END'
  []
  # Insertion current from Eq. (61) at the surface mu, as a C-rate (positive = discharge),
  # with erfc(B) written as 1 - erf(B).
  [current_C]
    type = ParsedPostprocessor
    pp_names = 'surface_mu'
    expression = '-${prefactor}*${sqrt_pi_lam}*tanh(0.5*(${deta_dmu}*surface_mu+${eta0}))*(1-erf((${lambda_hat}-sqrt(1+${sqrt_lam}+(${deta_dmu}*surface_mu+${eta0})^2))/(2*${sqrt_lam})))/${j1C_hat}'
    execute_on = 'INITIAL TIMESTEP_END'
  []
[]

[UserObjects]
  [stop_at_c_end]
    type = Terminator
    expression = 'mean_c >= ${c_end}'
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
  petsc_options_iname = '-pc_type'
  petsc_options_value = 'lu'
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
    optimal_iterations = 6
    growth_factor = 1.5
    cutback_factor = 0.5
  []
[]

[Times]
  [frames]
    type = TimeIntervalTimes
    # 500 equally spaced frames up to t_end.
    time_interval = ${fparse t_end/500}
  []
[]

# No CSV: it rewrites the whole file at every output, so its cost grows with the
# square of the output count. Postprocessors are stored in the Exodus file as
# global variables at every frame.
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
