# Lithium insertion into a spherical LiFePO4 particle: split Cahn-Hilliard, pure
# diffusion (no mechanics), following the notes (Cahn_Hilliard_Simulations). The bulk
# free energy, mobility and gradient coefficient are Eqs. (50), (49) and (52), with the
# fitted molar excess energy P(c) of Eq. (14); R0, D, H and kappa_tilde are from
# Table I of the notes, and cmax and T from Table II (Table I gives T = 293.5 K and
# Vm = 4.38e-5 m^3/mol instead).
# C_rate = 0.1 case with a time-step cap set in physical time (see dtmax_phys). One
# Exodus file holds, in time order, frames at fixed states of charge (see [Times])
# and at every step during nucleation and core collapse (see [Functions/write_frame]).
R0 = 5e-7
# Characteristic length of the scaling x = L*x_hat (Section III); here L = R0.
# L = 7.54e-9 (Table I) gives the same physical solution (checked to 4e-11 in c):
# tau, kappa_hat, jout_hat, the mesh extent, dtmax_hat, the initial dt and
# nl_abs_tol below all follow L.
L = ${R0}
D = 1e-15
cmax = 22900
R = 8.314462618
T = 298
# Energy density scale and gradient-energy coefficient (Table I of the notes).
H = 3.47e6
kappa_tilde = 5.59e-10
C_rate = 0.1
t_ref = 3600
c_init = 0.01
c_sat = 0.99
# The interface (c = 0.1 to 0.9) is about 15 nm wide, about 15 elements at
# nx = 500 for R0 = 0.5 um; nx = 1000 gives the same front radii to 4 decimals.
nx = 500
# Molar volume (Table I: cmax = 1/Vm).
Vm = ${fparse 1/cmax}
HVm = ${fparse H*Vm}
# Prefactor of the ideal mixing term in Eq. (50); the mobility prefactor of
# Eq. (49) is its inverse.
theta = ${fparse R*T/(H*Vm)}
tau = ${fparse L^2/D}
# Eq. (52).
kappa_hat = ${fparse kappa_tilde/(H*L^2)}
# Outward molar flux of Eq. (67) (mol m^-2 s^-1), made dimensionless by Eq. (43).
jout = ${fparse -C_rate*cmax*R0/(3*t_ref)}
jout_hat = ${fparse L*jout/(cmax*D)}
end_time_hat = ${fparse t_ref/(C_rate*tau)}
# Spacing of the fixed state-of-charge snapshots, used by [Times/snapshots] and
# [Functions/write_frame].
snapshot_interval = ${fparse end_time_hat/100}
# Time-step cap in seconds. Backward Euler damps the spinodal instability at
# nucleation when the step is too large; its growth rate scales with D and not
# with R0 or L, so the cap is set in physical time. At D = 1e-15 (C_rate = 0.1,
# R0 = 0.2 and 0.5 um), 36 s and 3.6 s give the same solution (nucleation time
# within 0.1%), while 360 s delays nucleation to mean c ~ 0.14. Scale as 1/D
# (3.6 s at D = 1e-14).
dtmax_phys = 3.6
dtmax_hat = ${fparse dtmax_phys/tau}
# Initial chemical potential, Eq. (51) at c_init, with P' from the first piece
# of Eq. (14) (valid for c_init < 0.029).
mu_init = ${fparse theta*log(c_init/(1-c_init))+(-55278.64768751+2*1912585.01974854*c_init-3*20910727.50093527*c_init^2)/HVm}

[Mesh]
  type = GeneratedMesh
  dim = 1
  nx = ${nx}
  xmin = 0
  # Particle radius in units of L.
  xmax = ${fparse R0/L}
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
    constant_names = 'theta HVm'
    constant_expressions = '${theta} ${HVm}'
    # Eq. (50): ideal mixing plus P(c)/(H*Vm), with P(c) in J/mol from the
    # piecewise fit of Eq. (14). P, P' and P'' are continuous at the breakpoints
    # 0.029, 0.083, 0.88 and 0.935 (to round-off in the fitted coefficients).
    expression = 'theta*(c*log(c)+(1-c)*log(1-c))
                  +if(c<0.029, 908.02268506-55278.64768751*c+1912585.01974854*c^2-20910727.50093527*c^3,
                   if(c<0.083, 414.53671516-4228.37493905*c+152230.78704304*c^2-676770.80317084*c^3,
                   if(c<0.88, 17.09748332+10142.49358274*c-21047.02843689*c^2+20748.39042186*c^3-9785.25486666*c^4,
                   if(c<0.935, -266175.95919251+910950.44595492*c-1029537.02612234*c^2+385530.12885861*c^3,
                   -3166101.86508454+10215525.54507374*c-10980954.24443124*c^2+3933272.4526764*c^3))))/HVm'
  []
  [mobility]
    type = DerivativeParsedMaterial
    property_name = M
    coupled_variables = c
    derivative_order = 1
    constant_names = 'theta'
    constant_expressions = '${theta}'
    # Eq. (49): M = H*Vm/(R*T)*c*(1-c) = c*(1-c)/theta.
    # Positive floor only affects endpoint/out-of-range iterates.
    expression = 'max(c*(1-c),1e-10)/theta'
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
  [spread]
    # Composition spread across the particle: near 0 while single phase and the
    # miscibility-gap width once two phases coexist (0.837 to 0.846 here, from the
    # binodals 0.061 and 0.899 at T = 298 K, widened as the Li-rich shell carries the
    # insertion flux); values in between mark nucleation and core collapse.
    type = ParsedPostprocessor
    expression = 'max_c - min_c'
    pp_names = 'max_c min_c'
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [spread_rate]
    # |d(spread)/dt_hat|; divided by tau it is the rate per second: below 2.3e-6 /s
    # on the two-phase plateau up to mean c = 0.85, above 1.2e-5 /s while the Li-rich
    # shell grows after nucleation and in the 77 s before the Li-poor core collapses.
    type = ChangeOverTimePostprocessor
    postprocessor = spread
    take_absolute_value = true
    divide_by_dt = true
    execute_on = 'INITIAL TIMESTEP_END'
  []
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
  # Residuals carry the volume weight r_hat^2 dx_hat, which grows as (R0/L)^3; 1e-10
  # is the tolerance for L = R0. Unscaled, L = 7.54e-9 puts it below the round-off
  # floor (about 1.5e-10) and the solve fails.
  nl_abs_tol = ${fparse 1e-10*(R0/L)^3}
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
    # Initial step 0.04 s in physical time.
    dt = ${fparse 0.04/tau}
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
    time_interval = ${snapshot_interval}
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
  [frames]
    type = Exodus
    # Every step that [Controls/write_frame] enables. The sync times make the time
    # stepper land exactly on the snapshot times.
    sync_times_object = snapshots
    execute_on = 'INITIAL TIMESTEP_END FINAL'
  []
[]
[Functions]
  [write_frame]
    type = ParsedFunction
    symbol_names = 'dT spread spread_rate rate_min surface_c'
    # rate_min: 1.2e-5 /s in units of 1/t_hat, so the trigger does not depend on L.
    symbol_values = '${snapshot_interval} spread spread_rate ${fparse 1.2e-5*tau} surface_c'
    # Snapshot term: the time is within 1e-6 (timestep_tolerance, which absorbs the
    # round-off in landing on a snapshot) of the nearest multiple of dT.
    # Spread window: 5e-3 is above the single-phase spread from the insertion flux
    # until the surface nears the spinodal (0.003 at mean c = 0.0806), so the window
    # opens about 10 steps (35 s) before the spinodal burst at mean c = 0.0818; 0.83
    # is below the two-phase spread. The rate term, limited to the two-phase state,
    # keeps output on while the Li-rich shell grows towards the binodal after the
    # burst (to mean c = 0.103), catches the steps before the core collapses (at mean
    # c = 0.904), which the spread window alone sees one step too late, and ignores
    # the start-up transient. 1.2e-5 /s is 5 times the largest plateau rate; 4e-6 /s
    # switches on and off from mean c = 0.886. The thresholds were set for C_rate =
    # 0.1, R0 = 0.5 um and D = 1e-15; check them if these change.
    # Saturation term: the final state, at which the Terminator stops the run.
    expression = 'abs(t - dT*floor(t/dT + 0.5)) < 1e-6
                  | (spread > 5e-3 & spread < 0.83) | (spread_rate > rate_min & spread > 0.5)
                  | surface_c >= ${c_sat}'
  []
[]
[Controls]
  [write_frame]
    # Runs before the postprocessors at TIMESTEP_END, so step k is written when the
    # values after step k-1 satisfy the postprocessor terms of write_frame (the
    # snapshot term uses the current time). Also runs at FINAL, after the last
    # step's postprocessors, so the saturated state is written.
    type = ConditionalFunctionEnableControl
    conditional_function = write_frame
    enable_objects = 'Outputs::frames'
    execute_on = 'INITIAL TIMESTEP_END FINAL'
  []
[]


