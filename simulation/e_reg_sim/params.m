clear p

% gas and liquid properties
p.gamma   = 1.4;
p.R       = 296.8;
p.cp      = p.gamma*p.R/(p.gamma - 1);
p.cv      = p.R/(p.gamma - 1);
p.rho_ipa = 785;
p.rho_n2o = 880;

% hardware parameters and design points
p.V_copv     = 9e-3;
p.P_chamber  = 30e5;
p.CdAinj     = 1.5e-5;
p.mdot_ipa   = 0.8;
p.mdot_n2o   = 2;
p.t_valve = 12;
p.burn_time  = 8;
p.tau_valve = 0.3;

% valve geometry
p.r_valve  = 3e-3;
p.R_valve  = 6e-3;
p.Cd_valve = 0.6;

% vibes propellant tank sizing
p.OD = 6*25.4e-3;
p.wt = 3.2e-3;
p.ID = p.OD - 2*p.wt;
p.A_internal = p.ID^2*pi/4;

p.V_ipa = p.burn_time*p.mdot_ipa/p.rho_ipa;      % liquid volume
p.V_n2o = p.burn_time*p.mdot_n2o/p.rho_n2o;

p.L_tank_ipa = (p.V_ipa/p.A_internal)/0.7;       % 30% ullage
p.L_tank_n2o = (p.V_n2o/p.A_internal)/0.7;

p.V_tank_ipa = p.L_tank_ipa*p.A_internal;
p.V_tank_n2o = p.L_tank_n2o*p.A_internal;

p.ullage_ipa = p.V_tank_ipa - p.V_ipa;
p.ullage_n2o = p.V_tank_n2o - p.V_n2o;

% initial conditions: m_u_conservation.slx
% states: [m_copv; U_copv; m_ull; U_ull; M_liq]
p.P_copv0 = 300e5;
p.T_copv0 = 273.15 + 15;
p.P_ull0  = 1e5;
p.T_ull0  = 273.15 + 15;

p.m_copv0 = p.P_copv0*p.V_copv/(p.R*p.T_copv0);
p.U_copv0 = p.m_copv0*p.cv*p.T_copv0;
p.m_ull0  = p.P_ull0*p.ullage_ipa/(p.R*p.T_ull0);
p.U_ull0  = p.m_ull0*p.cv*p.T_ull0;
p.M_liq0  = p.V_ipa*p.rho_ipa;

p.xmu0 = [p.m_copv0; p.U_copv0; p.m_ull0; p.U_ull0; p.M_liq0];

% initial conditions: initial_attempt.slx OLD pressure and volume version
p.x0_legacy = [300e5; 293.15; 1e5; p.ullage_ipa; 35.42e5; p.ullage_n2o];

% pressure setpoint curve
p.P0     = 1e5;
p.P_set  = 50e5;
p.t_fill = 10;
p.t_end  = 30;
p.t_ref  = [0, p.t_fill, p.t_end];
p.P_ref  = [p.P0, p.P_set, p.P_set];

% feedforward: fill
Pdot_set = (p.P_set - p.P0)/p.t_fill;
mdot_ff_fill = Pdot_set * p.ullage_ipa / (p.gamma * p.R * p.T_copv0);
flux = massflux(p.P_copv0, p.P_set, p.T_copv0, p);
A_req_fill = mdot_ff_fill/flux;
p.theta_ff_fill = fzero(@(th) ball_valve_flow_area(th, p.r_valve, p.R_valve) - A_req_fill, [0 2*asind(p.r_valve/p.R_valve)]);

% feedforward: burn
mdot_liq = p.CdAinj * sqrt(2 * p.rho_ipa * max(p.P_set - p.P_chamber, 0));
Vdot_set = mdot_liq/p.rho_ipa;
mdot_ff_burn = p.P_set * Vdot_set / (p.R * p.T_copv0);
flux = massflux(p.P_copv0, p.P_set, p.T_copv0, p);
A_req_burn = mdot_ff_burn/flux;
p.theta_ff_burn = fzero(@(th) ball_valve_flow_area(th, p.r_valve, p.R_valve) - A_req_burn, [0 2*asind(p.r_valve/p.R_valve)]);

% feedforward table:
p.t_ff_table = [0, p.t_fill-3*p.tau_valve, p.t_fill, p.t_valve-2*p.tau_valve, p.t_valve, p.t_valve+p.burn_time, p.t_valve+p.burn_time + 1, p.t_end];
p.theta_ff_table = [p.theta_ff_fill, p.theta_ff_fill, 0, 0,p.theta_ff_burn, p.theta_ff_burn, 0, 0;];
