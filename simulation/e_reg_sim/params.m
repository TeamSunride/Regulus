
gamma = 1.4;
R = 296.8;
rho_ipa = 785;
rho_n2o = 880;
V_copv = 9e-3;
Pc = 30;
mdot_ipa = 0.5;

mdot_n2o = 2.5;
thermo = [gamma R rho_ipa rho_n2o V_copv Pc mdot_ipa mdot_n2o];


burn_time = 8;

OD = 6*25.4e-3;
wt = 3.2e-3;
ID = OD - 2*wt;
A_internal = ID^2 * pi/4;


V_ipa = burn_time*mdot_ipa/rho_ipa;
L_ipa = V_ipa/A_internal;

V_n2o = burn_time*mdot_n2o/rho_n2o;
L_n2o = V_n2o/A_internal;

L_tank_ipa = L_ipa/0.7;
L_tank_n2o = L_n2o/0.7;

V_tank_ipa = L_tank_ipa*A_internal;
V_tank_n2o = L_tank_n2o*A_internal;

ullage_ipa = V_tank_ipa - V_ipa
ullage_n2o = V_tank_n2o - V_n2o

x0 = [
    300e5;
    293.15;
    1e5;
    ullage_ipa;
    35.42e5;
    ullage_n2o]