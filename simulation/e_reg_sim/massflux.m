function flux = massflux(P_upper, P_lower, T_upper, p)


flux = 0;
area = 1; % to get massflux = massflow per unit area

if P_upper <= 0 || T_upper <= 0 || P_lower >= P_upper
    return
end

rho_upper = P_upper/(p.R*T_upper);

critical_ratio = (2/(p.gamma+1))^(p.gamma/(p.gamma-1));
pressure_ratio = P_lower/P_upper;

if pressure_ratio >= critical_ratio %unchoked
    flux =  p.Cd_valve * area * sqrt( 2*rho_upper*P_upper*(p.gamma/(p.gamma-1))*( (P_lower/P_upper)^(2/p.gamma) - (P_lower/P_upper)^((p.gamma+1)/p.gamma) ) );
else
    flux = p.Cd_valve * area * sqrt( p.gamma*rho_upper*P_upper*(2/(p.gamma+1))^((p.gamma+1)/(p.gamma-1)) );
end
