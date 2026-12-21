function [A, close_angle] = ball_valve_flow_area (theta , r, R)
close_angle = 2*asin(r/R); % radians
psi = close_angle - deg2rad(theta); % take psi to be the angle at the end of the free stroke
psi = max(psi, 0);
% Function written by Tom Danvers , 2026
% Implements the ball valve model from Erdelyi et al.
a = R ^2 - r ^2; b = r ^2 - a * tan ( psi /2) ^2;

if b <= 0
    A = 0;
    return
end

term1 = - sqrt ( a * b ) * sin ( psi ) ;
term2 = r ^2 * ( cos ( psi ) +1) * asin ( sqrt ( b ) / r ) ;

A = term1 + term2 ;
end

