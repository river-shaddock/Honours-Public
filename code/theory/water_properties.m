T = 2.5; % degrees C

T_lab = 20; % degrees C
R_tank = 0.975/2; % metres

% % Initial configuration 0
% d_tank = 0.291; % metres
% m_salt = 3.3037; % kg
% m_fresh = pi * R_tank^2 * d_tank * gsw_rho(0,T_lab,0);
% S_A = m_salt/(m_salt+m_fresh) * 1000
% 
% % Initial configuration 1
% d_tank = 0.216; % metres
% m_salt = 2.5016; % kg
% m_fresh = pi * R_tank^2 * d_tank * gsw_rho(0,T_lab,0) + 9.713;
% S_A = m_salt/(m_salt+m_fresh) * 1000
% rho = gsw_rho(S_A,T,0)

S_A = 15 %[output:4aae4c8e]

kviscosity = SW_Kviscosity(T,'C',S_A,'ppt') %[output:66937b0e]

%%
% Nondimensional quantities
Pr = SW_Prandtl(T,'C',S_A,'ppt') % Prandtl number %[output:332595b2]

%%
% Thermal diffusivity
kappa = SW_Diffusivity(T,'C',S_A,'ppt') %[output:8d5a88c6]
%%
% Schmidt number
D = 18e-10 %[output:6387d557]
Sc = kviscosity / D %[output:91053d3c]
%%
% Swirling flow Alfredsson 2024
omega = 1.5; % ice rotation rate
ice_R = 0.25;
delta_visc = sqrt(kviscosity / omega);
delta_visc_mm = delta_visc * 1000 %[output:9fc47d98]
end_trans_region_nondim = 600;
end_trans_region_m = end_trans_region_nondim * delta_visc %[output:5b280951]
R_edge = ice_R / delta_visc %[output:14628ac2]
Re_edge = R_edge^2 %[output:6e300dbf]

instability_lingwood_R = 510;
instability_radius_mm = instability_lingwood_R * delta_visc_mm %[output:52fe6e76]

instability_xie_R = sqrt(51735);
instability_radius_xie_mm = instability_xie_R * delta_visc_mm %[output:8b8f5797]

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"onright"}
%---
%[output:4aae4c8e]
%   data: {"dataType":"textualVariable","outputData":{"name":"S_A","value":"15"}}
%---
%[output:66937b0e]
%   data: {"dataType":"textualVariable","outputData":{"name":"kviscosity","value":"1.6680e-06"}}
%---
%[output:332595b2]
%   data: {"dataType":"textualVariable","outputData":{"name":"Pr","value":"12.0616"}}
%---
%[output:8d5a88c6]
%   data: {"dataType":"textualVariable","outputData":{"name":"kappa","value":"1.3829e-07"}}
%---
%[output:6387d557]
%   data: {"dataType":"textualVariable","outputData":{"name":"D","value":"1.8000e-09"}}
%---
%[output:91053d3c]
%   data: {"dataType":"textualVariable","outputData":{"name":"Sc","value":"926.6553"}}
%---
%[output:9fc47d98]
%   data: {"dataType":"textualVariable","outputData":{"name":"delta_visc_mm","value":"1.0629"}}
%---
%[output:5b280951]
%   data: {"dataType":"textualVariable","outputData":{"name":"end_trans_region_m","value":"0.6378"}}
%---
%[output:14628ac2]
%   data: {"dataType":"textualVariable","outputData":{"name":"R_edge","value":"235.1971"}}
%---
%[output:6e300dbf]
%   data: {"dataType":"textualVariable","outputData":{"name":"Re_edge","value":"5.5318e+04"}}
%---
%[output:52fe6e76]
%   data: {"dataType":"textualVariable","outputData":{"name":"instability_radius_mm","value":"542.0986"}}
%---
%[output:8b8f5797]
%   data: {"dataType":"textualVariable","outputData":{"name":"instability_radius_xie_mm","value":"241.7689"}}
%---
