function [eps,mu] = fun_parameters(v)
% Constants
eps0 = 8.854e-12; % Permittivity
mu0  = (4*pi)*10^(-7); % Permeability
c0    = 1/sqrt(eps0*mu0); % Speed of light

% Relative Permittivity : Lorentz Model : SiC
eps_inf= 6.7; 
v0_eps = c0/(12.65e-6); % ~ 2.37e13;
ve     = 4.33e13;
d_eps  = 1.43e11;
eps = (eps_inf + ve^2./(v0_eps^2 - v.^2 - 1i*d_eps*v));
% Relative Permeability : Constant
mu  =  ones(size(v));

end