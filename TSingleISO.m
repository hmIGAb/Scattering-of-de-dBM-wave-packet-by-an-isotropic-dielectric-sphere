function [t11,t22]=TSingleISO(n,a,kOut,kIn,etaOut,etaIn)

Z1Out=fun_Zn(n,kOut*a,1); % j(k0*a)
Z3Out=fun_Zn(n,kOut*a,3); % h(k0*a)

Zeta1Out=fun_Zetan(n,kOut*a,1); % zeta(1)(k0a)
Zeta3Out=fun_Zetan(n,kOut*a,3); % zeta(3)(k0*a)


Z1In    = fun_Zn(n,kIn*a,1); % j(kIn*a)
Zeta1In = fun_Zetan(n,kIn*a,1); % zeta(1)(kIn*a)

% Scattering coefficients
t11=(Z1Out*Zeta1In*etaOut - Z1In*Zeta1Out*etaIn) / ...
    (Z1In*Zeta3Out*etaIn - Z3Out*Zeta1In*etaOut);
t22=(Z1Out*Zeta1In*etaIn  - Z1In*Zeta1Out*etaOut)/ ...
    (Z1In*Zeta3Out*etaOut - Z3Out*Zeta1In*etaIn);

end