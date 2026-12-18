function [t11,t22,in11,in22]=TInAndScaCoeff(n,a,kOut,kIn,etaOut,etaIn)

Z1Out=fun_Zn(n,kOut*a,1); 
Z3Out=fun_Zn(n,kOut*a,3); 
Zeta1Out=fun_Zetan(n,kOut*a,1); 
Zeta3Out=fun_Zetan(n,kOut*a,3);

Z1In    = fun_Zn(n,kIn*a,1); 
Zeta1In = fun_Zetan(n,kIn*a,1); 

% Scattering coefficients
t11=(Z1Out*Zeta1In*etaOut - Z1In*Zeta1Out*etaIn) / ...
    (Z1In*Zeta3Out*etaIn - Z3Out*Zeta1In*etaOut);
t22=(Z1Out*Zeta1In*etaIn  - Z1In*Zeta1Out*etaOut)/ ...
    (Z1In*Zeta3Out*etaOut - Z3Out*Zeta1In*etaIn);

% Inside coefficients

in11 = (Z3Out*Zeta1Out - Z1Out*Zeta3Out)*etaIn/(Z3Out*Zeta1In*etaOut - Z1In*Zeta3Out*etaIn);

in22 = (Z3Out*Zeta1Out - Z1Out*Zeta3Out)*etaIn/(Z3Out*Zeta1In*etaIn - Z1In*Zeta3Out*etaOut);
end