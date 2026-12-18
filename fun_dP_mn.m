function [dP] = fun_dP_mn(m,n,x)
% d{Pnm[cos(theta)]}/d(theta)
dP=(n-m+1).*fun_P_mn(m,n+1,x).*csc(acos(x)) - ...
    (n+1).*fun_P_mn(m,n,x).*cot(acos(x));
end