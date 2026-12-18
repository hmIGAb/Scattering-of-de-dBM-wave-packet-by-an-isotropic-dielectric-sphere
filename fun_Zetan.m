function zeta_n = fun_Zetan(n,x,l)
% Zetan: (1/x) * d[x*z_n(x)]/dx

zeta_n = (n+1)./x .* fun_Zn(n,x,l) ...
         - fun_Zn(n+1,x,l);

end