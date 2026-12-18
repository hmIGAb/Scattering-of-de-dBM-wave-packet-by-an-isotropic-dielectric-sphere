function [P] = fun_P_mn(m,n,x)
p=(-1)^m*legendre(n,x);
P=p(m+1);
end