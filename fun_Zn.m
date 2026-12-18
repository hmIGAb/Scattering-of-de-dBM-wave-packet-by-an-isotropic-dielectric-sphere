function [z_n] = fun_Zn(n,x,l)
% Spherical Bessel functions

if l==1 % Spherical Bessel function of the first kind j_n(x)
    z_n=besselj(n + 0.5, x) .* sqrt(pi / (2 * x));
elseif l==2 % Spherical Bessel function of the second kind y_n(x)
    z_n=bessely(n + 0.5, x) .* sqrt(pi / (2 * x));
elseif l==3 % Spherical Hankel function of the first kind h_n^1(x)
    z_n=besselh(n+0.5,1,x) .* sqrt(pi / (2 * x));
elseif l==4 % Spherical Hankel function of the second kind h_n^2(x)
    z_n=besselh(n+0.5,2,x) .* sqrt(pi / (2 * x));
end

end

