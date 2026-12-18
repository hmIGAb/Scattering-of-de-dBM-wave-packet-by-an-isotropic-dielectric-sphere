function [pi_mn,tau_mn] = fun_PImn_TAUmn(m,n,theta)

pi_mn =m*fun_P_mn(m,n,cos(theta))./sin(theta);
tau_mn= fun_dP_mn(m,n,cos(theta));

% theta = 0
if m == 1
    pi_mn(theta==0)  = n*(n+1)/2;
    tau_mn(theta==0) = n*(n+1)/2;
elseif m > 1
    pi_mn(theta==0) = 0;
    tau_mn(theta==0) = 0;
end

% theta = pi
if m == 1
    pi_mn(theta==pi)  = -n*(n+1)*(-1)^n/2;
    tau_mn(theta==pi) = +n*(n+1)*(-1)^n/2;
elseif m > 1
    pi_mn(theta==pi) = 0;
    tau_mn(theta==pi) = 0;
end

end