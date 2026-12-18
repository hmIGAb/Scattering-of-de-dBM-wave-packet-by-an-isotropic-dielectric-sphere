function [fe,fo,ge,go] = fun_Fsmn_Gsmn(m,n,theta,phi)
[pi_mn,tau_mn] = fun_PImn_TAUmn(m,n,theta);
fe=-pi_mn*sin(m*phi);
fo=+pi_mn*cos(m*phi);
ge=tau_mn*cos(m*phi);
go=tau_mn*sin(m*phi);
end