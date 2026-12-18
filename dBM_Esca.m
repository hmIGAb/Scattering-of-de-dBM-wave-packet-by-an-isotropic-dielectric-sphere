clear; close all; % clc;

eps0 = 8.854e-12; % Permittivity
mu0  = (4*pi)*1e-7; % Permeability
c0   = 1 / sqrt(eps0 * mu0); % Speed of light
eta0 = sqrt(mu0 / eps0); % Impedance
E0 = 1; % Amplitude of electric field

sizeP = 1/4;
beta   = 1/2; % Normalized speed

Th = acos(beta);
Ph = 0;

t = (-2000:2:5000)/1000*1e-12;

tol =1e4;
N_varth = 161;

% Fundamental spectral parameters
lambda0 = 13e-6; % Wavelength 
nu0     = c0 / lambda0; % Frequency
Omega0  = 2 * pi * nu0; % Spectral parameter

gamma  = 1 / sqrt(1 - beta^2); 
omegaC = gamma * Omega0; % Angular frequency
omega1 = omegaC * (1 - beta); % Lower limit
omega2 = omegaC * (1 + beta); % Upper limit
kC     = beta * c0 * omegaC / c0^2; % Carrier axial wavenumber

lambda1 = 2*pi*c0/omega2;
lambdaC = 2*pi*c0/omegaC;
lambda2 = 2*pi*c0/omega1;

a = sizeP * lambda0; % Radius of the sphere
R = 100*lambda2;

omega = @(z) omegaC + gamma * Omega0  * beta * cos(z); % Angular frequency
kX    = @(z) Omega0 / c0 * sin(z); % x wavenumber
kZ    = @(z) kC + gamma * Omega0 / c0 * cos(z); % z wavenumber
k     = @(z) omega(z) / c0;

% => Definition of W(vartheta) ============================================
sigma = 0.1 * Omega0; % Standard deviation
q    = gamma * beta * Omega0 / sigma;
Nz   = 2 * pi * exp(-q^2 / 4) * besseli(0,q^2 / 4); 
W    = @(z) 1 / Nz * exp( - q^2 / 2 * cos(z).^2);

% => Mie ==================================================================

if sizeP==1
    N_Mie = 20; 
elseif sizeP==0.50
    N_Mie = 15; 
elseif sizeP==0.25
    N_Mie = 10; 
end

varth_0 = acos(sqrt(2*log(tol))/abs(q));
varth = [linspace(varth_0,pi-varth_0,N_varth)];

omega_varth = omega(varth);
nu_varth    = omega_varth / (2*pi);
Theta_varth = acos((beta + cos(varth)) ./ (1 + beta * cos(varth)));

[eps_In,mu_In] = fun_parameters(nu_varth);

k0     = k(varth); % Wavenumber - outside
k_In   = k0 .* sqrt(eps_In) .* sqrt(mu_In); % Wavenumber - inside
eta_In = eta0 * sqrt(mu_In) ./ sqrt(eps_In); % Impedance - outside

Fsca_th = zeros(1,length(varth));
Fsca_ph = zeros(1,length(varth));

Esca_th_1 = zeros(length(varth),length(t));
Esca_ph_1 = zeros(length(varth),length(t));

Esca_th_2 = zeros(length(varth),length(t));
Esca_ph_2 = zeros(length(varth),length(t));

for jj=1:1:length(varth)
    for n=1:1:N_Mie
        for m = 1:2:n
            % disp([n,m]);
            D_mn = (2 * n + 1) / (2 * n * (n + 1)) * exp(gammaln(n-m+1) - gammaln(n+m+1));
            % => Incident signal
            % Incident coefficients Aemn1 & Bomn1
            [pi_mn,tau_mn] = fun_PImn_TAUmn(m,n,Theta_varth(jj));
            A_emn1 = -4*(1i)^n.*tau_mn*E0; 
            B_omn1 = +4*(1i)^(n-1).*pi_mn*E0;
        % => Scattered signal 
            % Scattered coefficients A_emn3 & B_omn3
            [cn,en] = TSingleISO(n,a,k0(jj),k_In(jj),eta0,eta_In(jj));
            A_emn3 = D_mn * cn .* A_emn1;
            B_omn3 = D_mn * en .* B_omn1;
            [f_emn,f_omn,g_emn,g_omn]  = fun_Fsmn_Gsmn(m,n,Th,Ph);
            
            % Far zone scattering amplitude
            THETAsca = (-1i)^n*(-1i*A_emn3*f_emn + B_omn3*g_omn);
            PHIsca   = (-1i)^n*(+1i*A_emn3*g_emn + B_omn3*f_omn);

            Fsca_th(jj) = Fsca_th(jj) + 1/k0(jj)*(THETAsca);
            Fsca_ph(jj) = Fsca_ph(jj) + 1/k0(jj)*(PHIsca);

            % No propagation (@ r=0)
            Esca_th_1(jj,:) = Esca_th_1(jj,:) + ...
                W(varth(jj)) * exp(- 1i * t * omega(varth(jj))) * Fsca_th(jj) / (R);
            Esca_ph_1(jj,:) = Esca_ph_1(jj,:) + ...
                W(varth(jj)) * exp(- 1i * t * omega(varth(jj))) * Fsca_ph(jj) / (R); 

            % Propagartion (@ r=R)
            Esca_th_2(jj,:) = Esca_th_2(jj,:) + ...
                W(varth(jj)) * exp(- 1i * t * omega(varth(jj))) * Fsca_th(jj) * exp(1i*k0(jj)*R) / (R);
            Esca_ph_2(jj,:) = Esca_ph_2(jj,:) + ...
                W(varth(jj)) * exp(- 1i * t * omega(varth(jj))) * Fsca_ph(jj) * exp(1i*k0(jj)*R) / (R); 
        end
    end
end

U = 4*pi/(eta0*beta*omegaC)*trapz(varth,...
    (W(varth).^2)./sin(varth).*(abs(Fsca_th).^2 + abs(Fsca_ph).^2)); 

% Complex fields vs time
Esca_th_C1 = 2*(trapz(varth,Esca_th_1,1));
Esca_ph_C1 = 2*(trapz(varth,Esca_ph_1,1));


Esca_th_C2 = 2*(trapz(varth,Esca_th_2,1));
Esca_ph_C2 = 2*(trapz(varth,Esca_ph_2,1));

% Time averaged Poynting vector
Psca_C1    = 1/(2*eta0)*(abs(Esca_th_C1).^2 + abs(Esca_ph_C1).^2);
Psca_C2    = 1/(2*eta0)*(abs(Esca_th_C2).^2 + abs(Esca_ph_C2).^2);

% Real fiels vs time
Esca_th_t1 = real(Esca_th_C1);
Esca_ph_t1 = real(Esca_ph_C1);

Esca_th_t2 = real(Esca_th_C2);
Esca_ph_t2 = real(Esca_ph_C2);

% Instantaneous Poynting vector
Psca_t1 = 1/eta0*(abs(Esca_th_t1).^2 + abs(Esca_ph_t1).^2);
Psca_t2 = 1/eta0*(abs(Esca_th_t2).^2 + abs(Esca_ph_t2).^2);

% Energy
U_t1 = trapz(t,R^2*Psca_t1);
U_C1 = trapz(t,R^2*Psca_C1);

U_t2 = trapz(t,R^2*Psca_t2);
U_C2 = trapz(t,R^2*Psca_C2);


