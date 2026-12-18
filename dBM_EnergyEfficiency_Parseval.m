
eps0 = 8.854e-12; % Permittivity
mu0  = (4*pi)*1e-7; % Permeability
c0   = 1 / sqrt(eps0 * mu0); % Speed of light
eta0 = sqrt(mu0 / eps0); % Impedance
E0   = 1; % Amplitude of electric field

sizeP = 1/4; % a = sizeP*lambda0
beta  = 1/2; % 1/sqrt(2); % sqrt(3)/2;  

tol=1e4;
N_varth = 161;

sizeP_vec = [1.0, 5.0, 10];
DTh       = [ 30,  20, 18]*pi/180;
DPh       = [ 40,  10,  8]*pi/180;
indexP=sizeP_vec==sizeP;

if sizeP < 1 
    th = linspace(0,1*pi,4*12+1);
    ph = linspace(0,2*pi,4*12+1);
else
    th1 = linspace(0,acos(beta)-DTh(indexP),15);
    th2 = linspace(acos(beta)-DTh(indexP),acos(beta)+DTh(indexP),63);
    th3 = linspace(acos(beta)+DTh(indexP),pi,25);
    th = [th1,th2(2:end),th3(2:end)];

    ph1 = linspace(0,DPh(indexP),21);
    ph2 = linspace(DPh(indexP),pi/2,6);
    ph3 = linspace(pi/2,pi-DPh(indexP),6);
    ph4 = linspace(pi-DPh(indexP),pi,21);
    ph5 = [ph1,ph2(2:end),ph3(2:end),ph4(2:end)];
    ph  = [ph5,ph5(2:end)+pi];
end

[Ph,Th] = meshgrid(ph,th);

if sizeP==1
    N_Mie = 20; 
elseif sizeP==0.50
    N_Mie = 15; 
elseif sizeP==0.25
    N_Mie = 10; 
end

% Fundamental spectral parameters of dBM ==================================
lambda0 = 13e-6; % 13e-6; % 12.65e-6; % Wavelength 
nu0     = c0 / lambda0; % Frequency
Omega0  = 2 * pi * nu0; % Spectral parameter
gamma   = 1 / sqrt(1 - beta^2);
omegaC  = gamma * Omega0; % Angular frequency
omega1  = omegaC * (1 - beta); 
omega2  = omegaC * (1 + beta); 
kC      = beta * c0 * omegaC / c0^2; % Carrier axial wavenumber

lambda1 = 2*pi*c0/omega2;
lambdaC = 2*pi*c0/omegaC;
lambda2 = 2*pi*c0/omega1;

a = sizeP * lambda0; % Radius of the sphere
R = 100*lambda2;

omega = @(z) omegaC + gamma * Omega0 * beta * cos(z);
kX    = @(z) Omega0 / c0 * sin(z); % x wavenumber
kZ    = @(z) kC + gamma * Omega0 / c0 * cos(z); % z wavenumber

% => Function W ===========================================================
sigma = 0.1 * Omega0; % Standard deviation
q     = gamma * beta * Omega0 / sigma;
Nz    = 2 * pi * exp(-q^2 / 4) * besseli(0,q^2 / 4); % Analytical
W     = @(z) 1 / Nz * exp( - q^2 / 2 * cos(z).^2);

% => Compute U_0 ==========================================================
x = 0; y = 0;  z = 0; 
t_inc = linspace(-1,1,1000)*1e-12;
N_varth0 = 1000;
varth_inc   = linspace(0,2 * pi,N_varth0); 

[T,VarTh_inc] = meshgrid(t_inc,varth_inc);
X = ones(size(VarTh_inc))*x;
Y = ones(size(VarTh_inc))*y;
Z = ones(size(VarTh_inc))*z;

k_dot_r = kX(VarTh_inc) .* X + kZ(VarTh_inc) .* Z;

Einc_y  = W(VarTh_inc) .* exp(1i*(k_dot_r - T .* omega(VarTh_inc)));
Hinc_x  = 1/mu0 * W(VarTh_inc)./omega(VarTh_inc).*(-kZ(VarTh_inc)) .* exp(1i*(k_dot_r - T .* omega(VarTh_inc)));
Hinc_z  = 1/mu0 * W(VarTh_inc)./omega(VarTh_inc).*(+kX(VarTh_inc)) .* exp(1i*(k_dot_r - T .* omega(VarTh_inc)));

Einc_y = real(trapz(varth_inc,Einc_y,1));
Hinc_x = real(trapz(varth_inc,Hinc_x,1));
Hinc_z = real(trapz(varth_inc,Hinc_z,1));

Pinc_x = +Einc_y.*Hinc_z;
Pinc_z = -Einc_y.*Hinc_x;

tU_0 = trapz(t_inc,Pinc_z);

% => Mie ==================================================================

varth_0 = acos(sqrt(2*log(tol))/abs(q));
varth = [linspace(varth_0,pi-varth_0,N_varth)];

W_varth = W(varth);
omega_varth = omega(varth);
nu_varth = omega_varth / (2*pi);
k0 = omega_varth / c0; % Wavenumber - outside
Theta_varth = acos((beta + cos(varth)) ./ (1 + beta * cos(varth)));

[eps_In,mu_In] = fun_parameters(nu_varth);

k_In   = k0 .* sqrt(eps_In) .* sqrt(mu_In); % Wavenumber - inside
eta_In = eta0 * sqrt(mu_In) ./ sqrt(eps_In); % Impedance - outside

A_emn1 = zeros(N_Mie,N_Mie,length(varth));
B_omn1 = zeros(N_Mie,N_Mie,length(varth));

A_emn3 = zeros(N_Mie,N_Mie,length(varth));
B_omn3 = zeros(N_Mie,N_Mie,length(varth));

C_emn = zeros(N_Mie,N_Mie,length(varth));
D_omn = zeros(N_Mie,N_Mie,length(varth));

n_mode=[];
m_mode=[];

for n=1:1:N_Mie
    for m = 1:2:n
        n_mode(end+1)=n;
        m_mode(end+1)=m;
        for kk=1:1:length(varth)
            % => Incident signal
            % Incident coefficients Aemn1 & Bomn1
            [pi_mn,tau_mn] = fun_PImn_TAUmn(m,n,Theta_varth(kk));
            A_emn1(n,m,kk) = -4*(1i)^n.*tau_mn*E0; 
            B_omn1(n,m,kk) = +4*(1i)^(n-1).*pi_mn*E0;

            [cn,en,in11,in22] = TInAndScaCoeff(n,a,k0(kk),k_In(kk),eta0,eta_In(kk));
            
            % Scattered coefficients
            A_emn3(n,m,kk) = cn .* A_emn1(n,m,kk);
            B_omn3(n,m,kk) = en .* B_omn1(n,m,kk);

            % Inside Coefficients
            C_emn(n,m,kk)  = in11 .* A_emn1(n,m,kk);
            D_omn(n,m,kk)  = in22 .* B_omn1(n,m,kk);

        end
    end
end

D_mn = (2*n_mode + 1)./(2*n_mode.*(n_mode + 1)).*exp(gammaln(n_mode-m_mode+1) - gammaln(n_mode+m_mode+1));

tU_D  = zeros(length(th),length(ph)); % differential scattering energy
tU_a1 = zeros(length(th),length(ph)); % absorption energy
tU_a2 = zeros(length(th),length(ph)); % absorption energy

% =========================================================================
for ii=1:1:length(th)
    for jj=1:length(ph)
        Fsca_th = zeros(1,length(varth)); Fsca_ph = zeros(1,length(varth)); 

        Ea1_th = zeros(1,length(varth)); Ea1_ph = zeros(1,length(varth));
        Ha1_th = zeros(1,length(varth)); Ha1_ph = zeros(1,length(varth));  

        Ea2_th = zeros(1,length(varth)); Ea2_ph = zeros(1,length(varth));
        Ha2_th = zeros(1,length(varth)); Ha2_ph = zeros(1,length(varth));   
        for p = 1:length(n_mode)
            m=m_mode(p);
            n=n_mode(p);
            % Angle dependent functions
            [f_emn,f_omn,g_emn,g_omn]  = fun_Fsmn_Gsmn(m,n,Th(ii,jj),Ph(ii,jj));
            for kk=1:1:length(varth)

                % Coefficients
                Ae1=D_mn(p)*A_emn1(n,m,kk); Bo1=D_mn(p)*B_omn1(n,m,kk) ;
                Ae3=D_mn(p)*A_emn3(n,m,kk); Bo3=D_mn(p)*B_omn3(n,m,kk);
                Ce =D_mn(p)*C_emn(n,m,kk);  Do =D_mn(p)*D_omn(n,m,kk); 

                % Far zone scattering amplitude
    
                Fsca_th(kk) = Fsca_th(kk) + 1/k0(kk)*((-1i)^n*(-1i*Ae3*f_emn + Bo3*g_omn));
                Fsca_ph(kk) = Fsca_ph(kk) + 1/k0(kk)*((-1i)^n*(+1i*Ae3*g_emn + Bo3*f_omn));
                
                % Fields @ r=a (outside)
                z1Out=fun_Zn(n,k0(kk)*a,1); zeta1Out=fun_Zetan(n,k0(kk)*a,1);
                z3Out=fun_Zn(n,k0(kk)*a,3); zeta3Out=fun_Zetan(n,k0(kk)*a,3);
    
                Ea1_th(kk) = Ea1_th(kk) + (...
                    (+Ae1*z1Out*f_emn + Bo1*zeta1Out*g_omn) + ...
                    (+Ae3*z3Out*f_emn + Bo3*zeta3Out*g_omn) );
                Ea1_ph(kk) = Ea1_ph(kk) + (...
                    (-Ae1*z1Out*g_emn + Bo1*zeta1Out*f_omn) + ...
                    (-Ae3*z3Out*g_emn + Bo3*zeta3Out*f_omn) );

                Ha1_th(kk) = Ha1_th(kk) + (-1i/eta0)*(...
                    (+Ae1*zeta1Out*g_emn + Bo1*z1Out*f_omn) + ...
                    (+Ae3*zeta3Out*g_emn + Bo3*z3Out*f_omn) );
                Ha1_ph(kk) = Ha1_ph(kk) + (-1i/eta0)*(...
                    (+Ae1*zeta1Out*f_emn - Bo1*z1Out*g_omn) + ...
                    (+Ae3*zeta3Out*f_emn - Bo3*z3Out*g_omn) );

                % Fields @ r=a (inside)
                z1In=fun_Zn(n,k_In(kk)*a,1); zeta1In=fun_Zetan(n,k_In(kk)*a,1);

                Ea2_th(kk) = Ea2_th(kk) + (+Ce*z1In*f_emn + Do*zeta1In*g_omn);
                Ea2_ph(kk) = Ea2_ph(kk) + (-Ce*z1In*g_emn + Do*zeta1In*f_omn);

                Ha2_th(kk) = Ha2_th(kk) + (-1i/eta_In(kk))*(+Ce*zeta1In*g_emn + Do*z1In*f_omn);
                Ha2_ph(kk) = Ha2_ph(kk) + (-1i/eta_In(kk))*(+Ce*zeta1In*f_emn - Do*z1In*g_omn);

            end
        end
        % Angular scattered energy density
        tU_D(ii,jj) = 4*pi/(eta0*beta*omegaC)*trapz(varth,...
            (W_varth.^2)./sin(varth).*(abs(Fsca_th).^2 + abs(Fsca_ph).^2));
        tU_a1(ii,jj) = -4*pi*a^2/(beta*omegaC)*trapz(varth,...
            (W_varth.^2)./sin(varth).*real(Ea1_th.*conj(Ha1_ph) - Ea1_ph.*conj(Ha1_th)));
        tU_a2(ii,jj) = -4*pi*a^2/(beta*omegaC)*trapz(varth,...
            (W_varth.^2)./sin(varth).*real(Ea2_th.*conj(Ha2_ph) - Ea2_ph.*conj(Ha2_th)));
    end
end

% =========================================================================
% Differential scattering energy efficiency
tQ_D = 4*tU_D/(tU_0*a^2);

% Total scattering energy efficiency
tW_s = trapz(ph,trapz(th,tU_D.*sin(Th),1));
tQ_s = 1/(pi*a^2*tU_0)*tW_s;

% Absorption energy efficiency
tW_a1 = trapz(ph,trapz(th,tU_a1.*sin(Th),1));
tQ_a1 = 1/(pi*a^2*tU_0)*tW_a1;

tW_a2 = trapz(ph,trapz(th,tU_a2.*sin(Th),1));
tQ_a2 = 1/(pi*a^2*tU_0)*tW_a2;

% Extinction energy efficiency
tQ_x1 = tQ_s + tQ_a1;
tQ_x2 = tQ_s + tQ_a2;

disp([tQ_a1,tQ_a2,tQ_a1-tQ_a2]);
disp([tQ_x1,tQ_s,tQ_a1]);