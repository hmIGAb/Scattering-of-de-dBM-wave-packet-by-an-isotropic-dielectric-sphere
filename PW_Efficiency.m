clear; close all; clc;

% => Constants ============================================================
eps0 = 8.854e-12; 
mu0 = (4*pi)*10^(-7); 
eta0 = sqrt(mu0/eps0); 
c0 = 1/sqrt(eps0*mu0);

sizeP = 1/4;
beta = 1/2; 

sizeP_vec = [1, 5, 10];
th_mid    = [25,20, 5]*pi/180;

size_th = 12*4+1;
if sizeP<1
    th=linspace(0,pi,size_th);
else
    th1=linspace(0,th_mid(sizeP==sizeP_vec),(size_th+1)/2);
    th2=linspace(th_mid(sizeP==sizeP_vec),pi,(size_th+1)/2);
    th = [th1,th2(2:end)];
end

size_ph = 12*4+1;
ph=linspace(0,2*pi,size_ph);

[Ph,Th] = meshgrid(ph,th);

% => Fundamental spectral parameters of dBM ===============================
lambda0 = 13e-6; % 13e-6; % Wavelength 
nu0     = c0 / lambda0; % Frequency
Omega0  = 2 * pi * nu0; % Spectral parameter
gamma   = 1 / sqrt(1 - beta^2);
omegaC  = gamma * Omega0; % Angular frequency
omega1  = omegaC * (1 - beta); 
omega2  = omegaC * (1 + beta); 

a = sizeP * lambda0; % Radius of the sphere

% => Parameters of the plane wave of frequency omegaC =====================
nuC = omegaC/(2*pi);  % frequency
kC = omegaC/c0; % wavenumber

aS = 0; aP = 1;
E02 = abs(aS)^2 + abs(aP)^2;

if sizeP==1
    N = 20; 
elseif sizeP==0.5 
    N = 15; 
elseif sizeP==0.25
    N = 10;
end

n_vec=1:1:N;
D1n_vec=(2*n_vec+1)./(2*n_vec.^2.*(n_vec+1).^2);

% => Initialise vectors
vec_Sz_1_N   = zeros(1,N);
mat_Sz_th_ph = zeros(size(Th));

cn_vec = vec_Sz_1_N; 
en_vec = vec_Sz_1_N;
Q_D    = mat_Sz_th_ph; 

% => Material
[epsIn,muIn] = fun_parameters(nuC);
etaIn = sqrt(muIn/epsIn)*eta0;
kIn   = kC*sqrt(epsIn)*sqrt(muIn);

% => Compute T-matrix (independent of orientation)
for n=1:N 
    [cn_vec(n),en_vec(n)]=TSingleISO(n,a,kC,kIn,eta0,etaIn);
end

Ae1_vec=-2*n_vec.*(n_vec+1).*(1i).^n_vec*aP;
Ao1_vec=+2*n_vec.*(n_vec+1).*(1i).^n_vec*aS;
Be1_vec=-1i*Ao1_vec;
Bo1_vec=+1i*Ae1_vec;

% => Energy
for ii=1:length(th) % Number of rows
    for jj=1:length(ph) % Number of columns
        fe_vec=vec_Sz_1_N; fo_vec=vec_Sz_1_N; ge_vec=vec_Sz_1_N; go_vec=vec_Sz_1_N;
        for n=1:N
            [fe_vec(n),fo_vec(n),ge_vec(n),go_vec(n)]=fun_Fsmn_Gsmn(1,n,Th(ii,jj),Ph(ii,jj));
        end
        % => Scattering coefficients
        Ae3_vec=Ae1_vec.*cn_vec;
        Ao3_vec=Ao1_vec.*cn_vec;
        Be3_vec=Be1_vec.*en_vec;
        Bo3_vec=Bo1_vec.*en_vec;
        % => Field F = [F_th,F_ph] 
        F_th = 1/(kC)*... % Theta component
            sum((-1i).^n_vec.*D1n_vec.*...
                (-1i*Ae3_vec.*fe_vec + Be3_vec.*ge_vec ...
                 -1i*Ao3_vec.*fo_vec + Bo3_vec.*go_vec));
        F_ph = 1/(kC)*... % Phi component
            sum((-1i).^n_vec.*D1n_vec.*...
                (+1i*Ae3_vec.*ge_vec + Be3_vec.*fe_vec ...
                 +1i*Ao3_vec.*go_vec + Bo3_vec.*fo_vec));

        Q_D(ii,jj) = 4/(E02*a^2)*(abs(F_th).^2 + abs(F_ph).^2);
    end
end

Q_s = 2/(kC^2*a^2)*sum((2*n_vec+1).*(abs(cn_vec).^2 + abs(en_vec).^2));
Q_x = -2/(kC^2*a^2)*real(sum((2*n_vec+1).*(cn_vec+en_vec)));
Q_a = Q_x-Q_s;

Q_s1 = 1/(4*pi)*trapz(ph,trapz(th,Q_D.*sin(Th),1));

disp([Q_x,Q_s,Q_a]);