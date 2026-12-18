clear; close all; clc;

% => Constants ============================================================
eps0 = 8.854e-12; 
mu0 = (4*pi)*10^(-7); 
eta0 = sqrt(mu0/eps0); 
c0 = 1/sqrt(eps0*mu0);

sizeP = 1/4; 
beta = 1/2; 

sizeP_vec = [1,  5, 10];
th_mid    = [25, 20, 5]*pi/180;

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

v_min = 10e12; v_max=45e12;

% => Fundamental spectral parameters of dBM ===============================
lambda0 = 13e-6; % 13e-6; % Wavelength 
nu0     = c0 / lambda0; % Frequency
Omega0  = 2 * pi * nu0; % Spectral parameter
gamma   = 1 / sqrt(1 - beta^2);
omegaC  = gamma * Omega0; % Angular frequency
omega1  = omegaC * (1 - beta); 
omega2  = omegaC * (1 + beta); 

lambda_max = 2*pi*c0/omega1;
a = sizeP * lambda0; % Radius of the sphere
R = 100*lambda_max;

aS = 0; aP = 1;
E02=abs(aS)^2+abs(aP)^2;
if sizeP==1
    N = 20; 
elseif sizeP==0.5
    N = 12; 
elseif sizeP==0.25
    N = 10; 
end

% => Parameters of the pulse with fequency omegaC =========================
nuC = omegaC/(2*pi);  % frequency
sigma = 1/(0.1*Omega0); % standard deviation
duration = 1000*sigma; % duration
dt = 1/(200*nuC); 
peaktime = R/c0 + 3*sigma; % delay
t = (0:dt:duration)-peaktime; Q = length(t); % sample frequency

pulse_fun = @(t) exp(-1i*omegaC*t).*exp(-t.^2/(2*sigma^2)); % Pulse
% Pulse at z=0
inc_z0 = pulse_fun(t);
% Fourier Transform
ft_pulse_vec = conj(fft(conj(inc_z0))); % FFT
Coeff_vec    = ft_pulse_vec; % Coefficients

% Frequency
dv     = 1/(dt*Q); 
v_vec  = (0:1:Q-1) * dv; % Frequency vector
k0_vec = 2*pi*v_vec/c0; % Free space wavenumber for all frequencies v_vec

index_val = find(v_vec>=v_min & v_vec<=v_max); 

% => Material =============================================================
[epsIn_vec,muIn_vec]=fun_parameters(v_vec);

% => Incident field =======================================================

n_vec=1:1:N;
D1n_vec=(2*n_vec+1)./(2*n_vec.^2.*(n_vec+1).^2);
% Mie coefficients
Ae1_vec=-2*n_vec.*(n_vec+1).*(1i).^n_vec*aP;
Ao1_vec=+2*n_vec.*(n_vec+1).*(1i).^n_vec*aS;
Be1_vec=-1i*Ao1_vec;
Bo1_vec=+1i*Ae1_vec;
% Incident energy
tU_inc = (abs(aS)^2 + abs(aP)^2)*sigma*sqrt(pi)/2/eta0;
% => Initialise vectors
vec_Sz_1_Q=zeros(1,Q);
vec_Sz_1_N=zeros(1,N);
mat_Sz_val_N = zeros(length(index_val),N);
mat_Sz_th_ph = zeros(size(Th));

cn_mat=mat_Sz_val_N; en_mat=mat_Sz_val_N;
tU_D= mat_Sz_th_ph; % Energy, left-handed component

% => Compute T-matrix (independent of orientation) ========================
for q=1:length(index_val) % All frequencies
    % => Frequency
    k0_q=k0_vec(index_val(q)); % Wavenumber, outisde
    % => Sphere
    epsIn   = epsIn_vec(index_val(q));
    muIn    = muIn_vec(index_val(q));
    etaIn_q = sqrt(muIn/epsIn)*eta0; % Impedance 
    kIn_q   = k0_q*sqrt(epsIn)*sqrt(muIn);
    for n=1:N 
        [cn_mat(q,n),en_mat(q,n)]=TSingleISO(n,a,k0_q,kIn_q,eta0,etaIn_q);
    end
end

% => Energy ===============================================================
for ii=1:length(th) % Number of rows
    for jj=1:length(ph)
        % => Orientation
        % => Angle-dependent functions
        fe_vec=vec_Sz_1_N; fo_vec=vec_Sz_1_N; ge_vec=vec_Sz_1_N; go_vec=vec_Sz_1_N;
        for n=1:N
            [fe_vec(n),fo_vec(n),ge_vec(n),go_vec(n)]=fun_Fsmn_Gsmn(1,n,Th(ii,jj),Ph(ii,jj));
        end
        % Initialise vectors
        E_th_v0=vec_Sz_1_Q; E_ph_v0=vec_Sz_1_Q;
        for q=1:length(index_val) % All frequencies
            % Frequency
            k0_q=k0_vec(index_val(q)); 
            Coeff_q=Coeff_vec(index_val(q)); % Coefficient
            % => Scattering coefficients
            cn_vec=cn_mat(q,:); en_vec=en_mat(q,:);
            Ae3_vec=Ae1_vec.*cn_vec;
            Ao3_vec=Ao1_vec.*cn_vec;
            Be3_vec=Be1_vec.*en_vec;
            Bo3_vec=Bo1_vec.*en_vec;
            % => Field F = [F_th,F_ph] 
            F_th_v = 1/(k0_q)*Coeff_q*... % Theta component
                sum((-1i).^n_vec.*D1n_vec.*...
                    (-1i*Ae3_vec.*fe_vec + Be3_vec.*ge_vec ...
                     -1i*Ao3_vec.*fo_vec + Bo3_vec.*go_vec));
            F_ph_v = 1/(k0_q)*Coeff_q*... % Phi component
                sum((-1i).^n_vec.*D1n_vec.*...
                    (+1i*Ae3_vec.*ge_vec + Be3_vec.*fe_vec ...
                     +1i*Ao3_vec.*go_vec + Bo3_vec.*fo_vec));

            % => Field E = exp(1i*k0_q*R)/R*F @ r=0
            E_th_v0(index_val(q))  = exp(1i*k0_q*R)/R * F_th_v; % theta component
            E_ph_v0(index_val(q))  = exp(1i*k0_q*R)/R * F_ph_v; % phi component
        end
        % Complex time-domain field
        E_th_C  = conj(ifft(conj(E_th_v0))); % x component
        E_ph_C  = conj(ifft(conj(E_ph_v0))); % y component
        % => Time-averaged Poynting vector
        Psca = (abs(E_th_C).^2 + abs(E_ph_C).^2)/(2*eta0); 
        tU_D(ii,jj)=trapz(t,R^2*Psca); % Right-handed component
    end
end


tQ_D = 4*tU_D/(tU_inc*a^2);
Qx=zeros(1,Q); Qs=zeros(1,Q); 

for q=1:length(index_val) % All frequencies
    % => Frequency
    k0_q=k0_vec(index_val(q)); 
    cn_vec=cn_mat(q,:); en_vec=en_mat(q,:);
    % Extinction
    Qx (index_val(q)) = -2/(k0_q^2*a^2)*...
        real(sum((2*n_vec+1).*(cn_vec+en_vec)));
    % Total Scattering
    Qs(index_val(q))=2/(k0_q^2*a^2)*(...
        sum((2*n_vec+1).*(abs(cn_vec).^2 + abs(en_vec).^2)));
end

% => Extinction efficiency
% Using frequency-domain efficiency
tQ_x = E02*dt/(2*tU_inc*Q*eta0)*sum(Qx(2:end).*abs(Coeff_vec(2:end)).^2);

% => Total Scattering 
% Using frequency-domain efficiency
tQ_s = E02*dt/(2*tU_inc*Q*eta0)*sum(Qs(2:end).*abs(Coeff_vec(2:end)).^2);

tQ_a = tQ_x-tQ_s;
tWs = trapz(ph,trapz(th,tU_D.*sin(Th),1));
tQ_s2 = 1/(pi*a^2)*tWs/tU_inc;

disp(abs(tQ_s-tQ_s2)/tQ_s);
disp([tQ_x tQ_s,tQ_a]);
