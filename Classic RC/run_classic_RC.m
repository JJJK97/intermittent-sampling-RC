clear; close all; clc
addpath(genpath('../Helper'))
rng(1);

%% System
load('../System/system.mat')
sysd = ss(sysd);
K = 1;
T = feedback(sysd*K,1);
z = tf('z',sysd.Ts);

%% Encoder
epsilon = 0.01;

%% Time
t = (0:Ts:10);

%% Disturbance
f_d = 10; % Hz
d = cos(2*pi*f_d*t + rand(1)*180); % Single cosine
N1 = 1/f_d/Ts;

%% Reference
f_r = 5; % Hz
r = cos(2*pi*f_r*t); 
N2 = 1/f_r/Ts;

N = lcm(N1,N2);

%% RC design
% L
That = T;
% [A,B,C,D,phd] = zpetc(That.A,That.B,That.C,That.D,1);
% Lc = ss(A,B,C,D,Ts); % Causal L
phd = 4; % relative degree
Lc = minreal((T*z^phd)^-1);
L = Lc*z^phd;

% Buffer
Z = ss(z^(-N+phd));
Z2 = ss(z^-phd);

%% RC application
N_trials = floor(length(r)/N);

% Init
e = NaN*zeros(1,N*N_trials);
e_quantized = NaN*zeros(1,N*N_trials);

y = NaN*zeros(1,N*N_trials);
y_quantized = NaN*zeros(1,N*N_trials);

f = NaN*zeros(1,N*N_trials);

x_Z = zeros(size(Z.A,2),N*N_trials);
x_Z2 = zeros(size(Z2.A,2),N*N_trials);
x_sys = zeros(size(sysd.A,2),N*N_trials);
x_L = zeros(size(Lc.A,2),N*N_trials);

for kk = 1:N*N_trials
    % Signals at time kk
    y(kk) = sysd.C*x_sys(:,kk);
    y_quantized(kk) = floor(y(kk)/epsilon)*epsilon + 1/2*epsilon;

    e(kk) = r(kk) - y(kk);
    e_quantized(kk) = r(kk) - y_quantized(kk);

    q_kk = Z2.C*x_Z2(:,kk);
    z_kk = Z.C*x_Z(:,kk);
    f(kk) = Lc.C*x_L(:,kk) + Lc.D*z_kk;
    
    % Propagate systems
    u = K*(f(kk) - y_quantized(kk));
    x_sys(:,kk+1) = sysd.A*x_sys(:,kk) + sysd.B*(u + d(kk));
    x_Z(:,kk+1) = Z.A*x_Z(:,kk) + Z.B*(e_quantized(kk) + q_kk);
    x_Z2(:,kk+1) = Z2.A*x_Z2(:,kk) + Z2.B*z_kk;
    x_L(:,kk+1) = Lc.A*x_L(:,kk) + Lc.B*z_kk;
end

%% 
e_mat = reshape(e, N, N_trials);
e_quantized_mat = reshape(e_quantized, N, N_trials);

d_mat = reshape(d(1:N*N_trials), N, N_trials);

y_mat = reshape(y, N, N_trials);
y_quantized_mat = reshape(y_quantized, N, N_trials);

%% Save
save('classic_RC', 'e_quantized','e','t','r','d','e_mat','e_quantized_mat','d_mat')