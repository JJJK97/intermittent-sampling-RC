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

%% Buffer
Z = ss(z^(-N));

%% RC design
% Proc 1, step 1: stability in non-intermittent setting
% Step 1a: approximate T = exact T since we're in simulation;
That = T; 

% Step 1b: L as inverse of T. NB: ZPETC is exact inverse here as T is min phase
% [A,B,C,D,phd] = zpetc(That.A,That.B,That.C,That.D,1);
% Lc = minreal(ss(A,B,C,D,Ts)); 
phd = 4; % relative degree
Lc = minreal((T*z^phd)^-1);
L = Lc*z^phd;
alpha = 1;

figure % Stability criterion (35) without cutoff filter Q
bodemag(1-Lc*z^phd*T); 
title('Stability test |1-TL|')

% Step 1c:
% Q = tf(1,1,Ts); 
Q = 1; % no robustness filter in simulation as T = L^-1 so (35) is satisfied, so set Q = 1

% Step 2: 
R_unsc = minreal(L*Z*Q/(1-Z*Q)); % Should be using feedback command here to get minimal realization, but minreal will do
U_unsc = minreal(T*R_unsc/(1+T*R_unsc));

figure; 
nyquist(U_unsc); % Realize that rescalign is not needed

alpha = 1; 
L = L*alpha;
R = minreal(L*Z*Q/(1-Z*Q)); % Should be using feedback command here to get minimal realization, but minreal will do
U = minreal(T*R/(1+T*R));

hold on; 
nyquist(U) % Scaled L results in U that is within stability region
plot([1,1],ylim,'k--')

%% RC application
% Buffers: extract preview in L (i.e. z^phd) from Z^N. NB: this is exacty
% the same repetitive controller.
z = tf('z', Ts);
Z2 = ss(z^-phd);
Z = ss(z^(-N+phd));


% Init
N_trials = floor(length(r)/N);

e = NaN*zeros(1,N*N_trials);
e_intermittent = NaN*zeros(1,N*N_trials);

y = NaN*zeros(1,N*N_trials);
y_intermittent = NaN*zeros(1,N*N_trials);

f = NaN*zeros(1,N*N_trials);

x_Z = zeros(size(Z.A,2),N*N_trials);
x_Z2 = zeros(size(Z2.A,2),N*N_trials);
x_sys = zeros(size(sysd.A,2),N*N_trials);
x_L = zeros(size(Lc.A,2),N*N_trials);

counter_kk_1 = 0;

for kk = 1:N*N_trials
    % Signals at time kk
    y(kk) = sysd.C*x_sys(:,kk);
    e(kk) = r(kk) - y(kk);

    y_quantized = floor(y(kk)/epsilon)*epsilon + 1/2*epsilon;
    e_quantized = r(kk) - y_quantized;


    counter_kk = floor(y(kk)/epsilon);
    if counter_kk_1 ~= counter_kk
        y_intermittent(kk) = y(kk);
        e_intermittent(kk) = r(kk) - y_intermittent(kk);
    else
        y_intermittent(kk) = NaN;
        e_intermittent(kk) = 0;
    end
    counter_kk_1 = counter_kk;


    q_kk = Z2.C*x_Z2(:,kk);
    z_kk = Z.C*x_Z(:,kk);
    f(kk) = alpha*(Lc.C*x_L(:,kk) + Lc.D*z_kk);

    % Propagate systems
    u = K*(f(kk) - y_quantized);
    x_sys(:,kk+1) = sysd.A*x_sys(:,kk) + sysd.B*(u + d(kk));
    x_Z(:,kk+1) = Z.A*x_Z(:,kk) + Z.B*(e_intermittent(kk) + q_kk);
    x_Z2(:,kk+1) = Z2.A*x_Z2(:,kk) + Z2.B*z_kk;
    x_L(:,kk+1) = Lc.A*x_L(:,kk) + Lc.B*z_kk;
end

%% 
e_mat = reshape(e, N, N_trials);
e_intermittent_mat = reshape(e_intermittent, N, N_trials);

d_mat = reshape(d(1:N*N_trials), N, N_trials);

y_mat = reshape(y, N, N_trials);
y_quantized_mat = reshape(y_intermittent, N, N_trials);

%% Save
save('intermittent_RC', 'e_intermittent','e','t','r','d','e_mat','e_intermittent_mat','d_mat')