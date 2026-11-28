clear; clc

%% System parameter uncertainty
data = myData();

mv  = ureal('mv',  1, 'percentage',0.2); % mass uncertainty
% wv  = ureal('wv',  1,'percentage',0.07); % mass uncertainty
cv  = ureal('cv',  1,'Range',[0.9 1.1]); % damping uncertainty
kv  = ureal('kv',  1,'percentage',0.2); % stiffness uncertainty
% ktv = ureal('ktv', 1,'percentage',0.2); % cutting stiffness uncertainty
ktv = 1;

% mv = 1;
% kv = wv^2*mv;

%% System Formulation

% Mechanical System
Kt = ktv*1200e6;
[coefx ,coefy,coefz,CTM,Ktxyz,M3] = CutStiffCoef(data,Kt);
Kcx = Ktxyz(1); Kcy = Ktxyz(2); Kcz = Ktxyz(3);

k_nom = 2e6; cth_nom = 2; mth_nom = 7;
kth = k_nom*kv;   
cth = cth_nom*cv; 
mth = mth_nom*mv;

% Cutting-Tool State Space Formulation
Mth = [mth 0 0; 0 mth 0; 0 0 mth];
Kth = [kth 0 0; 0 kth 0; 0 0 kth];
Cth = [cth 0 0; 0 cth 0; 0 0 cth];  %100, 600
Gth = 0; % Th have zeros gyro matrix

nth =3;

mech_sys.M = Mth; mech_sys.C = Cth;
mech_sys.G = Gth;  mech_sys.K = Kth; 

% External Forces B matricies, Piezo force, cutting force
% x_dot = A*x + Bpiezo*Fpiezo, + Bcut*Fcut
npz = 3;
B_piezo = [zeros(nth); Mth\eye(nth)];

B_cut = [zeros(nth,1); Mth\Ktxyz];

% % Chip thickness parameter: hd = D_K*X_th, X_th = [x_th, dx_th]
D_K = [M3,zeros(1,nth) ];

%% Control Framework
% d_Xsys = Ass*Xsys + Bctrl*u
% y = Cctrl*Xsys + Dctrl*u,
% u = Vin123, Xsys = [Xth, dXth, Vpz_out, Xpade]

npade = 12;
nsys = 2*nth + npz + npade;

% B matrix
% d_Vout = Ag_RC*(Vin - Vout)
Ag_RC = data.piezoInf.RpcCpc_inv*data.piezoInf.A_gain;
Bctrl = zeros(nsys,npz);
Bctrl(2*nth+1:2*nth+npz,:) = eye(npz)*Ag_RC;

% C matrix
% only displacement measurements
n_outputs = nth + npz*0;
Cctrl = zeros(n_outputs,nsys);
Cctrl(1:nth,1:nth) = eye(nth);
% Cctrl(nth+1:end,2*nth+1:2*nth+npz) = eye(npz);

% D matrix 
Dctrl = zeros(3);

%%  Pade System Formulation

omega_rpm = 6000 ; 
omega_rad = (pi/30)*omega_rpm;
ap = 8e-3;
npade = 14;

[Ass] = SS_Pade_PZ(mech_sys,B_piezo,B_cut,npz, D_K,omega_rad,ap,Kt,npade,data);

eiss = eig(double(Ass)); 

disp(['Positive Eigen Values: ' ,num2str(sum(eiss>0))])



%% Scaling my system

% x_unscaled = Dx*x_scaled, u_unscl= Du*u_scl, y_unscl = Dy*y_scl
% Example scales (adjust to your physical operating range)
sx  = 1e-5;     % [m] tool displacement scale
sv  = 1e-2;     % [m/s] tool velocity scale
svp = 200;      % [V] piezo state scale
sp  = 1e-5;     % Padé state scale (matches cutting deflection scale)
sV  = 200;      % [V] input voltage scale
sy  = sx;       % [m] output scale

dx = [repmat(sx, 1, nth), ...
    repmat(sv, 1, nth), ...
    repmat(svp, 1, npz), ...
    repmat(sp, 1, nsys - 2*nth - npz)];

du = repmat(sV, 1, npz);
dy = repmat(sy, 1, n_outputs);

Dx_inv = diag(1 ./ dx);
Dx     = diag(dx);
Du     = diag(du);
Dy_inv = diag(1 ./ dy);

% Scaled System Matrices
As_unc = Dx_inv * G_unc.A * Dx;
Bs_unc = Dx_inv * G_unc.B * Du;
Cs_unc = Dy_inv * G_unc.C * Dx;
Ds_unc = Dy_inv * G_unc.D * Du;

G_unc_s = ss(As_unc, Bs_unc, Cs_unc, Ds_unc);
G_unc_s.InputName  = G_unc.InputName;
G_unc_s.OutputName = G_unc.OutputName;

Gnom_s = G_unc_s.NominalValue;

%% Observability + Controllability check

s_rank = ctrb_function(Ass,Bctrl);
s_rank_ = obsv_function(Ass, Cctrl);
% The system is not fully observable if you do not measure Vout states too

%% Checking the poles of each plant variation
% Each plant variation should have the same number of RH (unstable) poles
N_samples = 16;
Garray = usample(Gnom,N_samples);
n_rhp_samples = zeros(N_samples, 1);

p_nom = pole(Gnom_s);
n_rhp_nom = sum(real(p_nom) >= 0);
fprintf('Nominal RHP pole count: %d\n', n_rhp_nom);

for i = 1:N_samples
    p_i = pole(Garray(:, :, i));
    n_rhp_samples(i) = sum(real(p_i) >= 0);
end

fprintf('Min / Max RHP pole count across %d samples: %d / %d\n', ...
    N_samples, min(n_rhp_samples), max(n_rhp_samples));

if any(n_rhp_samples ~= n_rhp_nom)
    warning('RHP pole count varies across uncertain samples! Standard multiplicative ucover may be invalid.');
end


%% Calculation of the multiplicative uncertainty filter Wm

G_u = G_unc_s;  % uncertain plant in use choose: scaled or unscaled

N_samples = 50; % Number of Samples
Garray = usample(G_u,N_samples);
Gnom = G_u.NominalValue;
[usys, Info] = ucover(Garray, Gnom, 3);

% Input Multiplicative Error Uncertainty
% G_petrubed = Gnom*(I + Delta*Wm), ||Delta||<=1, G_petrubed= Garray = usys
% Relative_Error = (Gpetrubed - Gnom)*Gnom^-1 : Multiplicative input Uncertainty Filter
% Wm >= Relative_Error
% Info.W1 = Wm

relerr_frd = (Garray-Gnom)*inv(Gnom);

% Checking if Wm encircles the relative error
figure;
hold on
sigma(relerr_frd(:,:,:),{1e-3, 1e6});
legend('Relative Error');
hold on
sigma(Info.W1,'k',{1e-3, 1e6})
legend('Relative Error','Wm: Uncertainty Wighted Filter');
hold on;
sigma(Gnom,'r')

%% 1. Define Weighting Functions (3-channel MIMO)
s = tf('s');

% Performance weight (Sensitivity shaping)
omega_b = 500;   
M_peak = 2;     
A_error = 0.05; 
Wp_scalar = (s/M_peak + omega_b)/(s + omega_b * A_error);
Wp3 = ss(Wp_scalar * eye(3)); 

% Control effort weight (Penalizing high-frequency control signals)
Wu_scalar = ss(1e-1); 
Wu3 = ss(Wu_scalar * eye(3)); % 3x3 weight for u_x, u_y, u_z

% Multiplicative Uncertainty

Wm3 = ss(eye(3)*Info.W1);

% Sum Blocks
Se1 = sumblk('e1 = r1 - xth');
Se2 = sumblk('e2 = r2 - yth');
Se3 = sumblk('e3 = r3 - zth');


% Performance Weight-Filter
Wp3.InputName = {'e1', 'e2', 'e3'};
Wp3.OutputName = {'zp1', 'zp2', 'zp3'};

% Actuation Weight-Filter
Wu3.InputName = {'Vin1', 'Vin2', 'Vin3'};
Wu3.OutputName = {'zu1', 'zu2', 'zu3'};

% Multiplicative Uncertainty Weight Filter
Wm3.InputName = {'Vin1', 'Vin2', 'Vin3'};
Wm3.OutputName = {'zm1', 'zm2', 'zm3'};

Delta = ultidyn('Delta', [3 3], 'Bound', 1.0); % ||Delta||_inf <= 1


Delta.InputName  = {'zm1', 'zm2', 'zm3'};
Delta.OutputName = {'w_delta1', 'w_delta2', 'w_delta3'};

Svd1 = sumblk('Vin1_d = Vin1 + d1 + w_delta1');
Svd2 = sumblk('Vin2_d = Vin2 + d2 + w_delta2');
Svd3 = sumblk('Vin3_d = Vin3 + d3 + w_delta3');

% Plant 
G_u.InputName = {'Vin1_d','Vin2_d','Vin3_d'};
G_u.OutputName = {'xth','yth','zth'};

% Generalized plant interconnection
inputs = {'r1','r2','r3','d1','d2','d3','Vin1','Vin2','Vin3'};
outputs = {'zp1','zp2','zp3','zu1','zu2','zu3','e1', 'e2', 'e3'};
P_unc = connect(G_u,Wp3,Wu3,Wm3,Delta,Se1,Se2,Se3,Svd1,Svd2,Svd3,inputs,outputs);
P_aug = augw(G_u,Wp3,Wu3,Wm3);

% Hinf Controller for the Nominal Plant 
nmeas = 3;
ncont = 3;
Pnom = P_unc.NominalValue;
[Knom1,CLnom,gamma1] = hinfsyn(Pnom,nmeas,ncont);
[K,CL,gamma2,info] = mixsyn(G_u,Wp3,Wu3,Wm3) ;
fprintf('Nominal Hinf gamma = %f\n',gamma1);


%% Hinf performance analysis (3x3 controlled channels)
G_ctrl = Gnom_s;         
I3 = ss(eye(3));

S  = feedback(I3, G_ctrl * Knom);         % 3x3 output sensitivity
Tt = feedback(G_ctrl * Knom, I3);         % 3x3 output complementary sensitivity


T1zp_r = CLnom(1:3,1:3); T2zp_d = CLnom(1:3,4:6);
T3zu_r = CLnom(4:6,1:3); T4zu_d = CLnom(4:6,4:6);
T5zm_r = CLnom(7:9,1:3); T6zm_d = CLnom(7:9,4:6);

n_T1zp_r = hinfnorm(CLnom(1:3,1:3));  % Tzp r-> zp
n_T2zp_d = hinfnorm(CLnom(1:3,4:6));  % Tzp d-> zp
n_T3zu_r = hinfnorm(CLnom(4:6,1:3));  % Tzp r-> zu
n_T4zu_d = hinfnorm(CLnom(4:6,4:6));  % Tzp d-> zu
n_T5zm_r = hinfnorm(CLnom(7:9,1:3));  % Tzp r-> zm
n_T6zm_d = hinfnorm(CLnom(7:9,4:6));  % Tzp d-> zm

figure;sigma(T1zp_r); grid on; title('T1zpr')
figure;sigma(T2zp_d); grid on; title('T2zpd')
figure;sigma(T3zu_r); grid on; title('T3zur')
figure;sigma(T4zu_d); grid on; title('T4zud')
figure;sigma(T5zm_r); grid on; title('T5zmr')
figure;sigma(T6zm_d); grid on; title('T6zmd')

% Checking The robustness of the Controller
CL_unc = feedback(G_unc * Knom1, eye(3));
[stab_margin, ~, rob_report] = robstab(CL_unc);
disp(rob_report);



%% Mu-Synthesis
% opt = musynOptions('Display', 'full', ...
%     'MaxIter', 30, ...    % Increase max iterations (default is 10)
%     'TolPerf', 0);        % Disable early stopping on small changes

[K_rob,robust_perf,info_rob] = musyn(P_unc,nmeas,ncont);



%% SLD diagram Calculation 

% Plant States, X = [xth, d_xth, xpz]
[A,B,C,D] = ssdata(G_u.NominalValue);

nsys = 2*nth + npz;

% Extract Only the Th, Pz states, and leave out the pade states
A_mech_pz = A(1:nsys,1:nsys);
Bctrl_nom = B(1:nsys,:);
Cctrl_nom = C(:,1:nsys);
Dctrl = D(1:3,1:3);

% UnScaled The Controller- If you used the scaled Plant
controller = ss(Du)*Knom1*ss(Dy_inv);

% Controller States
[Ak,Bk,Ck,Dk] = ssdata(controller);
% [Ak,Bk,Ck,Dk] = ssdata(ss(zeros(3))); % for the free system

nmech_pz = 2*nth+npz;  % size of nth, npz -> 6 + 3
nctrl = size(Ak,1);    % size of the controller
nmech = 2*nth;         % size of nth -> 6

% Augmented System Matrix : Xaug = [Xth, Xpz, Xctrl]
A_aug_c = zeros(2*nth+ npz+nctrl);
A_aug_c(1:nmech_pz,1:nmech_pz) = A_mech_pz -Bctrl_nom*Dk*Cctrl_nom;
A_aug_c(1:nmech_pz,nmech_pz+1:end) = Bctrl_nom*Ck;
A_aug_c(nmech_pz+1:end,1:nmech_pz) = -Bk*Cctrl_nom;
A_aug_c(nmech_pz+1:end,nmech_pz+1:end) = Ak;


D_K0 = B_cut.NominalValue*D_K;
unscaled_DK = Kt_nom*D_K0;
D_K0_ = zeros(nsys+nctrl);
D_K0_(1:nmech,1:nmech) = unscaled_DK;

chatter_fr = linspace(200,15000,1e4);
num_lobes = 15;
[n_rpm, a_lim] = turning_sld_zoa_G_ss(A_aug_c,D_K0_, chatter_fr,num_lobes);


figure; hold on;
plot(n_rpm, a_lim,'r')
ylabel('Cutting Depth [mm]'); xlabel('Rotation Speed [RPM]'); grid on;
title('Tool Holder SLD')

xlim([0 6e3]); ylim([0 40]);

