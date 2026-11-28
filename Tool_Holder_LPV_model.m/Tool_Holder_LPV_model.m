clear; clc


% this script needs LPVCore to Work
%% System parameters
data = myData();
mv  = 1;
cv  = 1;
kv  = 1;
% ktv = preal('p', 'ct', 'Range', [0.8, 1.2]);
% ktv = 1; for grid base formulation

%% System Formulation

% Time - Varying Parameter - For Grid Based Formulation
omega_rad = (pi/30)*linspace(6000,6000,1);
a_depth = linspace(4e-3,8e-3,1);

% Mechanical System
Kt = ktv*1200e6;

[coefx ,coefy,coefz,CTM,Ktxyz,M3] = CutStiffCoef(data,Kt);
Kcx = Ktxyz(1); Kcy = Ktxyz(2); Kcz = Ktxyz(3);

k_nom = 2e6; cth_nom = 2.1; mth_nom = 7;
kth = kv*k_nom;   
cth = cv*cth_nom; 
mth = mv*mth_nom;

% Tool-Holder/Cutting-Tool State Space Formulation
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

% Chip thickness parameter: hd = D_K*X_th, X_th = [x_th, dx_th]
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


%% Affine system
% d_Xsys = A(p)*Xsys + Bsys*u
% y = C*Xsys + D*u

ap = 8e-3;

[Ass] = SS_Pade_PZ(mech_sys,B_piezo,B_cut,npz, D_K,omega_rad,ap,Kt,npade,data);

% sys_affine = LPVcore.lpvss(Ass, Bctrl, Cctrl, Dctrl);
%% Scaling my system

% x_phys = Dx*x_scaled, u_phys= Du*u_scl, y_phys = Dy*y_scl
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
As = Dx_inv * sys_affine.A * Dx;
Bs = Dx_inv * sys_affine.B * Du;
Cs = Dy_inv * sys_affine.C * Dx;
Ds = Dy_inv * sys_affine.D * Du;

% sys_affine_sc = LPVcore.lpvss(As, Bs, Cs, Ds);

% If the plant is unstable 'l2' -> inf
% gam = lpvnorm(sys_affine_sc, 'l2');

%% Grid Based System Formulation 
clear sysGrid;
npade = 4;
nsys = 2*nth + npz + npade;
no = length(omega_rad); na = length(a_depth);
A_grid = zeros(nsys, nsys, length(omega_rad),length(a_depth));

B_grid = zeros(nsys,npz,no,na);
C_grid = zeros(nth,nsys,no,na);
D_grid = zeros(1,1,no,na);

for i = 1:length(omega_rad)
    omega_rad_i = omega_rad(i);
    for j = 1:length(a_depth)
        ap = a_depth(j);
       [Ass] = SS_Pade_PZ(mech_sys,B_piezo,B_cut,npz, D_K,omega_rad_i,ap,Kt,npade,data);

       A_ij = Ass;
       B_ij = Bctrl;
       C_ij = Cctrl;
       D_ij = Dctrl;
       sysGrid(:,:,i, j) = ss(A_ij, B_ij, C_ij, D_ij);
    end
    disp(i)
end

sysGrid.InputName = {'ud1','ud2','ud3'};
sysGrid.OutputName = {'x1','x2','x3'};


%% Plant Formulation - 1st way

% Choose your G plant : scaled/unscaled/grid based
G = sys_affine_sc;

G.InputName = {'ud1','ud2','ud3'};
G.OutputName = {'x1', 'x2','x3'};

% Control effort weighting
Wu_scalar = 1;
Wu3 = ss(Wu_scalar * eye(3));

% Performance Weight Filter
Wp_scalar = makeweight(2,[1.5 1.5],1e-2);
Wp3 = ss(Wp_scalar*eye(3));

Wp3.InputName = {'e1','e2','e3'};
Wp3.OutputName = {'zp1','zp2','zp3'};

% Include tracking-error weighting in the generalized plant

Wu3.InputName = {'u1','u2','u3'};
Wu3.OutputName = {'zu1','zu2','zu3'};

% Interconnections
Se1 = sumblk('e1 = r1 - x1');
Se2 = sumblk('e2 = r2 - x2');
Se3 = sumblk('e3 = r3 - x3');

Su1 = sumblk('ud1 = u1 + d1');
Su2 = sumblk('ud2 = u2 + d2');
Su3 = sumblk('ud3 = u3 + d3');

% Generalized plant I/O
inputs = {'r1','r2','r3','d1','d2','d3','u1','u2','u3'};
outputs = {'zp1','zp2','zp3','zu1','zu2','zu3','e1','e2','e3'};        

Plpv = connect(G,Wp3,Wu3,Se1,Se2,Se3,Su1,Su2,Su3,inputs,outputs);
%% Plant Formulation - 2nd way 

G = sys_affine_sc;

% Interconnections
Se1 = sumblk('e1 = r1 - x1');
Se2 = sumblk('e2 = r2 - x2');
Se3 = sumblk('e3 = r3 - x3');

Su1 = sumblk('ud1 = u1 + d1');
Su2 = sumblk('ud2 = u2 + d2');
Su3 = sumblk('ud3 = u3 + d3');

inputs1 = {'r1','r2','r3','d1','d2','d3','u1','u2','u3'};
outputs1 = {'e1','e2','e3','u1','u2','u3','e1','e2','e3'}; 

P1 = connect(sys_affine_sc,Se1,Se2,Se3,Su1,Su2,Su3,inputs1,outputs1);
input_W = blkdiag(ss(eye(3)),ss(eye(3)),ss(eye(3)));
ouput_W = blkdiag(Wp3,Wu3,ss(eye(3)));
Pawg = ouput_W*P1*input_W;

%% LPV system
% Grid Based system Formulation 
% grid = struct('omega_rads',omega_rad,'a_m',a_depth);
% sysG = LPVcore.lpvgridss(sysGrid, grid);
% sysG.InputName = {'ud1','ud2','ud3'};
% sysG.OutputName = {'x1', 'x2','x3'};
% Plpv = connect(sysG,Wp3,Wu3,Se1,Se2,Se3,Su1,Su2,Su3,inputs,outputs);

% Example: switch from SDPT3 to SeDuMi (or MOSEK, etc.)
% sops = sdpsettings('solver', 'sdpt3', 'sdpt3.maxit', 150, 'verbose', 1);
% synopts = lpvsynOptions('SolverOptions', sops, 'Verbose', 1,'ImproveConditioning',1);
% 
% ny = 3; nu =3;
% [K, gam] = lpvsyn(Plpv, ny, nu, synopts);


