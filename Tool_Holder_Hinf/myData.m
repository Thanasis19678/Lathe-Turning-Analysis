function data = myData()

data = struct();

%journal-shaft-spindle

data.journal.Ls = 0.5;           %Journal Length
data.journal.Doj = 0.05;         % Journal Outer Diameter
data.journal.Doi = 0;            % Journal Inner Diameter
data.journal.RatioDiDo = 0;      % journal Inner/Outer Diameter
data.journal.K0 = 1e7;           % Inner Spring Stiffness - Linear
data.journal.C0 = 500;           % Inner Spring Damping Coeff 
data.journal.ro = 7860;          %density of the shaft material -steel
data.journal.EE = 200e9;         %Young's modulus of elasticity for the shaft
data.journal.disk =[];

data.journal.m= data.journal.ro*pi*(data.journal.Doj^2 - data.journal.Doi^2 )*(data.journal.Ls)*0.25;


%Ball Bearing
data.bearing_par.Db = 12.7e-3;      %Ball Diameter   
data.bearing_par.Kb = 1.1878e10*1;  %Ball hertzian stiffness
data.bearing_par.Cb = 500;          %Ball Damp Coeff 
data.bearing_par.NrBls = 6;         %Number of ballss
data.bearing_par.mor = 0.25;


%  --- bearing geometry (metres) ---
D   = 12.7e-3;          %% ball diameter (~1/2 in)
dm  = 70.0e-3;          %% pitch diameter ~ (bore+OD)/2 = (50+90)/2 mm
data.geo.D  = D;
data.geo.di = dm - D;        %% inner raceway contact diameter
data.geo.do = dm + D;        %% outer raceway contact diameter
data.geo.ri = 0.515*D;       %% inner groove radius (conformity ~51.5%)
data.geo.ro = 0.525*D;       %% outer groove radius (conformity ~52.5%)
% oc_term = geo.di/(geo.di + geo.do);


% Pizelectrics Info
% Bouc-Wen hysteresis constants
data.piezoInf.A = 0.3575; 
data.piezoInf.B = 0.0272;   % β
data.piezoInf.G = 0.0172;   % γ
data.piezoInf.n = 1.0;      % n

% Electrical properties
data.piezoInf.D = 0.67e-6;   % d = 0.67 μm/V (dielectric constant)
data.piezoInf.Rpc = 1;       % R_pc = 1 Ohm (piezo effective resist.) 
data.piezoInf.Cpc = 3.6e-6;  % C_pc = 3.6 μF (piezo effective capacity) 
data.piezoInf.R1 = 10e3;    % R1 = 10 KOhm (gain-set resistor)
data.piezoInf.R2 = 140e3;   % R2 = 140 kOhm (feedback resistor)
data.piezoInf.Vcc = 200;     % Supply Voltage [V]
data.piezoInf.mpiez = 13e-3; %kg
data.piezoInf.Kr = 2.1e6;      % piezoelectric's Stiffness [N/m]
data.piezoInf.Cr = 2.1;        % piezoelectric's Damping [N*s/m]

data.piezoInf.A_gain      = 1 + (data.piezoInf.R2 / data.piezoInf.R1);     % Op-Amp Gain
data.piezoInf.RpcCpc_inv  = 1 / (data.piezoInf.Rpc * data.piezoInf.Cpc);   % 1 / (Rpc * Cpc)
data.piezoInf.AlphaD      = data.piezoInf.A * data.piezoInf.D;             % Alpha * D


% Cutting Tool Geometry
data.toolgeo.g = deg2rad(0);  % Tool rake angle [rad]
data.toolgeo.psi_r = deg2rad(45); % Tool approach angle [rad]
data.toolgeo.ba = deg2rad(5); % Clearance angle alpha [rad]
data.toolgeo.br = deg2rad(5); % Clearance angle rake [rad]
