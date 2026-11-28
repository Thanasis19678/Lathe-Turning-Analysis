function [Ass] = SS_Pade_PZ(mech_sys,B_piezo,B_cut,npiezo, D_K,omega_rad,ap,Kt,npade,data)

% Returns the Augmented System of turning cutting operation, with the
% cutting force include it in the system matrix A, in pade approximated form.
% Xss = [Xmech, Xpiezo, Xpade]
% d_Xmech = A_mech*Xmech + Kt*ap*B_cut*Fcut + Bpiezo*Fpiezo
% d_Vout_piezo = (1/R*C)*(Ag*Vin - Vout_piezo), Vin is not included in the system because Vin is the control input variable
% d_Xpade = Ad*X_pade + Bd*u
% Ypd = Cd*Xpade + Dd*u, Ypd =Fcut, F_cut = dynamic chip thickness hd 
% F_cut = (Xcp(t-T) - Xcp(t))
% -> (e^(-sT)-1)*Xcp(s) -> (e^(-sT)-1)*D_K*Xmech
% F_cut = Delay_ss*u, u = D_K*Xmech
% cp : cutting point, D_K orientation matrix which connects the cutting
% point with the coordinates/dofs of the mech system 

M = mech_sys.M;  C = mech_sys.C;
G = mech_sys.G;  K = mech_sys.K; 

nmech = size(M,1);
T = 2*pi/omega_rad;

% Mechanical System
A_mech = [zeros(nmech), eye(nmech);
         -M\K, -M\(C + omega_rad*G)];

% Piezo System 
% Kr:piezoelectric's Stiffness [N/m] , D: piezoelectric constant [microM/V]
Kr_pz = data.piezoInf.Kr; Dpz = data.piezoInf.D; i_RCpz = data.piezoInf.RpcCpc_inv;
Fpz = Kr_pz*Dpz;    % Piezo Force


[num,den] = pade(T,npade);
Delay = tf(num,den);
Fcut = Delay - 1; 
Delay_ss = ss(Fcut); 
[Ad,Bd,Cd,Dd] = ssdata(Delay_ss);

% Mechanical Subsystem 
Amech = A_mech ;

% Piezo - > Mechanical Coupling : Fpiezo
Ap_m = B_piezo*Fpz;

% Pade aprox -> Mechanical Coupling : F_cut
Apd_m = Kt*ap*B_cut*Cd;

% Piezo subsystem
Apiezo = -eye(npiezo)*i_RCpz;

% Pade Approximation Subsystem
Apd = Ad;

% Mechanical -> Pade Coupling:
Am_pd = Bd*D_K;

% Zeros areas in the system matrix
Opz1 = zeros(npiezo,2*nmech); Opz2 = zeros(npiezo,npade); Opd = zeros(npade,npiezo);
% In Opz2 is located the connection between the controller and the system through Vin

Ass = [Amech, Ap_m, Apd_m;
      Opz1, Apiezo, Opz2
       Am_pd, Opd, Apd];

end
