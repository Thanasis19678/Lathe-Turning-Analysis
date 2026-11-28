function [Ktxyz,M3] = CutStiffCoef(data)

% Default Values 
% g = deg2rad(0);  % Tool rake angle [rad]
% psi_r = deg2rad(45); % Tool approach angle [rad]
% ba = deg2rad(5); % Clearance angle alpha [rad]
% br = deg2rad(5); % Clearance angle rake [rad]

if nargin <2 || isempty(data)
    data.toolgeo.g = deg2rad(0);  % Tool rake angle [rad]
    data.toolgeo.psi_r = deg2rad(45); % Tool approach angle [rad]
    data.toolgeo.ba = deg2rad(5); % Clearance angle alpha [rad]
    data.toolgeo.br = deg2rad(5); % Clearance angle rake [rad]
end

g = data.toolgeo.g;         % Tool rake angle [rad]
psi_r = data.toolgeo.psi_r; % Tool approach angle [rad]
ba = data.toolgeo.ba; % Clearance angle alpha [rad]
br = data.toolgeo.br; % Clearance angle rake [rad]


% [Fcx, Fcy, Fcz]' = M1*M2*Fcut-> Fcxyz = Ktxyz*Fcut
M1 = [0 -sin(psi_r) -cos(psi_r);
      -1 0 0;
      0 -cos(psi_r) sin(psi_r)];
M2 = [cos(g); cos(g)*tan(ba); cos(g)*tan(br)];

Ktxyz = M1*M2;

% Fcut = kt*a*hd, where hd = M3*[Dxc,Dyc, Dzc]' 
M3 = [sin(psi_r) 0 cos(psi_r)];


end


