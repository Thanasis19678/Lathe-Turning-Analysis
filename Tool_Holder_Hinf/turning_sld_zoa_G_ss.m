function [n_rpm, a_lim] = turning_sld_zoa_G_ss(A,D_K0, chatter_fr,num_lobes)

% General Formulation for sld Calculation with the Altintas Method in state space 
% X_dot = A*X + B_cut*Fcut -> X(s) = (s*I-A)\(Bcut*Fcut(s)) -> Z_val = (s*I-A)
% Fcut = D_K*X(s) -> D_K0 = D_K*B_cut

I2 = eye(size(A,1));
N = 1;  % Number of tooths

a_lim = nan(length(chatter_fr), num_lobes);
n_rpm = nan(length(chatter_fr), num_lobes);

% 4. Altintas ZOA Loop
for j = 1:length(chatter_fr)
    w_c = chatter_fr(j); % rad/s

    Z_val = 1i*w_c*I2-A;
    H_val = Z_val \ I2; 

    Phi_o = trace(D_K0* H_val);
    % Phi_o = sum(sum(D_K0' .* H_val));
    % Phi_o = sum(D_K0.*H_val,'all');

    ReF = real(Phi_o);
    ImF = imag(Phi_o);

    % For Chatter: Re(Phi_o) < 0
    if ReF < 0
        % Altintas Phase Angle Derivation
        psi = atan2(ImF, ReF); 
        epsilon = 3*pi + 2*psi; 
        epsilon = mod(epsilon, 2*pi); 

        a_limit_m = -1 / (2*ReF); 

        for k_ = 1:(num_lobes - 1)
            T = (2 * k_ * pi + epsilon) / w_c; %(sec)
            rpm_val = (60 / N) / T;           % RPM

            a_lim(j, k_+1) = a_limit_m * 1000; % meter to mm
            n_rpm(j, k_+1) = rpm_val;
        end
        disp(j)
    end
end



