function s_rank = ctrb_function(As, Bs)
A = double(As); 
B = double(Bs);

% Compute eigenvalues
lambda = eig(A);

% Use unique to handle repeated eigenvalues properly
% (rounding slightly helps avoid floating-point jitter with complex conjugates)
lambda_unique = unique(round(lambda, 6)); 

tol = 1e-7; % Tolerance for rank deficiency
uncontrollable_count = 0;
n = size(A, 1);

for i = 1:length(lambda_unique)
    % PBH matrix for eigenvalue lambda_unique(i)
    pbh_matrix = [lambda_unique(i) * eye(n) - A, B];

    % Check rank using the defined tolerance
    if rank(pbh_matrix, tol) < n
        uncontrollable_count = uncontrollable_count + 1;
        fprintf('Uncontrollable or weakly controllable mode found near s = %.4f + %.4fi\n', ...
            real(lambda_unique(i)), imag(lambda_unique(i)));
    end
end

s_rank = n - uncontrollable_count;

if uncontrollable_count == 0
    fprintf('System passes the PBH test: All modes are controllable.\n');
else
    fprintf('Found %d uncontrollable/weakly controllable modes.\n', uncontrollable_count);
end
end