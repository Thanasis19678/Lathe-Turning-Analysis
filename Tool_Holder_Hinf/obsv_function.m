function s_rank = obsv_function(As, Cs)
A = double(As); C = double(Cs);
[V, D] = eig(A);
lambda = diag(D);
tol = 1e-7; % Tolerance for rank deficiency
unobservable_count = 0;

for i = 1:length(lambda)
    % PBH observability matrix for eigenvalue lambda(i) (stacked vertically)
    pbh_matrix = [lambda(i)*eye(size(A)) - A; C];

    % If rank is less than full, the mode associated with lambda(i) is unobservable
    if rank(pbh_matrix) < size(A, 1)
        unobservable_count = unobservable_count + 1;
        fprintf('Unobservable or weakly observable mode found near s = %.4f + %.4fi\n', real(lambda(i)), imag(lambda(i)));
    end
end

s_rank = size(A, 1) - unobservable_count;

if unobservable_count == 0
    fprintf('System passes the PBH test: All modes are observable.\n');
else
    fprintf('Found %d unobservable/weakly observable modes.\n', unobservable_count);
end
end