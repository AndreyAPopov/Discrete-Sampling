function U = naive(w, N)
% Inputs:
%  w: probability mass function
%  N: number of samples requested
%
% Output:
%  U: indices of the samples

M = numel(w);
U = zeros(1, N);
for i = 1:N
    while true
        I = randi(M);
        u = rand;
        if u < w(I)
            break
        end
    end
    U(i) = I;
end