function U = max(w, N)
% Inputs:
%  w: probability mass function
%  N: number of samples requested
%
% Output:
%  U: indices of the samples

w = log(w);
M = numel(w);
U = zeros(1, N);
for i = 1:N
    g = -log(-log(rand(1, M)));
    [~, I] = max(w + g);
    U(i) = I;
end