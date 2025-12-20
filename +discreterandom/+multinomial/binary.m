function U = binary(W, N)
% Inputs:
%  W: cumulative mass function as a sorted array
%  N: number of samples requested
%
% Output:
%  U: indices of the samples

%% Create an array of uniformly distributed random variables
U = rand(1, N);

%% Perform binary search
M = numel(W);
for i = 1:N
    Ui = U(i);
    a = 1;
    b = M;
    m = floor((a + b)/2);
    while b ~= a
        if W(m) < Ui
            a = m + 1;
        else
            b = m;
        end
        m = floor((a + b)/2);
    end
    U(i) = m;
end

end
