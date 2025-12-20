function U = line(W, N)
% Inputs:
%  W: cumulative mass function as a sorted array
%  N: number of samples requested
%
% Output:
%  U: indices of the samples

%% Create an array of uniformly distributed random variables
U = rand(N, 1);

%% Perform line search
for i = 1:N
    j = 1;
    while W(j) < U(i)
        j = j + 1;
    end
    U(i) = j;
end