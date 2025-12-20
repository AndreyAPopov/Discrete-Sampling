function U = ccf(W, N)
% Inputs:
%  W: cumulative mass function as a sorted array
%  N: number of samples requested
%
% Output:
%  U: indices of the samples

%% Create a sorted array of uniformly distributed random variables
U = rand(1, N+1);
U = -log(U);
U = cumsum(U);
U = U(1:end-1)/U(end);

%% Perform a linear search
j = 1;
for i = 1:N
    while W(j) < U(i)
        j = j + 1;
    end
    U(i) = j;
end

end
