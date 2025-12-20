function U = divideandconquer(W, N)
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

%% Perform binary search
M = numel(W);

U = internaldc(U, 1, N, W, 1, M);

end

function U = internaldc(U, aU, bU, W, aW, bW)

if aU == bU
    Um = U(aU);
    a = aW;
    b = bW;
    m = floor((a + b)/2);
    while b ~= a
        if W(m) < Um
            a = m + 1;
        else
            b = m;
        end
        m = floor((a + b)/2);
    end
    U(aU) = m;
elseif aW == bW
    for i = aU:bU
        U(i) = aW;
    end
else

    mU = floor((aU + bU)/2);
    Um = U(mU);
    a = aW;
    b = bW;

    m = floor((a + b)/2);
    while b ~= a
        if W(m) < Um
            a = m + 1;
        else
            b = m;
        end
        m = floor((a + b)/2);
    end

    mW = m;
    U(mU) = mW;

    if mU - 1 >= aU
        U = internaldc(U, aU, mU - 1, W, aW, mW);
    end
    if mU + 1 <= bU
        U = internaldc(U, mU + 1, bU, W, mW, bW);
    end
end

end