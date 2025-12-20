function U = walkervose(w, N)
% Inputs:
%  w: probability mass function
%  N: number of samples requested
%
% Output:
%  U: indices of the samples

M = numel(w);

w = M*w;
small = zeros(size(w));
large = zeros(size(w));
nsmall = 0;
nlarge = 0;

newws = zeros(size(w));
alias = zeros(size(w));

for i = 1:M
    if w(i) < 1
        nsmall = nsmall + 1;
        small(nsmall) = i;
    else
        nlarge = nlarge + 1;
        large(nlarge) = i;
    end
end

while nlarge > 0 && nsmall > 0
    l = large(nlarge);
    s = small(nsmall);
    wl = w(l);
    ws = w(s);
    nlarge = nlarge - 1;
    nsmall = nsmall - 1;

    newws(s) = ws;
    alias(s) = l;
    wl = (wl + ws) - 1;
    w(l) = wl;
    if wl < 1
        nsmall = nsmall + 1;
        small(nsmall) = l;
    else
        nlarge = nlarge + 1;
        large(nlarge) = l;
    end
end

while nlarge > 0
    l = large(nlarge);
    nlarge = nlarge - 1;
    newws(l) = 1;
end

while nsmall > 0
    s = small(nsmall);
    nsmall = nsmall - 1;
    newws(s) = 1;
end

Uint = randi(M, 1, N);
U = rand(1, N);
for i = 1:N
    j = Uint(i);
    if U(i) < newws(j)
        U(i) = j;
    else
        U(i) = alias(j);
    end
end

end
